#!/usr/bin/env python
"""DESIGN-02A: how accurate must pure-component permittivity be for reliable
inverse composition design?

Question: for a target permittivity interval at x* in a binary mixture, what
endpoint error level still allows the recommended composition to hit the target?

Method (uses the independent mixture test set; no new labels):
  * For each frozen design task (group, x*, tier), perturb the measured endpoints
    e1, e2 by independent errors ~ N(0, delta^2) (delta = absolute endpoint error),
    recompute the recommended composition x_rec from the perturbed endpoints with a
    classical mixing rule, and look up the measured eps(x_rec) (PCHIP).
  * Hit = |eps_meas(x_rec) - target_center| <= half_width.
  * Sweep delta in {0, 0.1, 0.25, 0.5, 1, 2, 3, 5, 8, 12}; 200 Monte-Carlo draws.
  * Report hit rate vs delta, by stratum, rule, tier.
  * Derive the required endpoint MAE for 80% / 90% hit (linear interpolation on delta).

Outputs: outputs/design02/{design_precision_requirement.json,
                          design_precision_requirement.csv,
                          design_tolerance_by_group.csv}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

OUT = ROOT / "outputs/design02"
IN01 = ROOT / "outputs/design01"
DELTAS = [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]
RULES = ["mole_linear", "lichtenecker", "looyenga"]
TIERS = [0.5, 1.0, 2.0]
N_MC = 100
SEED = 20261217


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)

    # build task list: x* = 0.3/0.5/0.7 nearest interior measured point; tiers
    tasks = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        interior = sub[(sub.x1 > 0.05) & (sub.x1 < 0.95)]
        if len(interior) < 5:
            continue
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        interp = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)
        xg = np.linspace(0.10, 0.90, 201)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        seen = set()
        for xstar in (0.3, 0.5, 0.7):
            i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
            r = interior.iloc[i]
            key = (g, round(float(r.x1), 4), round(float(r.epsilon_meas), 4))
            if key in seen:
                continue
            seen.add(key)
            center = float(r.epsilon_meas)
            for tier in TIERS:
                half = max(tier, 0.05 * center)
                tasks.append({"group": g, "stratum": sub.stratum.iloc[0],
                              "x_star": float(r.x1), "center": center, "half": half,
                              "tier": tier, "e1": e1, "e2": e2, "vm1": vm1, "vm2": vm2,
                              "interp": interp, "xg": xg, "phig": phig})
    print("tasks", len(tasks), "groups", len({x["group"] for x in tasks}))

    rng = np.random.default_rng(SEED)
    recs = []
    for task in tasks:
        e1, e2, vm1, vm2 = task["e1"], task["e2"], task["vm1"], task["vm2"]
        xg, phig = task["xg"], task["phig"]
        interp = task["interp"]
        center, half = task["center"], task["half"]
        # reference (delta=0) predictions
        base = rules(xg, phig, e1, e2)
        for rule in RULES:
            for delta in DELTAS:
                if delta == 0:
                    a1 = np.array([e1]); a2 = np.array([e2])
                else:
                    a1 = np.maximum(1.0, e1 + rng.normal(0, delta, size=N_MC))
                    a2 = np.maximum(1.0, e2 + rng.normal(0, delta, size=N_MC))
                x = xg[None, :]
                if rule == "mole_linear":
                    arr = x * a1[:, None] + (1 - x) * a2[:, None]
                elif rule == "lichtenecker":
                    arr = np.exp(x * np.log(a1[:, None]) + (1 - x) * np.log(a2[:, None]))
                else:
                    arr = (x * a1[:, None] ** (1 / 3) + (1 - x) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr - center), axis=1)
                et = interp(xg[j])
                hits = np.abs(et - center) <= half
                recs.append({"group": task["group"], "stratum": task["stratum"],
                             "x_star": task["x_star"], "tier": task["tier"],
                             "rule": rule, "delta": delta,
                             "hit": float(np.mean(hits))})
    df = pd.DataFrame(recs)
    df.to_csv(OUT / "design_precision_requirement.csv", index=False)

    # required delta for 80% and 90% hit: per rule x tier x stratum
    req = {}
    for rule in RULES:
        for tier in TIERS:
            sub = df[(df.rule == rule) & (df.tier == tier)]
            curve = sub.groupby("delta").hit.mean()
            d = curve.index.to_numpy(); h = curve.to_numpy()
            for target in (0.8, 0.9):
                # find smallest delta where hit <= target (monotone decreasing)
                idx = np.where(h <= target)[0]
                if len(idx) == 0:
                    val = None
                elif idx[0] == 0:
                    # already below target at delta=0 -> requirement not reachable by
                    # reducing endpoint error alone; mark explicitly
                    val = "unreachable_at_delta0"
                else:
                    i = idx[0]
                    h0, h1 = h[i - 1], h[i]
                    val = float(d[i - 1] + (h0 - target) / max(h0 - h1, 1e-12) * (d[i] - d[i - 1]))
                req[f"{rule}|tier={tier}|target={target}"] = val
    # by stratum for the default rule (lichtenecker) and tier 1.0
    req_stratum = {}
    for s in sorted(df.stratum.unique()):
        for rule in RULES:
            sub = df[(df.stratum == s) & (df.rule == rule) & (df.tier == 1.0)]
            curve = sub.groupby("delta").hit.mean()
            d = curve.index.to_numpy(); h = curve.to_numpy()
            for target in (0.8, 0.9):
                idx = np.where(h <= target)[0]
                if len(idx) == 0:
                    val = None
                elif idx[0] == 0:
                    val = "unreachable_at_delta0"
                else:
                    i = idx[0]
                    h0, h1 = h[i - 1], h[i]
                    val = float(d[i - 1] + (h0 - target) / max(h0 - h1, 1e-12) * (d[i] - d[i - 1]))
                req_stratum[f"{s}|{rule}|target={target}"] = val

    summary = {
        "schema": "design02.design_precision_requirement/v1",
        "n_tasks": len(tasks),
        "n_groups": len({x["group"] for x in tasks}),
        "n_groups_by_stratum": df[df.delta == 0].groupby("stratum").group.nunique().to_dict(),
        "deltas": DELTAS, "n_mc": N_MC,
        "hit_rate_by_delta_rule_tier": {},
        "required_endpoint_delta_abs": req,
        "required_endpoint_delta_by_stratum": req_stratum,
        "interpretation": "delta = absolute error on each pure-component permittivity (independent "
                          "Gaussian, clipped at 1); hit = |eps_meas(x_rec)-target| <= half_width; "
                          "required delta is the endpoint error at which hit rate drops to 80%/90%.",
    }
    for rule in RULES:
        for tier in TIERS:
            sub = df[(df.rule == rule) & (df.tier == tier)]
            summary["hit_rate_by_delta_rule_tier"][f"{rule}|tier={tier}"] = \
                sub.groupby("delta").hit.mean().round(3).to_dict()
    (OUT / "design_precision_requirement.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                           encoding="utf-8")

    # per-group tolerance at tier 1.0, Lichtenecker: max delta keeping hit >= 0.8
    tol_rows = []
    for g, sub in df[(df.rule == "lichtenecker") & (df.tier == 1.0)].groupby("group"):
        curve = sub.groupby("delta").hit.mean()
        d = curve.index.to_numpy(); h = curve.to_numpy()
        idx = np.where(h < 0.8)[0]
        tol = None if len(idx) == 0 else (float(d[idx[0]]) if idx[0] == 0 else float(d[idx[0] - 1]))
        tol_rows.append({"group": g, "stratum": sub.stratum.iloc[0],
                         "tolerance_delta": tol,
                         "hit_at_0": float(h[0]) if len(h) else None,
                         "hit_at_1": float(h[d == 1.0][0]) if (d == 1.0).any() else None,
                         "hit_at_2": float(h[d == 2.0][0]) if (d == 2.0).any() else None})
    pd.DataFrame(tol_rows).to_csv(OUT / "design_tolerance_by_group.csv", index=False)

    print("hit rate by delta (lichtenecker, tier 1.0):")
    print(summary["hit_rate_by_delta_rule_tier"]["lichtenecker|tier=1.0"])
    print("required delta (abs):")
    for k, v in req.items():
        print(f"  {k:40s} {v}")
    print("by stratum (tier 1.0):")
    for k, v in req_stratum.items():
        print(f"  {k:40s} {v}")


if __name__ == "__main__":
    main()
