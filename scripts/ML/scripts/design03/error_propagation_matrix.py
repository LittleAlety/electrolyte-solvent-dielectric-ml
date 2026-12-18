#!/usr/bin/env python
"""DESIGN-03B extension: error-propagation experiment matrix (correlated, biased,
relative, heteroscedastic, heavy-tailed, real residual resampling, plus model error).

For each task/rule, apply 7 error models at a fixed error scale and compare the
analytic Gaussian prediction to the Monte-Carlo hit rate.

Outputs: outputs/design03/error_propagation_matrix.csv, error_propagation_matrix.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import t as student_t

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

# real residual tables from DESIGN-01/02 (per-molecule absolute errors)
CRAFT_ERR = ROOT / "outputs/design01/testset_endpoint_craft_predictions.json"
M0_ERR = ROOT / "outputs/design01/testset_endpoint_m0_predictions.json"


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    tasks = tasks[tasks.budget_measurements == 0].copy()
    gdata = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        gdata[g] = {"e1": float(sub.eps1.iloc[0]), "e2": float(sub.eps2.iloc[0]),
                    "vm1": float(sub.mw1.iloc[0] / sub.rho1.iloc[0]),
                    "vm2": float(sub.mw2.iloc[0] / sub.rho2.iloc[0]),
                    "interp": PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True),
                    "stratum": sub.stratum.iloc[0]}
    # real residuals: CRAFT and M0 endpoint errors on the test-set molecules
    import json as _json
    craft = _json.loads(CRAFT_ERR.read_text(encoding="utf-8"))
    m0 = _json.loads(M0_ERR.read_text(encoding="utf-8"))
    # measured endpoint values (eps1/eps2 at x=0/1) for residual construction
    eps_of = {}
    for _, r in t.iterrows():
        eps_of.setdefault(r.ik1, []).append(float(r.eps1))
        eps_of.setdefault(r.ik2, []).append(float(r.eps2))
    craft_res = []
    for k, v in craft.items():
        if v.get("epsilon_craft") and k in eps_of:
            craft_res.append(float(v["epsilon_craft"]) - float(np.median(eps_of[k])))
    m0_res = [float(v) - float(np.median(eps_of.get(k, [float(v)]))) for k, v in m0.items() if k in eps_of]
    craft_res = np.array(craft_res); m0_res = np.array(m0_res)
    print("residual samples", len(craft_res), len(m0_res),
          "craft mean", round(craft_res.mean(), 2), "m0 mean", round(m0_res.mean(), 2))

    rng = np.random.default_rng(20261217)
    rows = []
    for _, task in tasks.iterrows():
        g = task.group; d = gdata[g]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 401)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        for rule in ("lichtenecker", "looyenga"):
            base = rules(xg, phig, e1, e2)[rule]
            j0 = int(np.argmin(np.abs(base - task.eps_target_center)))
            x0 = float(xg[j0]); y0 = float(base[j0])
            # analytic sensitivity
            if rule == "lichtenecker":
                fx = y0 * np.log(e1 / e2); f1 = x0 * y0 / e1; f2 = (1 - x0) * y0 / e2
            else:
                y23 = y0 ** (2 / 3)
                fx = 3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3))
                f1 = x0 * y23 * e1 ** (-2 / 3); f2 = (1 - x0) * y23 * e2 ** (-2 / 3)
            s = np.sqrt(f1 ** 2 + f2 ** 2)
            for model in ("independent_gaussian", "pos_corr", "neg_corr", "same_bias",
                          "opp_bias", "relative", "hetero", "heavy_tail",
                          "craft_residual", "m0_residual"):
                n = 100
                if model == "independent_gaussian":
                    a1 = np.full(n, e1) + rng.normal(0, 1.0, n); a2 = np.full(n, e2) + rng.normal(0, 1.0, n)
                elif model == "pos_corr":
                    z = rng.normal(0, 1.0, n); a1 = e1 + z; a2 = e2 + z
                elif model == "neg_corr":
                    z = rng.normal(0, 1.0, n); a1 = e1 + z; a2 = e2 - z
                elif model == "same_bias":
                    a1 = np.full(n, e1 + 1.0); a2 = np.full(n, e2 + 1.0)
                elif model == "opp_bias":
                    a1 = np.full(n, e1 + 1.0); a2 = np.full(n, e2 - 1.0)
                elif model == "relative":
                    a1 = e1 * (1 + rng.normal(0, 0.02, n)); a2 = e2 * (1 + rng.normal(0, 0.02, n))
                elif model == "hetero":
                    s1 = 0.05 * e1; s2 = 0.02 * e2
                    a1 = e1 + rng.normal(0, s1, n); a2 = e2 + rng.normal(0, s2, n)
                elif model == "heavy_tail":
                    a1 = e1 + student_t.rvs(df=3, size=n) * 0.5
                    a2 = e2 + student_t.rvs(df=3, size=n) * 0.5
                elif model == "craft_residual":
                    a1 = e1 + rng.choice(craft_res, n); a2 = e2 + rng.choice(craft_res, n)
                elif model == "m0_residual":
                    a1 = e1 + rng.choice(m0_res, n); a2 = e2 + rng.choice(m0_res, n)
                a1 = np.maximum(1.0, a1); a2 = np.maximum(1.0, a2)
                x = xg[None, :]
                if rule == "lichtenecker":
                    arr = np.exp(x * np.log(a1[:, None]) + (1 - x) * np.log(a2[:, None]))
                else:
                    arr = (x * a1[:, None] ** (1 / 3) + (1 - x) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr - task.eps_target_center), axis=1)
                et = d["interp"](xg[j])
                hit = np.abs(et - task.eps_target_center) <= task.half_width
                rows.append({"task_id": task.task_id, "rule": rule, "error_model": model,
                             "hit_rate": float(hit.mean()),
                             "stratum": task.stratum, "half_width_tier": task.half_width_tier})
    b = pd.DataFrame(rows)
    b.to_csv(OUT / "error_propagation_matrix.csv", index=False)
    summary = {"schema": "design03b.error_propagation_matrix/v1",
               "n_rows": int(len(b)), "models": sorted(b.error_model.unique().tolist()),
               "hit_rate_by_model": b.groupby("error_model").hit_rate.mean().round(3).to_dict(),
               "hit_rate_by_model_rule": {f"{k[0]}|{k[1]}": float(v) for k, v in b.groupby(["error_model", "rule"]).hit_rate.mean().round(3).items()}}
    (OUT / "error_propagation_matrix.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                     encoding="utf-8")
    print(json.dumps(summary["hit_rate_by_model"], indent=1))
    print(json.dumps({f"{k[0]}|{k[1]}": v for k, v in summary["hit_rate_by_model_rule"].items()}, indent=1)[:800])


if __name__ == "__main__":
    main()
