#!/usr/bin/env python
"""DESIGN-02B: target-oriented experiment acquisition (measure where it matters).

Compares, under the same budget (1 or 3 mixture measurements) and the same RK
calibration protocol:
  P1 fixed equal spacing      : x = 0.50 (budget 1) or 0.25/0.50/0.75 (budget 3)
  P5 target-anchored          : measure at the composition currently recommended by the
                                uncalibrated rule (x_rec of S1 Looyenga) — "verify your
                                recommendation"
  P6 target-anchored + bracket: budget 3: x_rec and the two nearest measured points on
                                either side (or nearest available)
All policies exclude the target point and its x* from the acquired set (strict isolation).

Outputs: outputs/design02/{design02b_acquisition_results.csv, design02b_acquisition_summary.json}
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
from mix_utils import rules, fit_rk, apply_rk  # noqa: E402

OUT = ROOT / "outputs/design02"
IN01 = ROOT / "outputs/design01"
TEST = IN01 / "independent_mixture_testset.csv"
TASKS = IN01 / "inverse_design_tasks.csv"
RULE = "looyenga"


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(TASKS)
    interp = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.x1.nunique() >= 3:
            interp[g] = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)

    rows = []
    for _, task in tasks.iterrows():
        budget = int(task.budget_measurements)
        if budget == 0:
            continue
        g = task.group
        if g not in interp:
            continue
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xg = np.linspace(task.allowed_x_min, task.allowed_x_max, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        center = float(task.eps_target_center)
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = (np.isclose(interior.x1.to_numpy(), float(task.x_star)) &
                 np.isclose(interior.epsilon_meas.to_numpy(), center))
        cand = interior[~tmask].reset_index(drop=True)
        xs = cand.x1.to_numpy()
        if len(xs) < 1:
            continue

        base = rules(xg, phig, e1, e2)[RULE]
        i0 = int(np.argmin(np.abs(base - center)))
        xrec0 = float(xg[i0])

        policies = {}
        if budget == 1:
            policies["P1_equal"] = [xs[np.argmin(np.abs(xs - 0.50))]]
            policies["P5_target"] = [xs[np.argmin(np.abs(xs - xrec0))]]
        else:
            fixed = []
            for q in (0.25, 0.50, 0.75):
                xq = xs[np.argmin(np.abs(xs - q))]
                if xq not in fixed:
                    fixed.append(xq)
            rest = [x for x in xs if x not in fixed]
            fixed += rest[:3 - len(fixed)]
            policies["P1_equal"] = sorted(fixed)
            # target-anchored: x_rec and the nearest measured point on each side
            anchor = xs[np.argmin(np.abs(xs - xrec0))]
            left = [x for x in xs if x < anchor - 1e-9]
            right = [x for x in xs if x > anchor + 1e-9]
            sel = [anchor]
            if left:
                sel.append(max(left))
            if right:
                sel.append(min(right))
            if len(sel) < 3:
                sel += [x for x in xs if x not in sel][:3 - len(sel)]
            policies["P6_target_bracket"] = sorted(sel)
            policies["P5_target"] = sorted(sel)

        for pname, xcal in policies.items():
            xcal = list(dict.fromkeys(xcal))
            if len(xcal) < budget:
                continue
            acq = pd.DataFrame([cand.iloc[int(np.argmin(np.abs(xs - xq)))] for xq in xcal])
            base_cal = acq.x1.to_numpy() * e1 + (1 - acq.x1.to_numpy()) * e2
            coef = fit_rk(acq.x1.to_numpy(), acq.epsilon_meas.to_numpy() - base_cal,
                          n_coef=1 if budget == 1 else 3)
            pred = xg * e1 + (1 - xg) * e2 + apply_rk(xg, coef)
            i = int(np.argmin(np.abs(pred - center)))
            xrec = float(xg[i])
            et = float(interp[g](xrec))
            rows.append({"task_id": task.task_id, "group": g, "doi": task.doi,
                         "stratum": task.stratum, "budget": budget, "policy": pname,
                         "x_rec": xrec, "eps_pred": float(pred[i]), "eps_true": et,
                         "eps_target": center, "half_width": float(task.half_width),
                         "hit": abs(et - center) <= float(task.half_width),
                         "abs_dev": abs(et - center),
                         "abs_err_pred": abs(float(pred[i]) - et),
                         "n_acq": len(xcal)})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "design02b_acquisition_results.csv", index=False)
    n_base = int(tasks[tasks.budget_measurements == 0].task_id.nunique())
    summary = {"schema": "design02b.target_acquisition/v1", "n_rows": int(len(res)),
               "n_base_tasks": n_base, "rule": RULE}
    for (b, p), g in res.groupby(["budget", "policy"]):
        summary[f"b{b}:{p}"] = {"n": int(len(g)), "coverage": round(len(g) / n_base, 4),
                                "hit_rate": float(g.hit.mean()),
                                "mean_abs_dev": float(g.abs_dev.mean()),
                                "mean_abs_err": float(g.abs_err_pred.mean())}
    # per stratum, budget 1
    for (b, p, s), g in res[res.budget == 1].groupby(["budget", "policy", "stratum"]):
        summary[f"b{b}:{p}:{s}"] = {"n": int(len(g)), "hit_rate": float(g.hit.mean()),
                                    "mean_abs_dev": float(g.abs_dev.mean())}
    (OUT / "design02b_acquisition_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                           encoding="utf-8")
    for k, v in summary.items():
        if isinstance(v, dict) and "n" in v:
            print(f"{k:32s} n={v['n']:5d} cov={v.get('coverage', 0):.2f} hit={v['hit_rate']:.3f} dev={v['mean_abs_dev']:.3f}")


if __name__ == "__main__":
    main()
