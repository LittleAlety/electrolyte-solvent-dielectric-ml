#!/usr/bin/env python
"""D01-C: evaluate inverse-design methods on the frozen design tasks (DESIGN-01.1 fix).

Fixes vs DESIGN-01:
  * volume fraction phi1 from experimental density (mix_utils), not phi=x;
  * unique task_id per base task (group, x*, half-width tier); 1737 base tasks;
  * hit = |eps_true_at_x_rec - target_center| <= half_width (target is an interval);
  * Redlich-Kister k=1 (1 point) uses the SAME parameterisation as k=2 restricted to a1;
  * calibration points strictly exclude the target point (and any point at x_star);
  * coverage = fraction of tasks where a method produced a recommendation (denominator 1737);
  * per-stratum and per-budget reporting with explicit denominators.

Methods:
  S1_*          experimental endpoints (same DOI, matched T) + rule
  CRAFT_*       CRAFT-epsilon endpoints + rule
  M0_*          M0 ridge endpoints + rule
  S2_RK1_mole   S1 endpoints + 1-point RK calibration (budget>=1)
  S2_RK2_mole   S1 endpoints + 3-point RK calibration (budget>=3)

Outputs: outputs/design01/{design_benchmark_results.csv, design_benchmark_summary.json}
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
from mix_utils import rules, rk_basis, fit_rk, apply_rk  # noqa: E402

OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
TASKS = OUT / "inverse_design_tasks.csv"
CRAFT = OUT / "testset_endpoint_craft_predictions.json"
M0 = OUT / "testset_endpoint_m0_predictions.json"
METHODS = ["S1_mole_linear", "S1_lichtenecker", "S1_looyenga",
           "CRAFT_mole_linear", "CRAFT_lichtenecker", "CRAFT_looyenga",
           "M0_mole_linear", "M0_lichtenecker", "M0_looyenga",
           "S2_RK1_mole", "S2_RK2_mole"]


def rk_calibrate(xgrid, xcal, ycal, e1, e2, n_coef):
    base_cal = xcal * e1 + (1 - xcal) * e2
    coef = fit_rk(xcal, ycal - base_cal, n_coef=n_coef)
    return xgrid * e1 + (1 - xgrid) * e2 + apply_rk(xgrid, coef)


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(TASKS)
    craft = json.loads(CRAFT.read_text(encoding="utf-8")) if CRAFT.exists() else {}
    m0 = json.loads(M0.read_text(encoding="utf-8"))

    interp = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.x1.nunique() >= 3:
            interp[g] = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)

    rows = []
    for _, task in tasks.iterrows():
        g = task.group
        if g not in interp:
            continue
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xgrid = np.linspace(task.allowed_x_min, task.allowed_x_max, 801)
        phi_grid = xgrid * vm1 / (xgrid * vm1 + (1 - xgrid) * vm2)
        center = float(task.eps_target_center)
        budget = int(task.budget_measurements)

        preds = {}
        r1 = rules(xgrid, phi_grid, e1, e2)
        for k, v in r1.items():
            if k in ("mole_linear", "lichtenecker", "looyenga"):
                preds["S1_" + k] = v
        c1 = craft.get(task.ik1, {}).get("epsilon_craft") if craft else None
        c2 = craft.get(task.ik2, {}).get("epsilon_craft") if craft else None
        if c1 and c2 and c1 > 1 and c2 > 1:
            for k, v in rules(xgrid, phi_grid, float(c1), float(c2)).items():
                if k in ("mole_linear", "lichtenecker", "looyenga"):
                    preds["CRAFT_" + k] = v
        m1 = m0.get(task.ik1); m2 = m0.get(task.ik2)
        if m1 and m2 and m1 > 1 and m2 > 1:
            for k, v in rules(xgrid, phi_grid, float(m1), float(m2)).items():
                if k in ("mole_linear", "lichtenecker", "looyenga"):
                    preds["M0_" + k] = v

        # S2: RK calibration; calibration points exclude the target point and the x_star
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = (np.isclose(interior.x1.to_numpy(), float(task.x_star)) &
                 np.isclose(interior.epsilon_meas.to_numpy(), center))
        cand = interior[~tmask].reset_index(drop=True)
        xs = cand.x1.to_numpy()
        for k, label in ((1, "S2_RK1_mole"), (3, "S2_RK2_mole")):
            if budget < k or len(xs) < k:
                continue
            qs = (0.5,) if k == 1 else (0.25, 0.5, 0.75)
            ci = sorted({int(np.argmin(np.abs(xs - q))) for q in qs})
            if len(ci) < k:
                continue
            cal = cand.iloc[ci]
            preds[label] = rk_calibrate(xgrid, cal.x1.to_numpy(), cal.epsilon_meas.to_numpy(),
                                        e1, e2, n_coef=k)

        for name in METHODS:
            if name not in preds:
                continue
            arr = preds[name]
            i = int(np.argmin(np.abs(arr - center)))
            xrec = float(xgrid[i])
            eps_true = float(interp[g](xrec))
            rows.append({
                "task_id": task.task_id, "group": g, "doi": task.doi, "pair": task.pair,
                "stratum": task.stratum, "budget": budget, "half_width_tier": task.half_width_tier,
                "method": name, "x_rec": xrec, "eps_pred": float(arr[i]),
                "eps_true_at_xrec": eps_true, "eps_target_center": center,
                "half_width": float(task.half_width),
                "hit": bool(abs(eps_true - center) <= float(task.half_width)),
                "abs_dev": abs(eps_true - center),
                "abs_err_pred": abs(float(arr[i]) - eps_true),
                "in_target_range": bool(task.allowed_x_min <= xrec <= task.allowed_x_max),
            })
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "design_benchmark_results.csv", index=False)

    summary = {"schema": "design01.design_benchmark_results/v1.1",
               "n_base_tasks": int(tasks[tasks.budget_measurements == 0].task_id.nunique()),
               "n_task_rows": int(len(res)),
               "n_groups": int(tasks.group.nunique()),
               "by_budget_method": {}, "by_budget_best": {}}
    n_base = int(tasks[tasks.budget_measurements == 0].task_id.nunique())
    for (b, m), g in res.groupby(["budget", "method"]):
        summary["by_budget_method"][f"b{b}:{m}"] = {
            "n": int(len(g)), "coverage": round(len(g) / n_base, 4),
            "hit_rate": float(g.hit.mean()), "mean_abs_dev": float(g.abs_dev.mean()),
            "mean_abs_err_pred": float(g.abs_err_pred.mean()),
            "constraint_violation_rate": float(1 - g.in_target_range.mean()),
        }
    for b, g in res.groupby("budget"):
        agg = g.groupby("method").agg(n=("hit", "size"), hit=("hit", "mean"),
                                      dev=("abs_dev", "mean"), err=("abs_err_pred", "mean"))
        agg["coverage"] = agg.n / n_base
        summary["by_budget_best"][str(b)] = agg.round(4).to_dict(orient="index")
    # per stratum (budget 0)
    b0 = res[res.budget == 0]
    summary["by_stratum_budget0"] = {}
    for s, g in b0.groupby("stratum"):
        agg = g.groupby("method").agg(n=("hit", "size"), hit=("hit", "mean"),
                                      dev=("abs_dev", "mean"))
        summary["by_stratum_budget0"][s] = agg.round(4).to_dict(orient="index")
    (OUT / "design_benchmark_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print("n rows", len(res), "base tasks", n_base)
    for b, v in summary["by_budget_best"].items():
        print("=== budget", b)
        for m, x in sorted(v.items(), key=lambda kv: -kv[1]["hit"]):
            print(f"  {m:22s} hit {x['hit']:.3f} dev {x['dev']:.2f} n {x['n']} cov {x['coverage']:.2f}")


if __name__ == "__main__":
    main()
