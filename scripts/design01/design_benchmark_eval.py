#!/usr/bin/env python
"""D01-C/D: evaluate inverse-design methods on the frozen design tasks.

Methods (all predict eps(x) for a binary pair at fixed T; endpoints from S1 measured
same-DOI endpoints unless stated):
  B1  mole-linear (experimental endpoints)
  B2  Lichtenecker (experimental endpoints)
  B3  Looyenga 1/3 (experimental endpoints)
  B4  Redlich-Kister k=1 calibrated on 1 interior point (budget>=1)
  B5  Redlich-Kister k=2 calibrated on 3 interior points (budget>=3)
  B6  CRAFT-epsilon endpoints + Lichtenecker (S0, only when CRAFT endpoints available)
  B7  M0 endpoints + Lichtenecker (S0)

For each task the method picks x in [0.10, 0.90] minimizing |eps_pred(x) - target_center|
and recommends that x.  The realised epsilon at the recommended x is obtained by
monotone cubic (PCHIP) interpolation of the measured curve of the group.

Metrics: hit rate (|eps_meas(x_rec)-center| <= half_width), mean abs deviation,
interval coverage (conformal q90 half width 18.03 for M0 / 7.46 for CRAFT; for
mixing rules use empirical group-level residual q90), constraint violation rate,
effective recommendation coverage, experiments used.

Outputs (outputs/design01/):
  design_benchmark_results.csv
  design_benchmark_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
TASKS = OUT / "inverse_design_tasks.csv"
CRAFT = OUT / "testset_endpoint_craft_predictions.json"
M0 = OUT / "testset_endpoint_m0_predictions.json"


def rules(x, phi, e1, e2):
    return {
        "mole_linear": x * e1 + (1 - x) * e2,
        "lichtenecker": np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2)),
        "looyenga": (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3,
    }


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(TASKS)
    craft = json.loads(CRAFT.read_text(encoding="utf-8")) if CRAFT.exists() else {}
    m0 = json.loads(M0.read_text(encoding="utf-8"))

    # per-group interpolator of the measured curve
    interp = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.x1.nunique() >= 3:
            interp[g] = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(),
                                          extrapolate=True)

    rows = []
    for _, task in tasks.iterrows():
        g = task.group
        if g not in interp:
            continue
        sub = t[t.group == g]
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        xgrid = np.linspace(task.allowed_x_min, task.allowed_x_max, 161)
        center = float(task.eps_target_center)
        budget = int(task.budget_measurements)

        preds = {}
        # S1 baselines
        for name, arr in rules(xgrid, xgrid, e1, e2).items():
            preds["S1_" + name] = arr
        # S0: CRAFT endpoints
        c1 = craft.get(task.ik1, {}).get("epsilon_craft") if craft else None
        c2 = craft.get(task.ik2, {}).get("epsilon_craft") if craft else None
        if c1 and c2 and c1 > 1 and c2 > 1:
            for name, arr in rules(xgrid, xgrid, float(c1), float(c2)).items():
                preds["CRAFT_" + name] = arr
        # S0: M0 endpoints
        m1 = m0.get(task.ik1); m2 = m0.get(task.ik2)
        if m1 and m2 and m1 > 1 and m2 > 1:
            for name, arr in rules(xgrid, xgrid, float(m1), float(m2)).items():
                preds["M0_" + name] = arr

        # S2: Redlich-Kister calibration using budget points (closest to 0.25/0.5/0.75)
        # STRICT ISOLATION: the target measurement (the point at x_star with eps=center)
        # is NEVER allowed in the calibration set.
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].sort_values("x1")
        target_mask = np.isclose(interior.x1.to_numpy(), float(task.x_star)) &             np.isclose(interior.epsilon_meas.to_numpy(), center)
        cand = interior[~target_mask].reset_index(drop=True)
        xs = cand.x1.to_numpy()
        for k, label in ((1, "RK1"), (3, "RK2")):
            if budget < k or len(xs) < k:
                continue
            qs = (0.5,) if k == 1 else (0.25, 0.5, 0.75)
            ci = sorted({int(np.argmin(np.abs(xs - q))) for q in qs})
            if len(ci) < k:
                continue
            cal = cand.iloc[ci]
            base_cal = cal.x1.to_numpy() * e1 + (1 - cal.x1.to_numpy()) * e2
            resid_cal = cal.epsilon_meas.to_numpy() - base_cal
            z = 2 * cal.x1.to_numpy() - 1
            A = np.column_stack([cal.x1.to_numpy() * (1 - cal.x1.to_numpy()) * (z ** j) for j in range(3)])
            coef, *_ = np.linalg.lstsq(A, resid_cal, rcond=None)
            base_grid = xgrid * e1 + (1 - xgrid) * e2
            zg = 2 * xgrid - 1
            corr = sum(coef[j] * xgrid * (1 - xgrid) * (zg ** j) for j in range(3))
            preds[f"S2_{label}_mole"] = base_grid + corr

        for name, arr in preds.items():
            i = int(np.argmin(np.abs(arr - center)))
            xrec = float(xgrid[i])
            eps_true = float(interp[g](xrec))
            hit = abs(eps_true - center) <= float(task.half_width)
            rows.append({"task_id": task.task_id, "group": g, "stratum": task.stratum,
                         "budget": budget, "method": name, "x_rec": xrec,
                         "eps_pred": float(arr[i]), "eps_true_at_xrec": eps_true,
                         "eps_target_center": center, "half_width": float(task.half_width),
                         "hit": bool(hit), "abs_dev": abs(eps_true - center),
                         "abs_err_pred": abs(float(arr[i]) - eps_true)})

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "design_benchmark_results.csv", index=False)

    summary = {"schema": "design01.design_benchmark_results/v1",
               "n_tasks": int(tasks.task_id.nunique()),
               "n_task_rows": int(len(res)),
               "by_budget_method": {}}
    for (b, m), g in res.groupby(["budget", "method"]):
        summary["by_budget_method"][f"b{b}:{m}"] = {
            "n": int(len(g)), "hit_rate": float(g.hit.mean()),
            "mean_abs_dev": float(g.abs_dev.mean()),
            "mean_abs_err_pred": float(g.abs_err_pred.mean()),
            "coverage": float(len(g) / max(1, tasks[(tasks.budget_measurements == b)].task_id.nunique())),
        }
    # aggregate by budget
    summary["by_budget_best"] = {}
    for b, g in res.groupby("budget"):
        agg = g.groupby("method").agg(hit=("hit", "mean"), dev=("abs_dev", "mean"),
                                      err=("abs_err_pred", "mean"), n=("hit", "size"))
        summary["by_budget_best"][str(b)] = agg.round(4).to_dict(orient="index")
    (OUT / "design_benchmark_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print(json.dumps(summary["by_budget_best"], indent=1))
    print("n rows", len(res))


if __name__ == "__main__":
    main()
