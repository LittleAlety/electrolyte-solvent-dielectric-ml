#!/usr/bin/env python
"""D01-D: experiment-acquisition study (DESIGN-01.1 fix).

Fixes vs DESIGN-01:
  * P3 and P4 are now genuinely DIFFERENT policies:
      P3 max-disagreement : pick x maximising spread among mole-linear / Lichtenecker /
                            Looyenga predictions (information-driven, target-independent);
      P4 design-error     : pick x maximising the expected design loss, i.e. the predicted
                            |eps_pred(x) - target_center| (target-driven).
  * P1 equal-spacing is fixed on a common grid (x=0.25/0.50/0.75 or 0.50 for budget 1)
    and does NOT exclude the target point from the grid; it excludes the target only from
    the acquired points (same as all policies).
  * Redlich-Kister k=1 uses n_coef=1; k=2 uses n_coef=3.
  * volume fraction from density; unique task ids; strict target isolation.
  * per-budget and per-policy hit rate with explicit denominators.

Outputs: outputs/design01/{experiment_acquisition_results.csv, experiment_acquisition_summary.json}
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

OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
TASKS = OUT / "inverse_design_tasks.csv"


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
        xgrid = np.linspace(task.allowed_x_min, task.allowed_x_max, 801)
        phi_grid = xgrid * vm1 / (xgrid * vm1 + (1 - xgrid) * vm2)
        center = float(task.eps_target_center)

        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = (np.isclose(interior.x1.to_numpy(), float(task.x_star)) &
                 np.isclose(interior.epsilon_meas.to_numpy(), center))
        cand = interior[~tmask].reset_index(drop=True)
        xs = cand.x1.to_numpy()
        if len(xs) < 1:
            continue

        # predicted spread among classical rules on the grid (open info only)
        rr = rules(xgrid, phi_grid, e1, e2)
        spread = np.max(np.vstack([rr["mole_linear"], rr["lichtenecker"], rr["looyenga"]]), axis=0) - \
            np.min(np.vstack([rr["mole_linear"], rr["lichtenecker"], rr["looyenga"]]), axis=0)
        spread_at = np.interp(xs, xgrid, spread)
        # predicted design error at each candidate x: |mean rule pred(x) - target|
        mean_rule = (rr["mole_linear"] + rr["lichtenecker"] + rr["looyenga"]) / 3.0
        derr_at = np.abs(np.interp(xs, xgrid, mean_rule) - center)

        policies = {}
        if budget == 1:
            policies["P1_equal"] = [xs[np.argmin(np.abs(xs - 0.50))]]
            policies["P2_centre"] = [xs[np.argmin(np.abs(xs - 0.50))]]
            policies["P3_maxdisagree"] = [xs[np.argmax(spread_at)]]
            policies["P4_designerr"] = [xs[np.argmax(derr_at)]]
        else:
            # 3 points: fixed 0.25/0.50/0.75 grid (nearest available measured points)
            fixed = []
            for q in (0.25, 0.50, 0.75):
                xq = xs[np.argmin(np.abs(xs - q))]
                if xq not in fixed:
                    fixed.append(xq)
            rest = [x for x in xs if x not in fixed]
            rest = sorted(rest, key=lambda x: -spread_at[np.where(xs == x)[0][0]])
            fixed += rest[:3 - len(fixed)]
            policies["P1_equal"] = sorted(fixed)
            policies["P2_centre"] = sorted(fixed)
            # 3 points by max disagreement: top-3 spread, spread over the range
            idx = np.argsort(-spread_at)[:3]
            policies["P3_maxdisagree"] = sorted(xs[idx].tolist())
            # 3 points by design error: pick 3 points spread out that maximise mean derr
            # (greedy: sort by derr desc but keep distinct x spaced by >=0.1)
            order = np.argsort(-derr_at)
            chosen = []
            for j in order:
                if all(abs(xs[j] - c) >= 0.10 for c in chosen):
                    chosen.append(float(xs[j]))
                if len(chosen) == 3:
                    break
            if len(chosen) < 3:
                chosen += [float(xs[j]) for j in order if float(xs[j]) not in chosen][:3 - len(chosen)]
            policies["P4_designerr"] = sorted(chosen)

        for pname, xcal in policies.items():
            xcal = list(dict.fromkeys(xcal))
            if len(xcal) < budget:
                continue
            acq = pd.DataFrame([cand.iloc[int(np.argmin(np.abs(xs - xq)))] for xq in xcal])
            base_cal = acq.x1.to_numpy() * e1 + (1 - acq.x1.to_numpy()) * e2
            coef = fit_rk(acq.x1.to_numpy(), acq.epsilon_meas.to_numpy() - base_cal,
                          n_coef=1 if budget == 1 else 3)
            pred = xgrid * e1 + (1 - xgrid) * e2 + apply_rk(xgrid, coef)
            i = int(np.argmin(np.abs(pred - center)))
            xrec = float(xgrid[i])
            eps_true = float(interp[g](xrec))
            rows.append({"task_id": task.task_id, "group": g, "doi": task.doi,
                         "stratum": task.stratum, "budget": budget, "policy": pname,
                         "x_rec": xrec, "eps_pred": float(pred[i]), "eps_true": eps_true,
                         "eps_target": center, "half_width": float(task.half_width),
                         "hit": abs(eps_true - center) <= float(task.half_width),
                         "abs_dev": abs(eps_true - center),
                         "abs_err_pred": abs(float(pred[i]) - eps_true),
                         "n_acq": len(xcal)})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "experiment_acquisition_results.csv", index=False)
    n_base = int(tasks[tasks.budget_measurements == 0].task_id.nunique())
    summary = {"schema": "design01.experiment_acquisition/v1.1", "n_rows": int(len(res)),
               "n_base_tasks": n_base}
    for (b, p), g in res.groupby(["budget", "policy"]):
        summary[f"b{b}:{p}"] = {"n": int(len(g)), "coverage": round(len(g) / n_base, 4),
                                "hit_rate": float(g.hit.mean()),
                                "mean_abs_dev": float(g.abs_dev.mean()),
                                "mean_abs_err": float(g.abs_err_pred.mean())}
    (OUT / "experiment_acquisition_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                             encoding="utf-8")
    for k, v in summary.items():
        if isinstance(v, dict):
            print(f"{k:24s} n={v['n']:5d} cov={v['coverage']:.2f} hit={v['hit_rate']:.3f} dev={v['mean_abs_dev']:.3f} err={v['mean_abs_err']:.3f}")


if __name__ == "__main__":
    main()
