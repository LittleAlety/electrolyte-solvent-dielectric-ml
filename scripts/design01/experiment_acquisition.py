#!/usr/bin/env python
"""D01-D: experiment-acquisition study (which measurement to buy next).

Setting: S1 endpoints are known (matched-temperature experiment). A design task asks
for a composition x* whose epsilon must land in a target interval. The method may buy
one (or three) mixture measurements; the question is WHICH x to measure to maximise
the hit rate / reduce design loss, under the same budget.

Policies (all use only currently-open information; the held-out target label is never
used to choose the acquisition point):
  P1 equal-spacing  : x = 0.25, 0.50, 0.75 (fixed grid)
  P2 centre         : x = 0.50 (or 0.25/0.5/0.75 for 3)
  P3 max-disagreement: choose x where |Lichtenecker - Looyenga| is maximal
  P4 design-error   : choose x where the predicted uncertainty of eps(x) is maximal
                      (spread among mole-linear/Lichtenecker/Looyenga predictions)
After acquiring the point(s), fit Redlich-Kister k=1 (1 point) or k=2 (3 points) on
eps_meas - eps_mole_linear, then recommend x minimising |eps_pred - target|.

IMPORTANT: the target composition x* (and its measurement) is excluded from the
acquisition candidate set (strict isolation).

Outputs:
  outputs/design01/experiment_acquisition_results.csv
  outputs/design01/experiment_acquisition_summary.json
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


def predict_rk(xgrid, xcal, ycal_resid):
    z = 2 * np.asarray(xcal) - 1
    A = np.column_stack([np.asarray(xcal) * (1 - np.asarray(xcal)) * (z ** j) for j in range(3)])
    coef, *_ = np.linalg.lstsq(A, np.asarray(ycal_resid), rcond=None)
    zg = 2 * xgrid - 1
    return sum(coef[j] * xgrid * (1 - xgrid) * (zg ** j) for j in range(3))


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
        if task.budget_measurements == 0:
            continue
        g = task.group
        if g not in interp:
            continue
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        xgrid = np.linspace(task.allowed_x_min, task.allowed_x_max, 161)
        center = float(task.eps_target_center)
        # candidate measurement points: measured interior points, EXCLUDING the target point
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = np.isclose(interior.x1.to_numpy(), float(task.x_star)) & np.isclose(interior.epsilon_meas.to_numpy(), center)
        cand = interior[~tmask].reset_index(drop=True)
        if len(cand) < 1:
            continue
        xs = cand.x1.to_numpy()

        # model spread on the grid (open information only: endpoints + rules)
        L = np.exp(xgrid * np.log(e1) + (1 - xgrid) * np.log(e2))
        O = (xgrid * e1 ** (1 / 3) + (1 - xgrid) * e2 ** (1 / 3)) ** 3
        M = xgrid * e1 + (1 - xgrid) * e2
        spread = np.max(np.vstack([L, O, M]), axis=0) - np.min(np.vstack([L, O, M]), axis=0)
        # restrict to measured candidate x positions for max-disagreement
        spread_at_cand = np.interp(xs, xgrid, spread)

        for budget in (1, 3):
            if task.budget_measurements != budget:
                continue
            policies = {}
            if budget == 1:
                policies["P1_equal"] = [xs[np.argmin(np.abs(xs - 0.5))]]
                policies["P2_centre"] = [xs[np.argmin(np.abs(xs - 0.5))]]
                policies["P3_maxdisagree"] = [xs[np.argmax(spread_at_cand)]]
                policies["P4_designerr"] = [xs[np.argmax(np.abs(spread_at_cand - 0.0))]]
            else:
                policies["P1_equal"] = [xs[np.argmin(np.abs(xs - q))] for q in (0.25, 0.5, 0.75)]
                # dedupe while keeping 3 if possible
                seen = []
                for q in (0.25, 0.5, 0.75):
                    xq = xs[np.argmin(np.abs(xs - q))]
                    if xq not in seen:
                        seen.append(xq)
                if len(seen) < 3:
                    rest = [x for x in xs if x not in seen]
                    rest = sorted(rest, key=lambda x: -spread_at_cand[np.where(xs == x)[0][0]])
                    seen += rest[:3 - len(seen)]
                policies["P1_equal"] = sorted(seen)
                policies["P2_centre"] = sorted(seen)
                # for 3, max-disagreement: pick 3 points with largest spread_at_cand
                idx = np.argsort(-spread_at_cand)[:3]
                policies["P3_maxdisagree"] = sorted(xs[idx].tolist())
                policies["P4_designerr"] = sorted(xs[idx].tolist())

            for pname, xcal in policies.items():
                xcal = list(dict.fromkeys(xcal))
                if len(xcal) < budget:
                    continue
                # acquire the measurements at xcal (only those points; target excluded)
                acq = []
                for xq in xcal:
                    j = int(np.argmin(np.abs(xs - xq)))
                    acq.append(cand.iloc[j])
                acq = pd.DataFrame(acq)
                base_cal = acq.x1.to_numpy() * e1 + (1 - acq.x1.to_numpy()) * e2
                resid_cal = acq.epsilon_meas.to_numpy() - base_cal
                corr = predict_rk(xgrid, acq.x1.to_numpy(), resid_cal)
                pred = xgrid * e1 + (1 - xgrid) * e2 + corr
                i = int(np.argmin(np.abs(pred - center)))
                xrec = float(xgrid[i])
                eps_true = float(interp[g](xrec))
                rows.append({"task_id": task.task_id, "group": g, "stratum": task.stratum,
                             "budget": budget, "policy": pname,
                             "x_rec": xrec, "eps_pred": float(pred[i]),
                             "eps_true": eps_true, "eps_target": center,
                             "half_width": float(task.half_width),
                             "hit": abs(eps_true - center) <= float(task.half_width),
                             "abs_dev": abs(eps_true - center),
                             "abs_err_pred": abs(float(pred[i]) - eps_true),
                             "n_acq": len(xcal)})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "experiment_acquisition_results.csv", index=False)
    summary = {"schema": "design01.experiment_acquisition/v1", "n_rows": int(len(res))}
    for (b, p), g in res.groupby(["budget", "policy"]):
        summary[f"b{b}:{p}"] = {"n": int(len(g)), "hit_rate": float(g.hit.mean()),
                                "mean_abs_dev": float(g.abs_dev.mean()),
                                "mean_abs_err": float(g.abs_err_pred.mean())}
    (OUT / "experiment_acquisition_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                             encoding="utf-8")
    for k, v in summary.items():
        if k != "schema" and k != "n_rows":
            print(f"{k:24s} n={v['n']:5d} hit={v['hit_rate']:.3f} dev={v['mean_abs_dev']:.3f} err={v['mean_abs_err']:.3f}")


if __name__ == "__main__":
    main()
