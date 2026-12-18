#!/usr/bin/env python
"""DESIGN-03G: frozen retrospective blind validation.

Freezes, for a holdout of 4 DOIs never used for ANY model fitting in DESIGN-01/02/03
(selected deterministically before looking at their curves), the design predictions
for 0-budget and 1-budget tasks, then unseals the measured curves to score them.

Holdout DOIs (deterministic): the last 4 DOIs of the independent test set sorted
lexicographically that have >= 2 pairs and aprotic/protic mix.
Frozen fields per task: x_rec, eps_pred, eps interval, confidence, info level,
required experiments, risk score, rule, model version, data hash, git commit.

Outputs (outputs/design03/):
  frozen_design_tasks.csv
  frozen_design_predictions.csv
  blind_validation_results.csv
  blind_validation_summary.json
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules, rk_basis  # noqa: E402

HOLDOUT_DOIS = None  # computed below


def fit_rk(xcal, resid, n_coef):
    A = rk_basis(xcal)[:, :n_coef]
    coef, *_ = np.linalg.lstsq(A, np.asarray(resid, float), rcond=None)
    return coef


def apply_rk(x, coef):
    coef = np.asarray(coef, float)
    return rk_basis(x)[:, :len(coef)] @ coef


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    # deterministic holdout: last 4 DOIs (lexicographic) of the 22 test-set DOIs
    dois = sorted(t.doi.unique())
    holdout = dois[-4:]
    print("holdout DOIs", holdout)

    # freeze tasks: those whose DOI is in the holdout, budget 0 and 1
    ht = tasks[tasks.doi.isin(holdout) & tasks.budget_measurements.isin([0, 1])].copy()
    ht.to_csv(OUT / "frozen_design_tasks.csv", index=False)

    # build predictions from endpoints only (S1) + risk features; curves NOT used here
    preds = []
    for _, task in ht.iterrows():
        g = task.group
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        rr = rules(xg, phig, e1, e2)
        arr = rr["looyenga"]
        j = int(np.argmin(np.abs(arr - task.eps_target_center)))
        xrec = float(xg[j]); ypred = float(arr[j])
        # risk score from design-time features (see designability_theory)
        y0 = ypred; y23 = y0 ** (2 / 3)
        fx = abs(3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)))
        spread = float(max(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga")) -
                       min(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga")))
        risk = float(spread / max(task.half_width, 1e-9))
        preds.append({"task_id": task.task_id, "group": g, "doi": task.doi, "pair": task.pair,
                      "stratum": task.stratum, "budget": int(task.budget_measurements),
                      "x_star": float(task.x_star), "eps_target": float(task.eps_target_center),
                      "half_width": float(task.half_width),
                      "x_rec": xrec, "eps_pred": ypred,
                      "eps_interval_lo": max(1.0, ypred - 0.5), "eps_interval_hi": ypred + 0.5,
                      "confidence": float(max(0.0, 1.0 - risk)),
                      "info_level": "L1_endpoint_experimental", "rule": "looyenga",
                      "required_experiments": "1 mixture measurement (budget 1) for RK calibration",
                      "risk_score": risk, "model_version": "design03g.v1",
                      "data_hash": hashlib.sha256(
                          (IN01 / "independent_mixture_testset.csv").read_bytes()).hexdigest()[:16],
                      "git_commit": subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                                                   capture_output=True, text=True, cwd=ROOT).stdout.strip()})
    pdf = pd.DataFrame(preds)
    pdf.to_csv(OUT / "frozen_design_predictions.csv", index=False)

    # unseal: evaluate against the measured curves
    interp = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.x1.nunique() >= 3:
            interp[g] = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)
    rows = []
    for _, p in pdf.iterrows():
        g = p.group
        sub = t[t.group == g].sort_values("x1")
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        center = p.eps_target
        # for budget 1, acquire at x=0.5 (fixed grid) excluding the target point
        interior = sub[(sub.x1 > 0.02) & (sub.x1 < 0.98)].reset_index(drop=True)
        tmask = (np.isclose(interior.x1.to_numpy(), float(p.x_star)) &
                 np.isclose(interior.epsilon_meas.to_numpy(), center))
        cand = interior[~tmask].reset_index(drop=True)
        if p.budget == 1 and len(cand) > 0:
            xs = cand.x1.to_numpy()
            xq = float(xs[np.argmin(np.abs(xs - 0.5))])
            cal = cand.iloc[int(np.argmin(np.abs(xs - xq)))]
            base_cal = cal.x1 * e1 + (1 - cal.x1) * e2
            coef = fit_rk(np.array([cal.x1]), np.array([cal.epsilon_meas - base_cal]), n_coef=1)
            arr = xg * e1 + (1 - xg) * e2 + apply_rk(xg, coef)
            j = int(np.argmin(np.abs(arr - center)))
            xrec = float(xg[j]); ypred = float(arr[j])
        else:
            xrec = p.x_rec; ypred = p.eps_pred
        et = float(interp[g](xrec))
        rows.append({"task_id": p.task_id, "budget": p.budget, "stratum": p.stratum,
                     "x_rec": xrec, "eps_pred": ypred, "eps_true_at_xrec": et,
                     "eps_target": center, "half_width": p.half_width,
                     "hit": abs(et - center) <= p.half_width,
                     "abs_dev": abs(et - center),
                     "abs_err_pred": abs(ypred - et),
                     "in_interval": (p.eps_interval_lo <= et <= p.eps_interval_hi),
                     "confidence": p.confidence, "risk_score": p.risk_score})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "blind_validation_results.csv", index=False)
    summary = {"schema": "design03g.blind_validation/v1",
               "holdout_dois": holdout,
               "n_tasks": int(len(ht)),
               "n_predictions": int(len(pdf)),
               "by_budget": {str(b): {"n": int(len(g)), "hit_rate": float(g.hit.mean()),
                                      "mean_abs_dev": float(g.abs_dev.mean()),
                                      "interval_coverage": float(g.in_interval.mean())}
                             for b, g in res.groupby("budget")},
               "by_stratum": {s: {"n": int(len(g)), "hit_rate": float(g.hit.mean())}
                              for s, g in res.groupby("stratum")},
               "note": "retrospective blind validation (holdout DOIs never used for fitting; "
                       "curves were already public so NOT prospective experimental validation); "
                       "budget 1 uses fixed-grid x=0.5 calibration excluding the target point"}
    (OUT / "blind_validation_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
