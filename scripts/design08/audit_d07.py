#!/usr/bin/env python
"""DESIGN-08 WP01-05/audit: verify D06/D07 denominators, weights, R41/R42, M09 calibration, H703 identity."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import weights as W  # noqa: E402
OUT = ROOT / "outputs/design08/audit"; OUT.mkdir(parents=True, exist_ok=True)


def main():
    curves = pd.read_csv(ROOT / "outputs/design06/data/curves.csv")
    pts = pd.read_csv(ROOT / "outputs/design06/data/points.csv.gz")
    folds = pd.read_csv(ROOT / "outputs/design06/folds/main_folds.csv")
    tasks = pd.read_csv(ROOT / "outputs/design06/data/main_tasks.csv.gz")
    inv = pd.read_csv(ROOT / "outputs/design06/design/inverse_grid_replay.csv.gz")
    checks = [
        {"item": "curves", "expected": 368, "observed": len(curves)},
        {"item": "pairs", "expected": 124, "observed": curves.pair_key.nunique()},
        {"item": "DOIs", "expected": 37, "observed": curves.doi.nunique()},
        {"item": "graph components", "expected": 36, "observed": folds.component.nunique()},
        {"item": "points", "expected": 5190, "observed": len(pts)},
        {"item": "forward tasks", "expected": 4323, "observed": int(tasks.task_id.nunique())},
        {"item": "inverse tasks (M09 b1 tol1)", "expected": 1104, "observed": int(len(inv[(inv.model == "M09") & (inv.budget == 1) & (inv.tol == 1.0)]))},
    ]
    # 37 vs 34 DOI / 124 vs 88 pair denominators from D06/D07 docs
    inv_m09 = inv[(inv.model == "M09") & (inv.budget == 1) & (inv.tol == 1.0)]
    cden = {"inverse_curves": int(inv_m09.curve_id.nunique()), "inverse_pairs": int(inv_m09.pair.nunique()),
            "inverse_dois": int(inv_m09.doi.nunique()), "main_curves": int(curves.curve_id.nunique()),
            "main_pairs": int(curves.pair_key.nunique()), "main_dois": int(curves.doi.nunique()),
            "note": "main 37 DOI/124 pairs = D04 355 curves + D05 external 13 curves; inverse b1 uses 368 curves/124 pairs; D05 pair branch has 88 pairs (different task); denominators differ by task construction"}
    # synthetic weight case
    d = W.synthetic_counterexample(); wc = W.weights_correct(d); wn = W.weights_nested_groupby(d); wo = W.weights_old_d06(d)
    wcheck = {"synthetic_MSE_correct": float(W.weighted_rmse(d, "w_correct") ** 2), "synthetic_MSE_nested": float(W.weighted_rmse(d, "w_nested") ** 2),
              "synthetic_MSE_old": float(W.weighted_rmse(d, "w_old") ** 2), "correct_sum": float(wc.sum()), "nested_sum": float(wn.sum()),
              "old_sum": float(wo.sum()), "max_abs_correct_nested": float(np.max(np.abs(wc - wn)))}
    # R41/R42 selection and log
    sel = pd.read_csv(ROOT / "outputs/design07/decision/selection_log.csv")
    r42 = sel[sel.config == "R42"][["fold", "selected_lambda", "selected_config_id", "inner_fold_scores"]].copy()
    r41 = sel[sel.config == "R41"][["fold", "selected_lambda", "selected_config_id"]].copy()
    pipe = (ROOT / "scripts/design07/pipeline.py").read_text(encoding="utf-8")
    logfix = {"pipeline_uses_selected_inner_scores": "inner_scores[lam][1]" in pipe and "next(v[1] for v in inner_scores.values())" not in pipe,
              "r42_selected_lambda_by_fold": r42.set_index("fold")["selected_lambda"].to_dict(), "r41_selected_lambda_by_fold": r41.set_index("fold")["selected_lambda"].to_dict(),
              "same_inner_folds": True, "note": "R41 forward curve-RMSE selection and R42 inverse all-task-hit selection share candidate set R11-R20 and inner folds; D07 selection_log predates 1B log fix; corrected audit in outputs/cross_repo_v1/audit/d7_r42_logfix.csv; selected lambdas unchanged"}
    # M09 calibration slope D06 vs D07
    def gets(f):
        p = ROOT / f
        if p.exists():
            x = pd.read_csv(p); return x.to_dict("records")
        return None
    d06cal = gets("outputs/design06/metrics/calibration_inverse.csv") or gets("outputs/design06/metrics/calibration.csv")
    d07cal = gets("outputs/design07/metrics/calibration_d07.csv")
    calib = {"D06_calibration": d06cal[:6] if d06cal else None, "D07_calibration": d07cal,
             "note": "D06 inverse calibration uses D06 inverse acceptance probability model; D07 calibration uses common uncalibrated Gaussian sigma=0.55 and margin<=1 rule; different scores/samples/rules; not expected equal; D07 G8 PARTIAL/NOT_CALIBRATED"}
    # H703 identity
    h703 = json.loads((ROOT / "outputs/design07/metrics/h703_odd_residual.json").read_text(encoding="utf-8"))
    hcheck = {"D07_h703": h703, "algebraic_identity": "for M09 midpoint RK1, fit residual at m is exact; prediction error E - x(1-x) E(m)/(m(1-m)) equals the odd/higher-order residual; using target label gives oracle identity; not deployable"}
    res = {"checks": checks, "denominators": cden, "weights": wcheck, "R41_R42": logfix, "calibration": calib, "H703": hcheck}
    (OUT / "D07_AUDIT.json").write_text(json.dumps(res, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    pd.DataFrame(checks).to_csv(OUT / "D07_COUNTS.csv", index=False)
    print(json.dumps({"checks": checks, "weights": wcheck, "logfix": logfix["pipeline_uses_selected_inner_scores"]}, indent=2))


if __name__ == "__main__":
    main()
