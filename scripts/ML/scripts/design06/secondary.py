#!/usr/bin/env python
"""DESIGN-06 secondary splits for pre-registered finalists {M02,M04,M09,M11,M41,M47}, b=1."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import engine as EN, coefficient as CO, mixing as MX  # noqa: E402

OUT = ROOT / "outputs/design06"; MET = OUT / "metrics"
FOLDS = OUT / "folds"
SEED = 20261218
FINALISTS = ["M02", "M04", "M09", "M11", "M41", "M47"]
INPUT = {"M02": "I1", "M04": "I1", "M09": "I1", "M11": "I1", "M41": "I3", "M47": "I1"}


def hier_mse(tasks, pred):
    d = tasks[["doi", "pair_key", "T", "curve_id", "true_eps"]].copy()
    d["err2"] = (np.asarray(pred, float) - d.true_eps.to_numpy(float)) ** 2
    d = d[np.isfinite(d.err2)]
    if not len(d):
        return np.nan, np.nan
    c = d.groupby(["doi", "pair_key", "T", "curve_id"]).err2.mean()
    p = c.groupby(level=[0, 1]).mean()
    dd = p.groupby(level=0).mean()
    return float(np.sqrt(dd.mean())), float(np.sqrt(d.err2.mean()))


def main():
    curves, pts, aux, visc, diag = D.load_curves()
    tasks_all = pd.read_csv(OUT / "data/main_tasks.csv.gz")
    specs = json.loads((FOLDS / "secondary_folds.json").read_text(encoding="utf-8"))
    rows = []
    t0 = time.time()
    n_done = 0
    for spec in specs:
        split = spec["split"]; fold = spec["fold"]; test_ids = set(spec["test_curve_ids"])
        test_curves = curves[curves.curve_id.isin(test_ids)]
        if len(test_curves) == 0:
            continue
        test_pairs = set(test_curves.pair_key)
        if split == "same_pair_cross_temperature":
            train_curves = curves[~curves.curve_id.isin(test_ids)]
        else:
            train_curves = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(test_pairs))]
        if len(train_curves) < 20:
            continue
        train_pts = pts[pts.curve_id.isin(set(train_curves.curve_id))]
        tte = tasks_all[tasks_all.curve_id.isin(test_ids)].copy()
        if len(tte) == 0:
            continue
        ctx = EN.build_context_light(train_curves, train_pts, curves, seed=SEED)
        for m in FINALISTS:
            if m in ("M41", "M47"):
                pred, sd, info = CO.predict_coeff_model(m, tte, ctx, 1)
            else:
                pred, sd, st = EN.predict_physical(m, tte, ctx, 1)
            fref = MX.fref_vol(tte.x_query.to_numpy(float), tte.V_a.to_numpy(float), tte.V_b.to_numpy(float),
                               tte.eps_a.to_numpy(float), tte.eps_b.to_numpy(float))
            fail = float((~np.isfinite(pred)).mean())
            pred_used = np.where(np.isfinite(pred), pred, fref)
            hm, mic = hier_mse(tte, pred_used)
            rows.append({"split": split, "fold": fold, "model": m, "n_tasks": len(tte),
                         "n_curves": int(tte.curve_id.nunique()), "n_pairs": int(tte.pair_key.nunique()),
                         "n_dois": int(tte.doi.nunique()), "rmse_hier": hm, "rmse_micro": mic,
                         "failure_rate": fail, "n_train_curves": len(train_curves),
                         "n_removed_pair_overlap": len(curves[(~curves.curve_id.isin(test_ids)) & (curves.pair_key.isin(test_pairs))])
                         if split != "same_pair_cross_temperature" else 0})
        n_done += 1
        if n_done % 50 == 0:
            print(f"done {n_done} folds {time.time()-t0:.1f}s", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(MET / "secondary_fold_metrics.csv", index=False)
    agg = df.groupby(["split", "model"]).agg(n_folds=("fold", "nunique"), n_tasks=("n_tasks", "sum"),
                                              mean_fold_rmse=("rmse_hier", "mean"),
                                              median_fold_rmse=("rmse_hier", "median"),
                                              mean_micro_rmse=("rmse_micro", "mean"),
                                              mean_failure_rate=("failure_rate", "mean"),
                                              n_curves=("n_curves", "sum"),
                                              n_pairs=("n_pairs", "max"), n_dois=("n_dois", "max")).reset_index()
    agg.to_csv(MET / "secondary_by_split.csv", index=False)
    print(agg.round(3).to_string(index=False))
    print("secondary done folds", n_done, "time", time.time() - t0)


if __name__ == "__main__":
    main()
