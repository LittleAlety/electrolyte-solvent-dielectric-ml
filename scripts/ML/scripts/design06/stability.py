#!/usr/bin/env python
"""DESIGN-06 3-seed stability for random ML models M36-M40 at b=1 (primary I3)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import regression as RG  # noqa: E402

OUT = ROOT / "outputs/design06"; MET = OUT / "metrics"
SEEDS = [20261218, 20261219, 20261220]
MODELS = ["M36", "M37", "M38", "M39", "M40"]


def hier_rmse(tasks, pred):
    d = tasks[["doi", "pair_key", "T", "curve_id", "true_eps"]].copy()
    d["err2"] = (pred - d.true_eps.to_numpy(float)) ** 2
    d = d[np.isfinite(d.err2)]
    c = d.groupby(["doi", "pair_key", "T", "curve_id"]).err2.mean()
    p = c.groupby(level=[0, 1]).mean()
    dd = p.groupby(level=0).mean()
    return float(np.sqrt(dd.mean()))


def main():
    curves, pts, aux, visc, diag = D.load_curves()
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    tasks_all = pd.read_csv(OUT / "data/main_tasks.csv.gz")
    rows = []
    for k in range(5):
        test_ids = set(folds[folds.fold == k].curve_id)
        tc = curves[curves.curve_id.isin(test_ids)]
        train = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(set(tc.pair_key)))]
        train_pts = pts[pts.curve_id.isin(set(train.curve_id))]
        cs, tr_tasks = D.select_tasks(train, train_pts)
        tr_tasks = D.add_calibration(tr_tasks, train_pts)
        # enrich like evaluate
        import evaluate as EV
        tr_tasks = EV.enrich(curves, tr_tasks)
        te = tasks_all[tasks_all.curve_id.isin(test_ids)].copy()
        ft = D.build_features(tr_tasks, train, "I3", 1)
        fe = D.build_features(te, curves, "I3", 1)
        cols = RG.ml_feature_cols("I3", fe)
        Xtr = ft[cols]; Xte = fe[cols]; y = tr_tasks.true_eps.to_numpy(float)
        for m in MODELS:
            for s in SEEDS:
                pred, sd, st = RG.fit_predict_ml(m, Xtr, y, Xte, seed=s, max_train=600)
                rows.append({"fold": k, "model": m, "seed": s, "rmse_hier": hier_rmse(te, pred),
                             "status": st})
        print("fold", k, "done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(MET / "seed_stability_M36_M40.csv", index=False)
    agg = df.groupby("model").agg(mean_rmse=("rmse_hier", "mean"), sd_rmse=("rmse_hier", "std"),
                                  min_rmse=("rmse_hier", "min"), max_rmse=("rmse_hier", "max"),
                                  n_seeds=("seed", "nunique")).reset_index()
    agg.to_csv(MET / "seed_stability_summary.csv", index=False)
    print(agg.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
