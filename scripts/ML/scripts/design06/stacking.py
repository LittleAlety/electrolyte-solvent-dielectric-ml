#!/usr/bin/env python
"""DESIGN-06 M49: nested out-of-fold nonnegative stacking at b=1 (separate strategy)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import mixing as MX  # noqa: E402
import evaluate as EV  # noqa: E402

OUT = ROOT / "outputs/design06"
SEED = 20261218
BASES = ["M02", "M04", "M09", "M13", "M16"]


def base_preds(tasks, amp):
    ea = tasks.eps_a.to_numpy(float); eb = tasks.eps_b.to_numpy(float)
    Va = tasks.V_a.to_numpy(float); Vb = tasks.V_b.to_numpy(float)
    xq = tasks.x_query.to_numpy(float)
    xc = tasks.cal_x1.to_numpy(float); ec = tasks.cal_eps1.to_numpy(float)
    ok = np.isfinite(xc) & np.isfinite(ec)
    fref = MX.fref_vol(xq, Va, Vb, ea, eb)
    out = {}
    out["M02"] = fref
    out["M04"] = MX.rule_value("M04", xq, Va, Vb, ea, eb)
    # RK1
    fc = MX.fref_vol(xc, Va, Vb, ea, eb)
    A0 = np.where(ok, (ec - fc) / np.maximum(xc * (1 - xc), 1e-9), 0.0)
    out["M09"] = fref + xq * (1 - xq) * A0
    # M13 log-space single parameter
    lc = np.where(ok, (np.log(np.maximum(ec, 1e-9)) - (xc * np.log(ea) + (1 - xc) * np.log(eb))) /
                  np.maximum(xc * (1 - xc), 1e-9), 0.0)
    out["M13"] = np.exp(xq * np.log(ea) + (1 - xq) * np.log(eb) + xq * (1 - xq) * lc)
    # M16 GP (RBF)
    out16 = fref.copy()
    ell = 0.25; a2 = amp ** 2
    for i in range(len(tasks)):
        if not ok[i]:
            continue
        y = ec[i] - fc[i]
        Kcc = a2 * np.exp(-(xc[i] - xc[i]) ** 2 / (2 * ell ** 2)) + 1e-6
        kq = a2 * np.exp(-(xq[i] - xc[i]) ** 2 / (2 * ell ** 2))
        out16[i] = fref[i] + float(kq / Kcc * y)
    out["M16"] = out16
    return out


def curve_amp(train_curves, train_pts):
    vals = []
    cp = train_pts[train_pts.interior == 1]
    meta = train_curves.set_index("curve_id")
    for cid, g in cp.groupby("curve_id"):
        if cid not in meta.index:
            continue
        r = meta.loc[cid]
        E = g.eps_meas.to_numpy(float) - MX.fref_vol(g.x.to_numpy(float), r.V_a, r.V_b, r.eps_a, r.eps_b)
        vals.extend(E.tolist())
    return max(float(np.std(vals)) if len(vals) > 5 else 1.0, 0.05)


def inner_folds(curves, fold_map, k_inner=3):
    # components in training curves; assign balanced by curve count
    comp = fold_map.reindex(curves.curve_id).component.to_numpy()
    size = pd.Series(comp).value_counts().to_dict()
    roots = sorted(size, key=lambda c: (-size[c], str(c)))
    load = [0] * k_inner; rc = {}
    for c in roots:
        j = int(np.argmin(load)); rc[c] = j; load[j] += size[c]
    return np.array([rc[c] for c in comp])


def main():
    curves, pts, aux, visc, diag = D.load_curves()
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    fold_map = folds.set_index("curve_id")
    tasks_all = pd.read_csv(OUT / "data/main_tasks.csv.gz")
    rows = []
    weights_rows = []
    for k in range(5):
        test_ids = set(folds[folds.fold == k].curve_id)
        test_curves = curves[curves.curve_id.isin(test_ids)].copy()
        test_pairs = set(test_curves.pair_key)
        train_curves = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(test_pairs))].copy()
        train_pts = pts[pts.curve_id.isin(set(train_curves.curve_id))]
        infold = inner_folds(train_curves, fold_map, 3)
        X_oof = []; y_oof = []
        for j in range(3):
            itr = train_curves[infold != j]; ite = train_curves[infold == j]
            itr_pts = pts[pts.curve_id.isin(set(itr.curve_id))]
            amp = curve_amp(itr, itr_pts)
            tte = tasks_all[tasks_all.curve_id.isin(set(ite.curve_id))].copy()
            if not len(tte):
                continue
            preds = base_preds(tte, amp)
            X = np.column_stack([preds[b] for b in BASES])
            X_oof.append(X); y_oof.append(tte.true_eps.to_numpy(float))
        X = np.vstack(X_oof); y = np.concatenate(y_oof)
        w, _ = nnls(X, y)
        # residual sd on inner OOF
        sig = float(np.std(y - X @ w))
        weights_rows.append({"fold": k, "seed": SEED, **{b: float(wi) for b, wi in zip(BASES, w)},
                             "weight_sum": float(w.sum()), "oof_resid_sd": sig, "n_oof_tasks": len(y)})
        # outer test predictions
        amp = curve_amp(train_curves, train_pts)
        te = tasks_all[tasks_all.fold == k].copy()
        preds = base_preds(te, amp)
        Xte = np.column_stack([preds[b] for b in BASES])
        pred = Xte @ w
        sd = np.full(len(te), max(sig, 1e-3))
        status = np.array(["OK"] * len(te), dtype=object)
        rows.append(EV.make_rows(k, "M49", "I1+I5", 1, te, pred, sd, status, seed=SEED, cost=1.0))
    df = pd.concat(rows, ignore_index=True)
    df.to_csv(OUT / "predictions/M49.csv.gz", index=False, compression="gzip")
    pd.DataFrame(weights_rows).to_csv(OUT / "metrics/M49_stacking_weights.csv", index=False)
    print("M49 rows", len(df), "weights", pd.DataFrame(weights_rows).round(3).to_dict("records"))


if __name__ == "__main__":
    main()
