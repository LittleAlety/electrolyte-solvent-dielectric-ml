#!/usr/bin/env python
"""DESIGN-06 main evaluation: 50 registered configurations, frozen main folds, common tasks.

Usage:
  python scripts/design06/evaluate.py --smoke 0       # one fold, core models
  python scripts/design06/evaluate.py --folds all     # full main CV
  python scripts/design06/evaluate.py --metrics       # combine parts + metrics
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
import data as D  # noqa: E402
from models import mixing as MX, engine as EN, coefficient as CO, association as AS, regression as RG  # noqa: E402

OUT = ROOT / "outputs/design06"
DATA = OUT / "data"
PRED = OUT / "predictions"; PRED.mkdir(parents=True, exist_ok=True)
PARTS = PRED / "_parts"; PARTS.mkdir(parents=True, exist_ok=True)
MET = OUT / "metrics"; MET.mkdir(parents=True, exist_ok=True)
FAIL = OUT / "failures"; FAIL.mkdir(parents=True, exist_ok=True)
SEED = 20261218
Z80 = 1.2815515655446004; Z95 = 1.959963984540054

STATIC_COLS = ["doi", "pair_key", "T", "stratum", "split_origin", "eps_a", "eps_b", "V_a", "V_b",
               "mu_a_D", "mu_b_D", "alpha_a_au", "alpha_b_au", "is_water", "hbd_sum", "family_str"]


def enrich(curves, tasks):
    cols = [c for c in STATIC_COLS if c in curves.columns]
    return tasks.merge(curves[["curve_id"] + cols], on="curve_id", how="left", suffixes=("", "_c"))


def fref_tasks(tasks):
    return MX.fref_vol(tasks.x_query.to_numpy(float), tasks.V_a.to_numpy(float),
                       tasks.V_b.to_numpy(float), tasks.eps_a.to_numpy(float), tasks.eps_b.to_numpy(float))


def cal_string(tasks, budget):
    out = []
    for r in tasks[[f"cal_x{k}" for k in (1, 2, 3)] + [f"cal_eps{k}" for k in (1, 2, 3)]].itertuples(index=False):
        pts = []
        for k in range(budget):
            cx, ce = r[k], r[k + 3]
            if np.isfinite(cx) and np.isfinite(ce):
                pts.append(f"{cx:.4f}:{ce:.3f}")
        out.append(";".join(pts))
    return out


def make_rows(fold, model, input_level, budget, tasks, pred, sd, status, seed=SEED, cost=None):
    n = len(tasks)
    pred = np.asarray(pred, float); sd = np.asarray(sd, float)
    status = np.asarray(status, dtype=object)
    fref = fref_tasks(tasks)
    calstr = cal_string(tasks, budget)
    ok = np.isfinite(pred)
    st = np.where(ok, status.astype(str), np.where(status.astype(str) == "OK", "FAILED_NO_PRED", status.astype(str)))
    ih = [D.input_hash(cid, x, cs, model, input_level, budget, seed)
          for cid, x, cs in zip(tasks.curve_id.to_numpy(), tasks.x_query.to_numpy(), calstr)]
    rows = pd.DataFrame({
        "run_id": f"d06-{model}-{input_level}-b{budget}-f{fold}-s{seed}",
        "fold": fold, "curve_id": tasks.curve_id.to_numpy(),
        "doi": tasks.doi.to_numpy(), "pair": tasks.pair_key.to_numpy(), "T": tasks["T"].to_numpy(),
        "x": tasks.x_query.to_numpy(), "target": tasks.true_eps.to_numpy(), "budget": budget,
        "read_points": calstr, "model": model, "seed": seed, "input_level": input_level,
        "input_hash": ih, "pred_eps": pred, "interval_lo80": pred - Z80 * sd,
        "interval_hi80": pred + Z80 * sd, "interval_lo95": pred - Z95 * sd,
        "interval_hi95": pred + Z95 * sd, "true_eps": tasks.true_eps.to_numpy(),
        "status": st, "cost": float(budget if cost is None else cost), "n_cal": int(budget),
        "fallback_eps": fref, "split_origin": tasks.split_origin.to_numpy(),
        "stratum": tasks.stratum.to_numpy(), "task_id": tasks.task_id.to_numpy(),
    })
    return rows


def run_physical(mid, test_tasks, ctx, fold):
    """Plan and run a physical/coeff model; returns list of prediction DataFrames."""
    out = []
    simple = [f"M0{i}" for i in range(1, 9)] + ["M18"]
    if mid in simple:
        base = "I3" if mid == "M17" else ("I1")
        for b in [0, 1, 2, 3]:
            pred, sd, status = EN.predict_physical(mid, test_tasks, ctx, b)
            il = base + ("+I5" if b > 0 else "")
            out.append(make_rows(fold, mid, il, b, test_tasks, pred, sd, status))
        return out
    if mid == "M17":
        for b in [0, 1, 2, 3]:
            pred, sd, status = EN.predict_physical(mid, test_tasks, ctx, b)
            out.append(make_rows(fold, mid, "I3" + ("+I5" if b > 0 else ""), b, test_tasks, pred, sd, status))
        return out
    plans = {
        "M09": ("I1", [1, 2, 3]), "M10": ("I1", [2, 3]), "M11": ("I1", [2, 3]), "M12": ("I1", [2, 3]),
        "M13": ("I1", [1, 2, 3]), "M14": ("I1", [1, 2, 3]), "M15": ("I1", [1, 2, 3]),
        "M16": ("I1", [0, 1, 2, 3]), "M19": ("I3", [1, 2, 3]), "M21": ("I3", [2, 3]),
        "M24": ("I3", [2, 3]),
        "M41": ("I3", [0, 1, 2, 3]), "M42": ("I1", [0, 1, 2, 3]), "M43": ("I3", [0, 1, 2, 3]),
        "M45": ("I3", [0, 1, 2, 3]), "M46": ("I1", [0, 1, 2, 3]),
        "M47": ("I1", [0, 1, 2, 3]), "M48": ("I3", [2, 3]),
    }
    if mid in plans:
        ilbase, budgets = plans[mid]
        for b in budgets:
            if mid in ("M41", "M42", "M43", "M45", "M46", "M47", "M48"):
                pred, sd, info = CO.predict_coeff_model(mid, test_tasks, ctx, b)
                status = np.where(np.isfinite(pred), "OK", info.astype(str))
                if mid == "M48" and b < 2:
                    continue
            else:
                pred, sd, status = EN.predict_physical(mid, test_tasks, ctx, b)
            out.append(make_rows(fold, mid, ilbase + ("+I5" if b > 0 else ""), b, test_tasks, pred, sd, status))
        return out
    return out


def predict_gp44(test_tasks, ctx, budget):
    gp = ctx.get("gp44")
    n = len(test_tasks)
    fref = fref_tasks(test_tasks)
    if gp is None:
        return fref.copy(), np.sqrt(ctx["sigma_meas"] ** 2 + 0.01), np.array(["GP44_CONTEXT_UNAVAILABLE"] * n, dtype=object)
    XT = gp["X"]; ET = gp["E"]; mu = gp["mu"]; sd = gp["sd"]
    amp = max(float(np.std(ET)), 0.1); ell = 2.0
    def kmat(A, B):
        d2 = ((A[:, None, :] - B[None, :, :]) ** 2).sum(axis=2)
        r = np.sqrt(5.0 * d2) / ell
        return amp ** 2 * (1 + r + r ** 2 / 3) * np.exp(-r)
    KTT = kmat(XT, XT) + 1e-3 * np.eye(len(XT))
    alpha = np.linalg.solve(KTT, ET)
    KTT_inv = np.linalg.inv(KTT)
    # static feature helper
    logc = np.log(np.maximum(test_tasks.eps_a.to_numpy(float), 1e-6) / np.maximum(test_tasks.eps_b.to_numpy(float), 1e-6))
    Tn = (test_tasks["T"].to_numpy(float) - 298.15) / 30.0
    hbd = test_tasks.hbd_sum.to_numpy(float) if "hbd_sum" in test_tasks else np.zeros(n)
    pred = np.full(n, np.nan); sd_out = np.full(n, np.nan)
    status = np.full(n, "OK", dtype=object)
    # cache calibration kernel terms by (curve_id, cal tuple)
    cache = {}
    for i, r in enumerate(test_tasks.itertuples(index=False)):
        q = np.array([r.x_query, logc[i], Tn[i], hbd[i]], float)
        qs = ((q - mu) / sd)[None, :]
        kqT = kmat(qs, XT)  # 1 x n
        mq = float((kqT @ alpha)[0])
        cal = []
        for k in range(1, min(budget, 3) + 1):
            cx = getattr(r, f"cal_x{k}", np.nan); ce = getattr(r, f"cal_eps{k}", np.nan)
            if np.isfinite(cx) and np.isfinite(ce):
                cal.append((float(cx), float(ce)))
        if len(cal) == 0:
            pred[i] = fref[i] + mq
            sd_out[i] = np.sqrt(ctx["sigma_meas"] ** 2 + 0.01 + max(amp ** 2 - float((kqT @ KTT_inv * kqT).sum()), 0))
            continue
        key = (r.curve_id, tuple(cal))
        if key not in cache:
            xc = np.array([c[0] for c in cal]); xe = np.array([c[1] for c in cal])
            C = np.column_stack([xc, np.full(len(xc), logc[i]), np.full(len(xc), Tn[i]), np.full(len(xc), hbd[i])])
            Cs = (C - mu) / sd
            kcT = kmat(Cs, XT)  # b x n
            Kcc = kmat(Cs, Cs)
            frefc = MX.fref_vol(xc, r.V_a, r.V_b, r.eps_a, r.eps_b)
            ycal = xe - frefc
            A = KTT_inv @ kcT.T  # n x b
            Kpost_qc_cal = kmat(qs, Cs)[0] - kqT @ A  # not cacheable for q; cache only Kpost_cc/mc
            mc = kcT @ alpha
            Kpost_cc = Kcc - kcT @ A
            cache[key] = (A, mc, Kpost_cc, ycal, Cs)
        A, mc, Kpost_cc, ycal, Cs = cache[key]
        kqc = kmat(qs, Cs)[0]
        kpost_qc = kqc - kqT @ A
        post_cov = Kpost_cc + (max(0.05, 0.25 * ctx["sigma_meas"])) ** 2 * np.eye(len(cal))
        try:
            pred[i] = fref[i] + mq + float(kpost_qc @ np.linalg.solve(post_cov, ycal - mc))
        except Exception:
            pred[i] = fref[i] + mq
        sd_out[i] = np.sqrt(ctx["sigma_meas"] ** 2 + 0.01 + max(amp ** 2 - float((kqT @ KTT_inv * kqT).sum()), 0))
    return pred, sd_out, status


def run_ml_and_aux(fold, train_curves, train_pts, test_curves, curves, train_tasks_base, test_tasks, ctx):
    """ML M31-M40, input ablation, auxiliary M28-M30, GP-residual M44."""
    out = []
    # feature cache per (train/test? split by tasks) keyed (level,budget)
    cache = {}
    def feat(tasks, cset, level, budget):
        key = (id(tasks), level, budget)
        if key not in cache:
            cache[key] = D.build_features(tasks, cset, level, budget)
        return cache[key]
    ml_models = [f"M{i}" for i in range(31, 41)]
    combos = [("I3", b, "primary") for b in (0, 1, 2, 3)] + \
             [("I0", 1, "ablation"), ("I1", 1, "ablation"), ("I2", 1, "ablation"), ("I4", 1, "ablation")]
    for level, b, tag in combos:
        ftr = feat(train_tasks_base, train_curves, level, b)
        fte = feat(test_tasks, curves, level, b)
        cols = RG.ml_feature_cols(level, fte)
        Xtr = ftr[cols].copy(); Xte = fte[cols].copy()
        ytr = train_tasks_base.true_eps.to_numpy(float)
        for mid in ml_models:
            max_train = {"M31": 1200, "M32": 1200, "M33": 1200, "M34": 1200, "M35": 800,
                         "M36": 600, "M37": 600, "M38": 600, "M39": 600, "M40": 250}.get(mid)
            pred, sd, status = RG.fit_predict_ml(mid, Xtr, ytr, Xte, seed=SEED, max_train=max_train)
            il = level + ("+I5" if b > 0 else "")
            out.append(make_rows(fold, mid, il, b, test_tasks, pred,
                                 np.full(len(test_tasks), sd if np.isfinite(sd) else 1.0), status))
    # M44 GP residual
    for b in (0, 1, 2, 3):
        pred, sd, status = predict_gp44(test_tasks, ctx, b)
        out.append(make_rows(fold, "M44", "I1+I3" + ("+I5" if b > 0 else ""), b, test_tasks, pred, sd, status))
    # auxiliary M28-M30
    for mid, auxcol in [("M28", "aux_RI_NaD"), ("M29", "aux_visc_excess"), ("M30", "aux_any_available")]:
        for b in (0, 1, 2, 3):
            ftr = feat(train_tasks_base, train_curves, "I4", b)
            fte = feat(test_tasks, curves, "I4", b)
            cols = RG.ml_feature_cols("I4", fte)
            Xtr = ftr[cols].copy(); Xte = fte[cols].copy()
            ytr = train_tasks_base.true_eps.to_numpy(float)
            if mid == "M30":
                avail_tr = ftr["aux_any_available"].to_numpy(float) > 0
                avail_te = fte["aux_any_available"].to_numpy(float) > 0
            else:
                avail_tr = ftr[auxcol].notna().to_numpy()
                avail_te = fte[auxcol].notna().to_numpy()
            pred, sig, status = RG.aux_fit_predict(Xtr, ytr, avail_tr, Xte, avail_te)
            pred = np.asarray(pred, float)
            fref = fref_tasks(test_tasks)
            fallback = (~avail_te) | (~np.isfinite(pred))
            pred = np.where(np.isfinite(pred), pred, fref)
            pred = np.where(fallback, fref, pred)
            st = np.where(fallback, "FALLBACK_M02_AUX_UNAVAILABLE", status if isinstance(status, str) else "OK")
            if isinstance(status, str) and status != "OK":
                st = np.array([status] * len(test_tasks), dtype=object)
            else:
                st = np.where(fallback, "FALLBACK_M02_AUX_UNAVAILABLE", "OK")
            sd = np.full(len(test_tasks), sig if (sig is not None and np.isfinite(sig)) else 1.0)
            out.append(make_rows(fold, mid, "I4" + ("+I5" if b > 0 else ""), b, test_tasks, pred, sd, st))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", type=int, default=None)
    ap.add_argument("--folds", default="all")
    ap.add_argument("--models", default=None)
    ap.add_argument("--metrics", action="store_true")
    ap.add_argument("--no-ml", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    curves, pts, aux, visc, diag = D.load_curves()
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    fold_map = folds.set_index("curve_id")[["fold", "component"]]
    cs, tasks_all = D.select_tasks(curves, pts)
    tasks_all = D.add_calibration(tasks_all, pts)
    tasks_all = enrich(curves, tasks_all)
    tasks_all = tasks_all.merge(fold_map, on="curve_id", how="left")
    tasks_all.to_csv(DATA / "main_tasks.csv.gz", index=False, compression="gzip")
    models = yaml.safe_load((ROOT / "configs/design06/models.yaml").read_text(encoding="utf-8"))["models"]
    reg = {m["id"]: m for m in models}
    fold_list = [args.smoke] if args.smoke is not None else list(range(5))
    if args.folds != "all" and args.folds != "main":
        fold_list = [int(x) for x in args.folds.split(",")]
    model_filter = None if args.models is None else set(args.models.split(","))
    physical_models = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M09", "M10", "M11",
                       "M12", "M13", "M14", "M15", "M16", "M17", "M18", "M19", "M21", "M24",
                       "M41", "M42", "M43", "M45", "M46", "M47", "M48"]
    for k in fold_list:
        print(f"[fold {k}] start", flush=True)
        test_ids = set(folds[folds.fold == k].curve_id)
        test_curves = curves[curves.curve_id.isin(test_ids)].copy()
        test_pairs = set(test_curves.pair_key)
        train_curves = curves[(~curves.curve_id.isin(test_ids)) & (~curves.pair_key.isin(test_pairs))].copy()
        train_pts = pts[pts.curve_id.isin(set(train_curves.curve_id))]
        test_tasks = tasks_all[tasks_all.fold == k].copy().reset_index(drop=True)
        tr_cs, tr_tasks = D.select_tasks(train_curves, train_pts)
        tr_tasks = D.add_calibration(tr_tasks, train_pts)
        tr_tasks = enrich(curves, tr_tasks)
        print(f"[fold {k}] train curves {len(train_curves)} test curves {len(test_curves)} test tasks {len(test_tasks)} train tasks {len(tr_tasks)}", flush=True)
        ctx = EN.build_context(train_curves, train_pts, curves, seed=SEED)
        # physical + coefficient
        for mid in physical_models:
            if model_filter is not None and mid not in model_filter:
                continue
            t1 = time.time()
            dfs = run_physical(mid, test_tasks, ctx, k)
            for df in dfs:
                il = df.input_level.iloc[0] if len(df) else ""
                b = int(df.budget.iloc[0]) if len(df) else 0
                p = PARTS / f"{mid}_f{k}_b{b}_{il.replace('+','_')}.csv.gz"
                df.to_csv(p, index=False, compression="gzip")
            print(f"[fold {k}] {mid} rows={sum(len(d) for d in dfs)} {time.time()-t1:.1f}s", flush=True)
        if not args.no_ml and (model_filter is None or any(m in model_filter for m in [f"M{i}" for i in range(31, 41)] + ["M28", "M29", "M30", "M44"])):
            t1 = time.time()
            dfs = run_ml_and_aux(k, train_curves, train_pts, test_curves, curves, tr_tasks, test_tasks, ctx)
            for df in dfs:
                mid = df.model.iloc[0]; il = df.input_level.iloc[0]; b = int(df.budget.iloc[0])
                p = PARTS / f"{mid}_f{k}_b{b}_{il.replace('+','_')}.csv.gz"
                df.to_csv(p, index=False, compression="gzip")
            print(f"[fold {k}] ML/aux/M44 rows={sum(len(d) for d in dfs)} {time.time()-t1:.1f}s", flush=True)
        print(f"[fold {k}] done {time.time()-t0:.1f}s", flush=True)
    print("evaluation parts written", time.time() - t0)


if __name__ == "__main__":
    main()
