#!/usr/bin/env python
"""DESIGN-07 pipeline: prepare, fit (forward/info), inverse (T1/T2/T3), hypotheses."""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import norm
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design07"))
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import core as C  # noqa: E402
import weights as W  # noqa: E402
D6 = ROOT / "outputs/design06"; D61 = ROOT / "outputs/design06_1"
OUT = ROOT / "outputs/design07"
for sub in ["data", "folds", "predictions", "metrics", "decision", "blind", "figures"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)
DOC = ROOT / "docs/design07"; DOC.mkdir(parents=True, exist_ok=True)
SEED = C.SEED
LAMS = C.LAMS; FRACS = C.FRACS; TOLS = C.TOLS


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_state(rows):
    pd.DataFrame(rows).to_csv(OUT / "state.csv", index=False)


def prepare():
    curves, pts, folds = C.load()
    folds.to_csv(OUT / "folds/main_folds.csv", index=False)
    curves.to_csv(OUT / "data/curves.csv", index=False)
    lock = jload(D61 / "D7_INPUT_LOCK.json")
    bad = [f["path"] for f in lock["files"] if not (ROOT / f["path"]).exists() or sha(ROOT / f["path"]) != f["sha256_bytes"]]
    fr = jload(OUT / "prereg_freeze.json")
    bad2 = [f["path"] for f in fr["files"] if not (ROOT / f["path"]).exists() or sha(ROOT / f["path"]) != f["sha256"]]
    summary = {"schema": "design07.prepare/v1", "utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
               "input_lock_mismatch": bad, "prereg_mismatch": bad2,
               "n_curves": len(curves), "n_points": len(pts), "n_pairs": int(curves.pair_key.nunique()),
               "n_dois": int(curves.doi.nunique()), "fold_counts": curves.fold.value_counts().to_dict(),
               "note": "D07 reads DESIGN-06/06.1 frozen inputs read-only; no new DOI; all data retrospective"}
    (OUT / "data/prepare_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    # 90 WP ledger
    ranges = [(1, 8, "A"), (9, 22, "B"), (23, 32, "C"), (33, 44, "D"), (45, 54, "E"),
              (55, 66, "F"), (67, 76, "G"), (77, 84, "H"), (85, 90, "I")]
    titles = {
        "A": "D06.1 erratum: snapshot/weights/direction/inference/propagation/decision/delivery",
        "B": "T1 representations: Box-Cox/transforms/limits/selection/equivalence",
        "C": "T3 single measurement: RK/parity/noise/identifiability/synthetic/recovery/bounds/coverage",
        "D": "T2 inverse: targets/reachability/grids/roots/continuous/slope/error/selection/reversal/family/paired",
        "E": "T3 budgets: b=0/1/2/3, fixed/symmetric/sequential/common grid/shared cost/abstention/calibration",
        "F": "T4 microphysics: repoA version/identity/units/endpoints/structure/dipole/polarizability/induced/nonadditive/exchange/conformer/trimer/ablations",
        "G": "data independence: search/sources/duplicates/endpoints/unseen pool/label isolation/power/freeze/blind/failure",
        "H": "electrolyte gaps: carbonate/ether/nitrile/sulfone/water+protic/viscosity/cost/candidates",
        "I": "CLI/tests/rebuild/competing research/originality/independent counterexample/completion/next",
    }
    rows = []
    for a, b, letter in ranges:
        for i in range(a, b + 1):
            rows.append({"wp_id": f"{letter}{i:02d}" if letter != "A" else f"A{i:02d}",
                         "wp_range": f"{letter}{a:02d}-{letter}{b:02d}" if letter != "A" else "A01-A08",
                         "title": titles[letter], "status": "pending", "input": "D06/06.1 locked outputs",
                         "code_entry": "scripts/design07/run.py", "command": "run.py --stage all --resume",
                         "denominator": "", "artifact": "", "criterion": "see docs/design07/HYPOTHESES.csv",
                         "next_action": ""})
    write_state(rows)
    print("prepare", summary)


# ---------------- forward / info (stage fit) ----------------
def fit():
    curves, pts, folds = C.load()
    # forward Box-Cox predictions at b=1 for all 10 lambdas
    frames = []
    for lam in LAMS:
        f = C.forward_transform(curves, pts, kind="boxcox", lam=lam)
        f["fallback_eps"] = C.fref(f.x.to_numpy(float), curves.set_index("curve_id").V_a.reindex(f.curve_id).to_numpy(float),
                                   curves.set_index("curve_id").V_b.reindex(f.curve_id).to_numpy(float),
                                   curves.set_index("curve_id").eps_a.reindex(f.curve_id).to_numpy(float),
                                   curves.set_index("curve_id").eps_b.reindex(f.curve_id).to_numpy(float))
        frames.append(f)
    fb = pd.concat(frames, ignore_index=True)
    fb.to_csv(OUT / "predictions/forward_boxcox.csv.gz", index=False, compression="gzip")
    rows = []
    for lam, g in fb.groupby("lam"):
        rm_h, n_inv = C.hier_rmse(g)
        gv = g[np.isfinite(g.pred_eps)]
        rows.append({"config": C.LAM_ID[float(lam)], "lambda": float(lam), "n_tasks": len(g),
                     "n_invalid": int((~g.valid_inverse).sum()),
                     "invalid_rate": float((~g.valid_inverse).mean()),
                     "rmse_hier_fallback": rm_h,
                     "mae_valid": float((gv.pred_eps - gv.true_eps).abs().mean()) if len(gv) else np.nan,
                     "rmse_micro_fallback": float(np.sqrt(np.mean((np.where(np.isfinite(g.pred_eps), g.pred_eps, g.fallback_eps) - g.true_eps) ** 2)))})
    fw = pd.DataFrame(rows)
    fw.to_csv(OUT / "metrics/forward_rmse_by_lambda.csv", index=False)

    # info ablation R51-R54 using D06 main tasks & features; common Ridge alpha=3
    sys.path.insert(0, str(ROOT / "scripts/design06"))
    from models import regression as RG  # design06 modules read-only
    import data as D6DATA  # only feature functions; do NOT call load_curves (would rewrite D06 data)
    tasks = pd.read_csv(D6 / "data/main_tasks.csv.gz")
    cdf = pd.read_csv(D6 / "data/curves.csv")
    # attach static features needed by data.build_features (read-only)
    for col in ["ik_a", "ik_b"]:
        if col not in tasks.columns and col in cdf.columns:
            tasks = tasks.merge(cdf[["curve_id", col]], on="curve_id", how="left")
    # ensure required columns from curves merged via build_features internally; build_features uses curves lookup only
    # features: build I4 only to get all available columns; it requires tasks curve_id/x_query/cal columns
    feats = D6DATA.build_features(tasks, cdf, "I4", 1)
    fcols = RG.ml_feature_cols("I4", feats)
    feats = feats[fcols].copy()
    # fill missing static columns needed for subset definitions
    needed = ["dup_col", "gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "gfn2_polarizability_au_mean",
              "gfn2_polarizability_au_diff", "orca_sp_dipole_D_mean", "orca_sp_polarizability_au_mean",
              "gfn2_gap_ev_mean"]
    struct = ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean", "HBA_diff",
              "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean", "LogP_mean", "LogP_diff", "Heavy_mean"]
    base_cols = ["eps_a", "eps_b", "V_a", "V_b", "T", "is_water", "x", "phi_ideal", "F_ref",
                 "cal1_x", "cal1_eps", "cal1_delta", "n_cal"]
    # tasks with true eps; train per fold; same Ridge alpha=3, median impute
    from sklearn.linear_model import Ridge
    abl = {"R51_pure_endpoints_T": base_cols, "R52_plus_structure": base_cols + [c for c in struct if c in feats.columns],
           "R53_plus_dipole": base_cols + [c for c in struct if c in feats.columns] + [c for c in ["gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "orca_sp_dipole_D_mean"] if c in feats.columns],
           "R54_plus_mean_polarizability": base_cols + [c for c in struct if c in feats.columns] + [c for c in ["gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "gfn2_polarizability_au_mean", "gfn2_polarizability_au_diff", "orca_sp_polarizability_au_mean"] if c in feats.columns]}
    preds = {k: np.full(len(tasks), np.nan) for k in abl}
    tdf = tasks[["fold", "curve_id", "task_id", "x_query", "true_eps", "doi", "pair_key", "T"]].copy()
    for k in range(5):
        tr = tdf.fold != k
        for name, cols in abl.items():
            Xtr = feats.loc[tr, cols].apply(pd.to_numeric, errors="coerce")
            Xte = feats.loc[~tr, cols].apply(pd.to_numeric, errors="coerce")
            med = Xtr.median().fillna(0.0)
            Xtr = Xtr.fillna(med).fillna(0).to_numpy(float); Xte = Xte.fillna(med).fillna(0).to_numpy(float)
            y = tdf.loc[tr, "true_eps"].to_numpy(float)
            ok = np.isfinite(y)
            mdl = Ridge(alpha=3.0).fit(Xtr[ok], y[ok])
            preds[name][~tr] = mdl.predict(Xte)
    irows = []
    for name, pred in preds.items():
        d = tdf.copy(); d["pred_eps"] = pred; d["fallback_eps"] = np.nan
        # hierarchical correct-weight RMSE on valid preds
        d2 = d[np.isfinite(d.pred_eps)].copy(); d2["err2"] = (d2.pred_eps - d2.true_eps) ** 2
        d3 = d2.rename(columns={"pair_key": "pair"}); w = W.weights_correct(d3)
        rm = float(np.sqrt(np.sum(w * d3.err2) / np.sum(w)))
        irows.append({"config": name, "n_tasks": len(d), "n_pred": int(len(d2)), "rmse_hier": rm,
                      "mae": float((d2.pred_eps - d2.true_eps).abs().mean()),
                      "n_features": len(abl[name]),
                      "features": ";".join(abl[name])})
    pd.DataFrame(irows).to_csv(OUT / "metrics/info_ablation.csv", index=False)
    # H703 retrospective odd residual diagnostic (D06 M09 b=1 tasks; target labels only for retrospective explanation)
    m09 = pd.read_csv(D6 / "predictions/M09.csv.gz")
    m09 = m09[(m09.budget == 1) & (m09.input_level == "I1+I5")].copy()
    t = tasks.copy()
    # need curve endpoints/V/T and cal_x1
    m = m09.merge(t[["task_id", "cal_x1", "cal_eps1"]], on="task_id", how="left")
    # endpoints from curves via curve_id
    m = m.merge(cdf[["curve_id", "eps_a", "eps_b", "V_a", "V_b"]], on="curve_id", how="left", suffixes=("", "_c"))
    # m09 rows already have no eps_a? predictions columns include doi,pair,T,x,...; merge
    if "eps_a" not in m.columns:
        m = m.merge(cdf[["curve_id", "eps_a", "eps_b", "V_a", "V_b"]], on="curve_id", how="left")
    Va = m.V_a.to_numpy(float); Vb = m.V_b.to_numpy(float); ea = m.eps_a.to_numpy(float); eb = m.eps_b.to_numpy(float)
    x = m.x.to_numpy(float); xm = m.cal_x1.to_numpy(float); em = m.cal_eps1.to_numpy(float)
    E = m.true_eps.to_numpy(float) - C.fref(x, Va, Vb, ea, eb)
    Em = em - C.fref(xm, Va, Vb, ea, eb)
    odd = E - x * (1 - x) * Em / np.maximum(xm * (1 - xm), 1e-9)
    pred_used = np.where(np.isfinite(m.pred_eps), m.pred_eps, m.fallback_eps)
    fail = (np.abs(pred_used - m.true_eps) > 1.0).astype(int)
    ok = np.isfinite(odd)
    auc = float(roc_auc_score(fail[ok], np.abs(odd[ok]))) if len(np.unique(fail[ok])) > 1 else np.nan
    h703 = {"n_tasks": int(ok.sum()), "failure_rate": float(fail[ok].mean()), "auc_abs_odd_residual": auc,
            "corr_abs_odd_abs_error": float(np.corrcoef(np.abs(odd[ok]), np.abs(pred_used[ok] - m.true_eps[ok]))[0, 1]),
            "note": "ORACLE high-order residual uses the target measurement; retrospective explanatory only, NOT a deployable pre-target feature; H703 cannot be claimed as deployable without visible-feature validation"}
    (OUT / "metrics/h703_odd_residual.json").write_text(json.dumps(h703, indent=2, ensure_ascii=False), encoding="utf-8")
    print("fit done", fw.round(3).to_string(index=False)); print(pd.DataFrame(irows)[["config", "rmse_hier"]].round(3).to_string(index=False))


def replay_simple_baselines(curves, pts):
    rows = []
    for rid, kind in [("R01", "volume_linear"), ("R02", "looyenga"), ("R09", "mole_linear"), ("R10", "lichtenecker")]:
        df = C.replay_transform(curves, pts, kind=kind, lam=np.nan, budgets=(0, 1), grids=("dynamic", "common"))
        df["config"] = rid
        rows.append(df)
    return pd.concat(rows, ignore_index=True)


def derive_m09():
    """Convert D06 M09 inverse rows to common decision rule; reconstruct target."""
    curves, pts, folds = C.load()
    g = pd.read_csv(D6 / "design/inverse_grid_replay.csv.gz")
    g = g[g.model == "M09"].copy()
    g = g.merge(curves[["curve_id", "eps_a", "eps_b", "stratum", "family_str", "fold"]], on="curve_id", how="left", suffixes=("", "_c"))
    g["target"] = g.eps_b + g.frac * (g.eps_a - g.eps_b)
    g["accepted"] = g.margin <= g.tol
    g["truth_hit"] = (g.true_eps - g.target).abs() <= g.tol
    g["hit"] = g.accepted & g.truth_hit
    g["oracle"] = g["oracle_grid_hit"]
    g["wrong_abstention"] = (~g.accepted) & g["oracle"]
    g["abstain_reason"] = np.where(g.accepted, "", "TARGET_UNREACHABLE")
    g["valid_inverse"] = True
    g["grid"] = "dynamic"
    g["config"] = "R03"
    g = g.rename(columns={"pair": "pair_key"})
    cols = ["curve_id", "fold", "doi", "pair_key", "T", "stratum", "family_str", "split_origin", "budget",
            "grid", "frac", "tol", "x_star", "pred_eps", "target", "true_eps", "margin", "accepted", "hit",
            "truth_hit", "oracle", "wrong_abstention", "abstain_reason", "valid_inverse", "grid_size", "n_cal", "cost"]
    out = g[cols].copy()
    out = out.rename(columns={"oracle": "oracle"})
    return out


def inverse_stage():
    curves, pts, folds = C.load()
    # Box-Cox replay all lambdas
    frames = []
    for lam in LAMS:
        df = C.replay_transform(curves, pts, kind="boxcox", lam=lam, budgets=(0, 1, 2, 3), grids=("dynamic", "common"))
        df["config"] = C.LAM_ID[lam]
        frames.append(df)
    box = pd.concat(frames, ignore_index=True)
    box.to_csv(OUT / "decision/inverse_boxcox.csv.gz", index=False, compression="gzip")
    # baseline simple + M09
    simple = replay_simple_baselines(curves, pts)
    simple.to_csv(OUT / "decision/inverse_simple_baselines.csv.gz", index=False, compression="gzip")
    m09 = derive_m09()
    m09.to_csv(OUT / "decision/inverse_M09_commonrule.csv.gz", index=False, compression="gzip")
    # transforms R21,R22,R24,R25 at b=1 dynamic+common
    trans = []
    for rid, kind in [("R21", "CM"), ("R22", "KF"), ("R24", "molar"), ("R25", "sqrt")]:
        df = C.replay_transform(curves, pts, kind=kind, lam=np.nan, budgets=(1,), grids=("dynamic", "common"))
        df["config"] = rid
        trans.append(df)
    trans = pd.concat(trans, ignore_index=True)
    trans.to_csv(OUT / "decision/inverse_transforms.csv.gz", index=False, compression="gzip")

    # R42/R41/R43/R44/R45 selection per outer fold
    fb = pd.read_csv(OUT / "predictions/forward_boxcox.csv.gz")
    sel_rows = []
    fold_sel = {}
    # training curves per fold
    for k in range(5):
        test_curves = set(curves[curves.fold == k].curve_id)
        train_curves = set(curves[curves.fold != k].curve_id)
        # inverse success per lambda on training curves (inner folds; no learning, pooled mean identical; keep inner split keys)
        tr_rows = box[(box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic") & (box.curve_id.isin(train_curves))]
        # inner folds by component (3) for audit
        comps = folds[folds.curve_id.isin(train_curves)].component.unique()
        comp_df = folds[folds.curve_id.isin(train_curves)][["curve_id", "component"]].drop_duplicates()
        csize = comp_df.groupby("component").size().to_dict(); roots = sorted(csize, key=lambda c: (-csize[c], str(c)))
        load = [0, 0, 0]; rc = {}
        for cc in roots:
            j = int(np.argmin(load)); rc[cc] = j; load[j] += csize[cc]
        tr_rows = tr_rows.merge(comp_df.assign(inner=[rc[c] for c in comp_df.component]), on="curve_id", how="left")
        inner_scores = {}
        for lam, g in tr_rows.groupby("lam"):
            per_inner = []
            for j in range(3):
                gj = g[g.inner == j]
                per_inner.append(float(gj.hit.mean()) if len(gj) else np.nan)
            inner_scores[float(lam)] = (float(np.nanmean(per_inner)), per_inner)
        # R42: max inner success; tie distance to 1 then config id
        def tie_key(item):
            lam, (score, _) = item
            return (-score, abs(lam - 1.0), C.LAM_ID[lam])
        lam42 = min(inner_scores.items(), key=tie_key)[0]
        # R41: min full-curve forward RMSE on training curves (mean curve RMSE)
        ftr = fb[fb.curve_id.isin(train_curves)].copy()
        fwd_scores = {}
        for lam, g in ftr.groupby("lam"):
            g = g.copy(); g["used"] = np.where(np.isfinite(g.pred_eps), g.pred_eps, g.fallback_eps)
            g["err2"] = (g.used - g.true_eps) ** 2
            curve_rmse = g.groupby("curve_id").err2.mean().pow(0.5)
            fwd_scores[float(lam)] = float(curve_rmse.mean())
        lam41 = min(fwd_scores.items(), key=lambda kv: (kv[1], abs(kv[0] - 1.0), C.LAM_ID[kv[0]]))[0]
        # R43 local MAE: min mean abs forward error on training tasks
        mae_scores = {}
        for lam, g in ftr.groupby("lam"):
            used = np.where(np.isfinite(g.pred_eps), g.pred_eps, g.fallback_eps)
            mae_scores[float(lam)] = float(np.mean(np.abs(used - g.true_eps)))
        lam43 = min(mae_scores.items(), key=lambda kv: (kv[1], abs(kv[0] - 1.0), C.LAM_ID[kv[0]]))[0]
        # R44 regularized composition loss: margin/tol + 0.05*abstain on training inverse rows
        reg_scores = {}
        for lam, g in tr_rows.groupby("lam"):
            reg_scores[float(lam)] = float(np.mean(np.minimum(g.margin, 5.0) / 1.0 + 0.05 * (~g.accepted)))
        lam44 = min(reg_scores.items(), key=lambda kv: (kv[1], abs(kv[0] - 1.0), C.LAM_ID[kv[0]]))[0]
        # R45 worst-family loss: max worst family success among families with >=20 training tasks
        fam_scores = {}
        for lam, g in tr_rows.groupby("lam"):
            fg = g.groupby("family_str").hit.agg(["mean", "size"])
            fg = fg[fg["size"] >= 20]
            fam_scores[float(lam)] = float(fg["mean"].min()) if len(fg) else float(g.hit.mean())
        lam45 = min(fam_scores.items(), key=lambda kv: (-kv[1], abs(kv[0] - 1.0), C.LAM_ID[kv[0]]))[0]
        fold_sel[k] = {"R42": lam42, "R41": lam41, "R43": lam43, "R44": lam44, "R45": lam45}
        for rid, lam, sc in [("R42", lam42, inner_scores[lam42][0]), ("R41", lam41, fwd_scores[lam41]),
                              ("R43", lam43, mae_scores[lam43]), ("R44", lam44, reg_scores[lam44]),
                              ("R45", lam45, fam_scores[lam45])]:
            sel_row = {"fold": k, "config": rid, "selected_lambda": lam, "selected_config_id": C.LAM_ID[lam],
                       "selection_score": sc, "inner_fold_scores": next(v[1] for v in inner_scores.values()) if rid == "R42" else None}
            for lam2, (sc2, _) in inner_scores.items():
                sel_row[f"inner_success_{C.LAM_ID[lam2]}"] = sc2
            for lam2, sc2 in fwd_scores.items():
                sel_row[f"fwd_rmse_{C.LAM_ID[lam2]}"] = sc2
            sel_rows.append(sel_row)
        print(f"fold {k} selected", fold_sel[k], flush=True)
    sel = pd.DataFrame(sel_rows)
    sel.to_csv(OUT / "decision/selection_log.csv", index=False)
    (OUT / "decision/selection_per_fold.json").write_text(json.dumps({str(k): {kk: {"lambda": vv, "id": C.LAM_ID[vv]} for kk, vv in v.items()} for k, v in fold_sel.items()}, indent=2), encoding="utf-8")

    # ---- R42/R41 per-task outcomes on outer test folds ----
    def outcome_for_selected(rid, grid="dynamic", budget=1, tol=1.0):
        parts = []
        for k in range(5):
            lam = fold_sel[k][rid]
            g = box[(box.fold == k) & (box.grid == grid) & (box.budget == budget) & (box.tol == tol) &
                    (np.isclose(box.lam, lam)) & (box.config == C.LAM_ID[lam])]
            g = g.copy(); g["selection_config"] = rid
            parts.append(g)
        return pd.concat(parts, ignore_index=True)
    r42 = outcome_for_selected("R42"); r41 = outcome_for_selected("R41")
    r42.to_csv(OUT / "decision/inverse_R42.csv.gz", index=False, compression="gzip")
    r41.to_csv(OUT / "decision/inverse_R41.csv.gz", index=False, compression="gzip")
    # M09 outcome from derived D06 rows; align keys
    m09_b1 = m09[(m09.budget == 1) & (m09.tol == 1.0) & (m09.grid == "dynamic")].copy()
    # merge R42 and M09 on curve_id,frac
    a = r42[["curve_id", "fold", "doi", "pair", "frac", "tol", "budget", "grid", "hit", "accepted", "truth_hit", "oracle", "wrong_abstention", "margin", "x_star", "stratum", "family_str"]].copy()
    b = m09_b1[["curve_id", "fold", "frac", "hit", "accepted", "truth_hit", "oracle", "wrong_abstention", "margin"]].copy()
    m = a.merge(b, on=["curve_id", "fold", "frac"], suffixes=("_42", "_m09"), validate="one_to_one")
    h701 = C.component_bootstrap_diff(a, b.rename(columns={"hit": "hit"}), key_cols=("curve_id", "frac", "tol", "budget", "grid"), nboot=10000, seed=SEED) if False else None
    # direct paired diff at task level (same keys)
    m["d"] = m.hit_42.astype(float) - m.hit_m09.astype(float)
    folds_c = folds.set_index("curve_id")[["component"]]
    m = m.merge(folds_c, left_on="curve_id", right_index=True, how="left")
    gcomp = m.groupby("component")["d"].sum().reset_index()
    rng = np.random.default_rng(SEED); draws = rng.integers(0, len(gcomp), size=(10000, len(gcomp)))
    diff_draw = gcomp.d.to_numpy(float)[draws].sum(axis=1) / len(m)
    point = float(m.d.mean())
    # acceptance / accepted hit for R42 and M09, cluster bootstrap ratio
    def ratio_ci(flags_num, flags_den, nboot=10000):
        d = m.copy(); d["num"] = np.asarray(flags_num, float); d["den"] = np.asarray(flags_den, float)
        gg = d.groupby("component")[["num", "den"]].sum().reset_index()
        if gg.den.sum() == 0:
            return {"estimate": np.nan, "ci95": [np.nan, np.nan]}
        dd = rng.integers(0, len(gg), size=(nboot, len(gg)))
        num = gg.num.to_numpy(float)[dd].sum(axis=1); den = gg.den.to_numpy(float)[dd].sum(axis=1)
        val = num / np.maximum(den, 1e-12)
        return {"estimate": float(gg.num.sum() / gg.den.sum()), "ci95": [float(np.quantile(val, 0.025)), float(np.quantile(val, 0.975))]}
    h701 = {"contrast": "R42 (inner-selected lambda by inverse all-task hit) minus R03 M09 RK1",
            "primary_metric": "all-task inverse success b=1 tol=1.0 dynamic measured grid; abstention=failure",
            "n_tasks": int(len(m)), "n_clusters": int(len(gcomp)), "n_curves": int(m.curve_id.nunique()),
            "r42_all_success": float(m.hit_42.mean()), "m09_all_success": float(m.hit_m09.mean()),
            "diff_pp": point * 100.0,
            "diff_ci95_pp": [float(np.quantile(diff_draw, 0.025) * 100), float(np.quantile(diff_draw, 0.975) * 100)],
            "tail_diff_le_0": float(np.mean(diff_draw <= 0)),
            "r42_acceptance": ratio_ci(m.accepted_42, np.ones(len(m))),
            "r42_accepted_hit": ratio_ci(m.hit_42 * 1.0, m.accepted_42.astype(float)),
            "m09_acceptance": ratio_ci(m.accepted_m09, np.ones(len(m))),
            "m09_accepted_hit": ratio_ci(m.hit_m09 * 1.0, m.accepted_m09.astype(float)),
            "r42_oracle": float(m.oracle_42.mean()), "m09_oracle": float(m.oracle_m09.mean()),
            "r42_wrong_abstention": float(m.wrong_abstention_42.mean()), "m09_wrong_abstention": float(m.wrong_abstention_m09.mean()),
            "r42_invalid_inverse": int((~r42.valid_inverse).sum()),
            "selected_lambda_by_fold": {str(k): fold_sel[k]["R42"] for k in range(5)},
            "criteria": {"diff_pp_ge_3": bool(point * 100 >= 3.0), "ci_lower_gt_0": bool(np.quantile(diff_draw, 0.025) > 0),
                         "acceptance_ge_0.5": bool(ratio_ci(m.accepted_42, np.ones(len(m)))["estimate"] >= 0.5),
                         "accepted_hit_ge_0.8": bool(ratio_ci(m.hit_42 * 1.0, m.accepted_42.astype(float))["estimate"] >= 0.8),
                         "accepted_hit_ci_lower_ge_0.7": bool(ratio_ci(m.hit_42 * 1.0, m.accepted_42.astype(float))["ci95"][0] >= 0.7)},
            "note": "retrospective D01-D06 data only; no new DOI; common uncalibrated decision rule margin<=tol; forced recommendation isolation see decision table"}
    (OUT / "metrics/h701_contrast.json").write_text(json.dumps(h701, indent=2, ensure_ascii=False), encoding="utf-8")
    # equal-DOI / equal-pair / equal-family sensitivities for R42-M09
    sens = []
    for gcol in ["doi", "pair", "family_str"]:
        # m has doi? a includes doi; add if needed
        key = gcol if gcol in m.columns else None
        if key is None:
            continue
        per = m.groupby(key).d.mean()
        sens.append({"sensitivity": f"equal_{gcol}", "n_groups": int(len(per)), "mean_diff_pp": float(per.mean() * 100),
                     "median_diff_pp": float(per.median() * 100), "min_group_diff_pp": float(per.min() * 100), "max_group_diff_pp": float(per.max() * 100)})
    pd.DataFrame(sens).to_csv(OUT / "metrics/h701_sensitivities.csv", index=False)
    # ---- R41 control (forward-RMSE selected) outer inverse success + per fixed lambda ----
    r41_test = outcome_for_selected("R41")
    m41 = r41_test[["curve_id", "fold", "frac", "tol", "budget", "grid", "hit"]].merge(
        m09_b1[["curve_id", "fold", "frac", "hit"]], on=["curve_id", "fold", "frac"], suffixes=("_41", "_m09"))
    fixed = []
    for lam in LAMS:
        g = box[(box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic") & (np.isclose(box.lam, lam))]
        acc = g[g.accepted]
        fixed.append({"config": C.LAM_ID[lam], "lambda": lam, "all_success": float(g.hit.mean()),
                      "acceptance": float(g.accepted.mean()), "accepted_hit": float(acc.hit.mean()) if len(acc) else np.nan,
                      "oracle": float(g.oracle.mean()), "wrong_abstention": float(g.wrong_abstention.mean()),
                      "invalid_rate": float((~g.valid_inverse).mean()),
                      "common_success": float(g[g.grid == "dynamic"].hit.mean()) if False else np.nan})
    fixed = pd.DataFrame(fixed)
    r41_summary = {"R41_all_success": float(r41_test.hit.mean()), "R41_vs_M09_diff_pp": float((m41.hit_41.mean() - m41.hit_m09.mean()) * 100),
                   "selected_lambda_by_fold": {str(k): fold_sel[k]["R41"] for k in range(5)},
                   "note": "R41 control uses same candidate set/fold/budget/decision rule; selected by training-fold forward RMSE"}
    (OUT / "metrics/r41_control.json").write_text(json.dumps(r41_summary, indent=2), encoding="utf-8")
    fixed.to_csv(OUT / "metrics/inverse_fixed_lambda.csv", index=False)

    # ---- H702 forward RMSE for R42-selected and R41-selected vs M09 ----
    m09f = pd.read_csv(D6 / "predictions/M09.csv.gz")
    m09f = m09f[(m09f.budget == 1) & (m09f.input_level == "I1+I5")].copy()
    m09f = m09f[["curve_id", "task_id", "doi", "pair", "T", "x", "true_eps", "pred_eps", "fold"]]
    m09f = m09f.rename(columns={"pred_eps": "pred_M09"})
    def forward_eval(rid):
        vals = []
        for k in range(5):
            lam = fold_sel[k][rid]
            g = fb[(fb.fold == k) & (np.isclose(fb.lam, lam))]
            vals.append(g[["curve_id", "task_id", "true_eps", "pred_eps", "fallback_eps", "doi", "pair", "T", "x", "fold"]])
        return pd.concat(vals, ignore_index=True)
    f42 = forward_eval("R42"); f41 = forward_eval("R41")
    def fwd_rmse_join(fdf):
        mm = fdf.merge(m09f[["task_id", "pred_M09"]], on="task_id", validate="one_to_one")
        mm["used_new"] = np.where(np.isfinite(mm.pred_eps), mm.pred_eps, mm.fallback_eps)
        mm["err2_new"] = (mm.used_new - mm.true_eps) ** 2
        mm["err2_m09"] = (mm.pred_M09 - mm.true_eps) ** 2
        w = W.weights_correct(mm.rename(columns={"pair": "pair"}))
        rn = float(np.sqrt(np.sum(w * mm.err2_new) / np.sum(w))); rb = float(np.sqrt(np.sum(w * mm.err2_m09) / np.sum(w)))
        return mm, rn, rb, w
    mm42, rn42, rb42, w42 = fwd_rmse_join(f42)
    fwd = {"R42_forward_rmse": rn42, "M09_forward_rmse": rb42, "relative_reduction": float(1 - rn42 / rb42),
           "n_tasks": len(mm42), "selected_lambda_by_fold": {str(k): fold_sel[k]["R42"] for k in range(5)},
           "note": "forward b=1 raw interior tasks; invalid inverse uses frozen M02 fallback (reported); R42 selection by inverse success on training folds"}
    (OUT / "metrics/h702_forward.json").write_text(json.dumps(fwd, indent=2), encoding="utf-8")

    # ---- strategies R47-R50 using R42 selected outcomes (dynamic; common sensitivity) ----
    def selected_rows(rid, budget, tol=1.0, grid="dynamic"):
        parts = []
        for k in range(5):
            lam = fold_sel[k][rid]
            g = box[(box.fold == k) & (box.budget == budget) & (box.tol == tol) & (box.grid == grid) & (np.isclose(box.lam, lam))]
            parts.append(g)
        return pd.concat(parts, ignore_index=True)
    strat_rows = []
    for grid in ["dynamic", "common"]:
        b1 = selected_rows("R42", 1, 1.0, grid); b2 = selected_rows("R42", 2, 1.0, grid)
        keys = ["curve_id", "fold", "frac"]
        mm = b1.merge(b2, on=keys, suffixes=("_1", "_2"), validate="one_to_one")
        b1h = b1.hit.mean(); b2h = b2.hit.mean()
        # R49 trigger: add second point if b1 margin > 0.5 or b1 invalid; final outcome b2 then
        add = (mm.margin_1 > 0.5) | (~mm.valid_inverse_1)
        hit49 = np.where(add, mm.hit_2, mm.hit_1); cost49 = np.where(add, 2.0, 1.0)
        strat_rows.append({"grid": grid, "strategy": "R47_fixed_one_point", "all_success": float(mm.hit_1.mean()),
                           "acceptance": float(mm.accepted_1.mean()), "hit_among_accepted": float(mm[mm.accepted_1].hit_1.mean()) if mm.accepted_1.any() else np.nan,
                           "mean_cost": 1.0, "cost_per_hit": float(1.0 / max(mm.hit_1.mean(), 1e-9))})
        strat_rows.append({"grid": grid, "strategy": "R48_fixed_two_points", "all_success": float(mm.hit_2.mean()),
                           "acceptance": float(mm.accepted_2.mean()), "hit_among_accepted": float(mm[mm.accepted_2].hit_2.mean()) if mm.accepted_2.any() else np.nan,
                           "mean_cost": 2.0, "cost_per_hit": float(2.0 / max(mm.hit_2.mean(), 1e-9))})
        strat_rows.append({"grid": grid, "strategy": "R49_sequential_margin0.5", "all_success": float(np.mean(add & mm.hit_2 | (~add) & mm.hit_1)),
                           "acceptance": float(np.mean(add & mm.accepted_2 | (~add) & mm.accepted_1)),
                           "hit_among_accepted": float(np.sum(add & mm.hit_2 | (~add) & mm.hit_1) / max(np.sum(add & mm.accepted_2 | (~add) & mm.accepted_1), 1)),
                           "mean_cost": float(cost49.mean()), "cost_per_hit": float(cost49.sum() / max((add & mm.hit_2 | (~add) & mm.hit_1).sum(), 1)),
                           "add_second_rate": float(add.mean())})
        # R50 utility threshold sweep on b1
        for tau in [0.25, 0.5, 0.75, 1.0]:
            acc = mm.margin_1 <= tau
            h = acc & mm.truth_hit_1
            strat_rows.append({"grid": grid, "strategy": f"R50_utility_margin<={tau}", "all_success": float(h.mean()),
                               "acceptance": float(acc.mean()), "hit_among_accepted": float(h.sum() / max(acc.sum(), 1)),
                               "mean_cost": 1.0, "cost_per_hit": float(1.0 / max(h.mean(), 1e-9))})
    strat = pd.DataFrame(strat_rows)
    strat.to_csv(OUT / "metrics/strategies.csv", index=False)
    h704 = {"R49_vs_R47_cost_per_hit_gain_pct_primary_dynamic": None,
            "note": "computed from strategies.csv; second point worth buying only if cost/hit improves >=10% at equal reliability"}
    st1 = strat[(strat.grid == "dynamic")]
    if len(st1):
        r47 = st1[st1.strategy == "R47_fixed_one_point"].iloc[0]; r49 = st1[st1.strategy == "R49_sequential_margin0.5"].iloc[0]
        h704["R47_all_success"] = float(r47.all_success); h704["R49_all_success"] = float(r49.all_success)
        h704["R47_cost_per_hit"] = float(r47.cost_per_hit); h704["R49_cost_per_hit"] = float(r49.cost_per_hit)
        h704["cost_reduction_pct"] = float((r47.cost_per_hit - r49.cost_per_hit) / r47.cost_per_hit * 100)
    (OUT / "metrics/h704_sequential.json").write_text(json.dumps(h704, indent=2), encoding="utf-8")

    # ---- R27-R29 conditioned lambda assignments (use box replay rows; select lambda on training curves per group) ----
    cond_rows = []
    allc = curves[["curve_id", "eps_a", "eps_b"]].copy()
    allc["contrast_bin"] = pd.qcut(np.abs(np.log(allc.eps_a / allc.eps_b)), q=3, duplicates="drop").astype(str)
    curves = curves.merge(allc[["curve_id", "contrast_bin"]], on="curve_id", how="left")

    def add_cond(rid, group_col):
        parts = []
        for k in range(5):
            tr_curves = curves[curves.fold != k][["curve_id", "fold", "component", "stratum", "family_str", "eps_a", "eps_b", "contrast_bin"]].copy()
            tr_rows = box[(box.fold != k) & (box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic")]
            gmap = tr_curves.set_index("curve_id")[group_col].to_dict()
            tr_rows = tr_rows.copy(); tr_rows["grp"] = tr_rows.curve_id.map(gmap)
            lam_by_grp = {}
            for grp, g in tr_rows.groupby("grp"):
                sc = g.groupby("lam").hit.mean()
                if len(sc):
                    lam_by_grp[grp] = min(sc.items(), key=lambda kv: (-kv[1], abs(kv[0] - 1.0), C.LAM_ID[kv[0]]))[0]
            te_curves = curves[curves.fold == k][["curve_id", "stratum", "family_str", "eps_a", "eps_b", "contrast_bin"]].copy()
            te_map = te_curves.set_index("curve_id")[group_col].to_dict()
            for cid in set(te_curves.curve_id):
                grp = te_map.get(cid)
                lam = lam_by_grp.get(grp, fold_sel[k]["R42"])
                g = box[(box.budget == 1) & (box.tol == 1.0) & (box.grid == "dynamic") & (box.curve_id == cid) & (np.isclose(box.lam, lam))]
                if len(g):
                    g = g.copy(); g["selection_config"] = rid
                    parts.append(g)
        return pd.concat(parts, ignore_index=True)

    r27 = add_cond("R27", "family_str")
    r28 = add_cond("R28", "contrast_bin")
    r29 = add_cond("R29", "stratum")
    for nm, df in [("R27_family_shrinkage_lambda", r27), ("R28_endpoint_conditioned_lambda", r28), ("R29_structure_conditioned_lambda", r29)]:
        cond_rows.append({"config": nm, "n_tasks": len(df), "all_success": float(df.hit.mean()),
                          "acceptance": float(df.accepted.mean()),
                          "accepted_hit": float(df[df.accepted].hit.mean()) if df.accepted.any() else np.nan,
                          "oracle": float(df.oracle.mean()), "wrong_abstention": float(df.wrong_abstention.mean())})
    # R30 dual-space convex (lambda 0 and lambda 1) forward-selected weight per fold, b=1 dynamic
    r30_parts = []
    for k in range(5):
        tr = fb[(fb.fold != k) & ((np.isclose(fb.lam, 0.0)) | (np.isclose(fb.lam, 1.0)))]
        piv = tr.pivot_table(index="task_id", columns="lam", values="pred_eps", aggfunc="first")
        y = tr.drop_duplicates("task_id").set_index("task_id").true_eps
        p0 = piv.get(0.0); p1 = piv.get(1.0)
        common = p0.notna() & p1.notna() & y.notna()
        if common.sum() > 2:
            A = np.column_stack([p0[common].to_numpy(float), p1[common].to_numpy(float)])
            wv, _ = nnls(A, y[common].to_numpy(float))
            wsum = wv.sum()
            w0 = float(wv[0] / wsum) if wsum > 0 else 0.5
        else:
            w0 = 0.5
        # replay test curves with convex predictions at candidate grid
        test_curves = curves[curves.fold == k]
        cp = pts[pts.interior == 1]
        for cr in test_curves.itertuples(index=False):
            g = cp[cp.curve_id == cr.curve_id].sort_values("x")
            x_int = g.x.to_numpy(float); e_int = g.eps_meas.to_numpy(float)
            if len(x_int) < 4:
                continue
            cal_idx = C.design_cal(x_int, 1); cal_x = [x_int[cal_idx[0]]]; cal_e = [e_int[cal_idx[0]]]
            cand = [i for i in range(len(x_int)) if i not in cal_idx]
            xc = x_int[cand]; ec = e_int[cand]
            ea, eb, Va, Vb = float(cr.eps_a), float(cr.eps_b), float(cr.V_a), float(cr.V_b)
            p0c, v0, _ = C.transform_predict("boxcox", 0.0, xc, Va, Vb, ea, eb, cal_x, cal_e)
            p1c, v1, _ = C.transform_predict("boxcox", 1.0, xc, Va, Vb, ea, eb, cal_x, cal_e)
            pc = w0 * p0c + (1 - w0) * p1c
            valid = np.isfinite(pc)
            for frac in FRACS:
                target = eb + frac * (ea - eb)
                if valid.any():
                    j = int(np.argmin(np.where(valid, np.abs(pc - target), np.inf)))
                    xstar = float(xc[j]); margin = abs(pc[j] - target); acc = margin <= 1.0
                    truth_hit = abs(ec[j] - target) <= 1.0; hit = acc and truth_hit
                else:
                    xstar = np.nan; margin = np.inf; acc = False; truth_hit = False; hit = False
                oracle = bool(np.any(np.abs(ec - target) <= 1.0))
                r30_parts.append({"config": "R30_dual_space_convex", "fold": k, "curve_id": cr.curve_id, "frac": frac,
                                  "budget": 1, "tol": 1.0, "grid": "dynamic", "hit": hit, "accepted": acc,
                                  "truth_hit": truth_hit, "oracle": oracle, "wrong_abstention": (not acc) and oracle,
                                  "margin": margin, "w_lambda0": w0})
    r30 = pd.DataFrame(r30_parts)
    cond_rows.append({"config": "R30_dual_space_convex", "n_tasks": len(r30), "all_success": float(r30.hit.mean()),
                      "acceptance": float(r30.accepted.mean()),
                      "accepted_hit": float(r30[r30.accepted].hit.mean()) if r30.accepted.any() else np.nan,
                      "oracle": float(r30.oracle.mean()), "wrong_abstention": float(r30.wrong_abstention.mean())})
    pd.DataFrame(cond_rows).to_csv(OUT / "metrics/conditioned_selection.csv", index=False)

    # ---- H706 family transfer for R42 vs M09 ----
    # use pair family from curves family_str and m merged; map family membership by substr
    fam_rows = []
    for fam in ["carbonate", "ether", "nitrile", "sulfone", "alcohol"]:
        subm = m[m.family_str.str.contains(fam, na=False)] if "family_str" in m.columns else pd.DataFrame()
        if not len(subm):
            fam_rows.append({"family": fam, "n_tasks": 0, "n_curves": 0, "r42_success": np.nan, "m09_success": np.nan})
        else:
            fam_rows.append({"family": fam, "n_tasks": len(subm), "n_curves": int(subm.curve_id.nunique()),
                             "r42_success": float(subm.hit_42.mean()), "m09_success": float(subm.hit_m09.mean())})
    pd.DataFrame(fam_rows).to_csv(OUT / "metrics/family_transfer.csv", index=False)

    # ---- calibration (common uncalibrated sigma=0.55; event = truth hit at recommended x) ----
    cal_rows = []
    for label, df0 in [("R42", a), ("M09", b)]:
        for b in [1, 2, 3]:
            if label == "R42":
                g = box[(box.budget == b) & (box.tol == 1.0) & (box.grid == "dynamic")]
                # select per fold lambda
                parts = []
                for k in range(5):
                    lam = fold_sel[k]["R42"]
                    parts.append(g[(g.fold == k) & (np.isclose(g.lam, lam))])
                g = pd.concat(parts, ignore_index=True)
            else:
                g = derive_m09(); g = g[(g.budget == b) & (g.tol == 1.0) & (g.grid == "dynamic")]
            y = g.truth_hit.astype(int).to_numpy() if "truth_hit" in g.columns else g.hit.astype(int).to_numpy()
            p = np.clip(norm.cdf((1.0 - np.abs(g.margin.to_numpy(float))) / C.SIGMA_COMMON) -
                        norm.cdf((-1.0 - np.abs(g.margin.to_numpy(float))) / C.SIGMA_COMMON), 1e-9, 1 - 1e-9)
            bins = np.linspace(0, 1, 11); idx = np.clip(np.digitize(p, bins) - 1, 0, 9)
            ece = float(sum((idx == j).mean() * abs(y[idx == j].mean() - p[idx == j].mean()) for j in range(10) if (idx == j).any()))
            brier = float(np.mean((p - y) ** 2))
            # slope via logistic
            from sklearn.linear_model import LogisticRegression
            try:
                z = np.log(p / (1 - p)); lr = LogisticRegression(C=1e6).fit(z[:, None], y)
                slope = float(lr.coef_[0, 0]); intercept = float(lr.intercept_[0])
            except Exception:
                slope = intercept = np.nan
            cal_rows.append({"model": label, "budget": b, "n": len(g), "brier": brier, "ece": ece, "slope": slope,
                             "intercept": intercept, "sigma_common": C.SIGMA_COMMON, "probability_calibration": "NOT_CALIBRATED",
                             "note": "common uncalibrated Gaussian score; not a calibrated probability"})
    pd.DataFrame(cal_rows).to_csv(OUT / "metrics/calibration_d07.csv", index=False)

    # ---- power / MDE ----
    comp_d = m.groupby("component").d.mean()
    K = len(comp_d); sd = float(comp_d.std(ddof=1))
    mde_pp = float(2.8 * sd / np.sqrt(K) * 100) if K > 1 else np.nan
    power = {"n_clusters": K, "n_tasks": len(m), "observed_diff_pp": point * 100,
             "sd_component_mean_diff": sd, "approx_MDE_pp_80pct_two_sided": mde_pp,
             "note": "approximate MDE using cluster-level SD of paired differences; conditional on fixed OOF; not a substitute for new data"}
    (OUT / "metrics/power_analysis.json").write_text(json.dumps(power, indent=2), encoding="utf-8")
    print("inverse done; H701", {k: h701[k] for k in ["r42_all_success", "m09_all_success", "diff_pp", "diff_ci95_pp", "criteria"]})
    print(pd.DataFrame(cal_rows).round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", required=True, choices=["prepare", "fit", "inverse"])
    args = ap.parse_args()
    if args.stage == "prepare": prepare()
    elif args.stage == "fit": fit()
    elif args.stage == "inverse": inverse_stage()


if __name__ == "__main__":
    main()
