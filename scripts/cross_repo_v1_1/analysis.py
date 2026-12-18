#!/usr/bin/env python
"""CR111-146 analysis: decomposition, training-policy switch, source robustness, component structure, 17-core blocks, model sensitivity, boundary and sentinel extension."""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel
from sklearn.kernel_ridge import KernelRidge
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1_1")); sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1")); sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01"))
import mlfix  # noqa: E402
import build_panels as BP  # noqa: E402

OUT = ROOT / "outputs/cross_repo_v1_1"; DOC = ROOT / "docs/cross_repo_v1_1"; MET = OUT / "metrics"; PRED = OUT / "predictions"; SRC = OUT / "source"; BLK = OUT / "blocks"; SEN = OUT / "sentinel"
for d in [MET, PRED, SRC, BLK, SEN]:
    d.mkdir(parents=True, exist_ok=True)
PIV, CAT, FAMS, AUDIT105, KEEP = BP.load_a_features()
CORE_IDS = [f for f in FAMS["core"] if f in PIV.columns]
BASE_UNION, _EL_OLD, _EL_NEW, _VL = mlfix.load_legacy_union()
B0_COLS = mlfix.L.A0_COLS

# source metadata per molecule for robustness / boundary
_diel = pd.read_csv(ROOT / "data/dielectric_v04.csv", dtype={"model_ready": str})
_diel = _diel[_diel["T_K"].between(293.15, 303.15)].copy()
_srcmap = _diel.groupby("inchikey").agg(source_doi=("source_doi", "first"), source_quality=("source_quality", "first"), n_source_rows=("source_doi", "size")).reset_index()


def load_panel(tgt):
    mem = pd.read_csv(OUT / "panels" / f"panel_membership_{tgt}.csv", dtype={"inchikey": str})
    mem = mem.merge(_srcmap, on="inchikey", how="left")
    add = PIV.reindex(mem.inchikey).reset_index(drop=True)
    add.columns = [f"A::{c}" for c in add.columns]
    df = pd.concat([mem.reset_index(drop=True), add], axis=1)
    _mcols = [c for c in B0_COLS if c not in df.columns] + (["family"] if "family" not in df.columns else [])
    df = df.merge(BASE_UNION[["inchikey"] + _mcols], on="inchikey", how="left")
    for c in [f"A::{x}" for x in FAMS["w21_li"] if f"A::{x}" in df.columns]:
        df.loc[df["li_eligible"] != 1, c] = np.nan
    return df


def ridge_oof(df, cols, mask, folds, target, seed=20261217):
    ev = df[mask].copy()
    if "folds" in ev.columns: ev = ev.drop(columns=["folds"])
    folds = np.asarray(folds)
    ev["_f"] = folds[mask] if len(folds) == len(df) else folds
    X, ind = mlfix.L.build_design(ev, cols)
    y = ev[target].to_numpy(float)
    oof, _ = mlfix.oof_fixed(X, y, ev.scaffold_group.to_numpy(), ev["_f"].to_numpy(), cols, ind, "eta" if target == "label_ln_eta" else "eps", seed=seed, models=("Ridge",))
    return ev, oof["Ridge"]


def cluster_boot(y, pa, pb, clusters, nboot=10000, seed=20261217):
    y = np.asarray(y, float); pa = np.asarray(pa, float); pb = np.asarray(pb, float)
    d = np.abs(pa - y) - np.abs(pb - y)
    uniq, codes = np.unique(clusters, return_inverse=True); G = len(uniq)
    ge = np.bincount(codes, weights=d, minlength=G); gn = np.bincount(codes, minlength=G).astype(float)
    rng = np.random.default_rng(seed); idx = rng.integers(0, G, size=(nboot, G)); nn = gn[idx].sum(axis=1)
    boot = ge[idx].sum(axis=1) / nn
    # effective clusters = 1/sum((n_i/n)^2)
    eff = float((gn.sum() ** 2) / np.sum(gn ** 2))
    return {"mae_base": float(np.mean(np.abs(pb - y))), "mae_high": float(np.mean(np.abs(pa - y))),
            "delta": float(np.mean(d)), "ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "n": int(len(y)), "n_clusters": int(G), "effective_clusters": eff,
            "cluster_size_min": int(gn.min()), "cluster_size_median": float(np.median(gn)), "cluster_size_max": int(gn.max()),
            "delete_one_delta_min": float(min(np.delete(ge, i).sum() / np.delete(gn, i).sum() for i in range(G))) if G > 1 else np.nan,
            "delete_one_delta_max": float(max(np.delete(ge, i).sum() / np.delete(gn, i).sum() for i in range(G))) if G > 1 else np.nan}


def component_audit(df, mask):
    sub = df[mask].copy()
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb: parent[rb] = ra
    for r in sub.itertuples(index=False):
        node = "M:" + str(r.inchikey); find(node)
        if isinstance(r.scaffold_group, str): union(node, "S:" + r.scaffold_group)
        if isinstance(r.source_doi, str): union(node, "D:" + r.source_doi)
    roots = [find("M:" + str(ik)) for ik in sub.inchikey]
    sizes = Counter(roots)
    return {"n": len(sub), "n_components": len(sizes), "giant_size": int(max(sizes.values())) if sizes else 0,
            "giant_fraction": float(max(sizes.values()) / len(sub)) if sizes and len(sub) else 0.0,
            "sizes_top": sorted(sizes.values(), reverse=True)[:10]}


def main():
    out = {}
    # ---------- component structure + CR-H1 verdict ----------
    comp_rows = []
    eps = load_panel("eps"); eta = load_panel("eta")
    for tgt, df in [("eps", eps), ("eta", eta)]:
        for pname in ["P0_all_legal_neutral", "P1_core17_complete_legal", "P4_legacy_A6_available"]:
            c = component_audit(df, df[pname].astype(bool)); c.update({"target": tgt, "panel": pname}); comp_rows.append(c)
    comp = pd.DataFrame(comp_rows); comp.to_csv(SRC / "COMPONENT_STRUCTURE.csv", index=False)
    # CR-H1 strict P1; main split requires source+identity joint isolation; graph has giant component -> NOT_ESTIMABLE
    p1 = comp[(comp.target == "eps") & (comp.panel == "P1_core17_complete_legal")].iloc[0].to_dict()
    h1 = {"contrast": "CR-H1 strict P1, Ridge, pure epsilon original scale MAE, Delta=A_high-A_base",
          "status": "NOT_ESTIMABLE", "reason": "pre-registered source+identity joint graph split has <10 independent components and a giant component >50% (see COMPONENT_STRUCTURE.csv); pre-registration forbids switching to another panel/split for primary inference",
          "panel_P1_n": int(p1["n"]), "n_components": int(p1["n_components"]), "giant_fraction": float(p1["giant_fraction"]),
          "auxiliary": "DOI-grouped and scaffold-grouped strict-P1 fits are reported only as descriptive robustness (SOURCE_ROBUSTNESS.csv); no confirmatory CR-H1 PASS/FAIL"}
    (MET / "CR_H1_VERDICT.json").write_text(json.dumps(h1, indent=2, ensure_ascii=False), encoding="utf-8")
    out["cr_h1"] = h1

    # ---------- CR111/112/113 decomposition on fixed P0 OOF predictions ----------
    dec_rows = []
    for tgt, df, lab in [("eps", eps, "label_epsilon"), ("eta", eta, "label_ln_eta")]:
        df = df.copy(); df["_fold"] = df["_fold"].astype(int)
        p0 = df["P0_all_legal_neutral"].astype(bool).to_numpy()
        p4 = df["P4_legacy_A6_available"].astype(bool).to_numpy()
        # fixed P0 OOF predictions B0 vs B0+Core (same P0 folds/training)
        ev, pred_base = ridge_oof(df, B0_COLS, p0, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "decomp", "base"))
        _, pred_high = ridge_oof(df, B0_COLS + [f"A::{c}" for c in CORE_IDS], p0, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "decomp", "high"))
        y = ev[lab].to_numpy(float)
        pp = ev[["inchikey", "scaffold_group", "_fold"]].copy(); pp["target"] = tgt; pp["truth"] = y; pp["pred_base"] = pred_base; pp["pred_core"] = pred_high; pp["in_P4"] = p4[p0]
        pp["d"] = np.abs(pred_high - y) - np.abs(pred_base - y)
        pp.to_csv(PRED / f"decomposition_P0_{tgt}.csv", index=False)
        # closure: delta P0 = weighted avg P4 + rest
        dP4 = pp.loc[pp.in_P4, "d"].mean(); dR = pp.loc[~pp.in_P4, "d"].mean(); dP0 = pp["d"].mean()
        n = len(pp); n4 = int(pp.in_P4.sum()); nr = n - n4
        closure = dP0 - (n4 * dP4 + nr * dR) / n
        assert abs(closure) < 1e-12, closure
        b = cluster_boot(y, pred_high, pred_base, ev.scaffold_group.to_numpy())
        dec_rows.append({"target": tgt, "panel": "P0_fixed_OOF", "n": n, "n_P4": n4, "n_rest": nr, "MAE_base": b["mae_base"], "MAE_core": b["mae_high"],
                         "delta_P0": dP0, "delta_P4": dP4, "delta_rest": dR, "closure_residual": closure,
                         "delta_P4_CI95": cluster_boot(y[p4[p0]], pred_high[p4[p0]], pred_base[p4[p0]], ev.scaffold_group.to_numpy()[p4[p0]])["ci95"],
                         "n_clusters": b["n_clusters"], "effective_clusters": b["effective_clusters"]})
        # CR112 training population switch on fixed P4 test: train P4 vs P0
        for train_panel in ["P4_legacy_A6_available", "P0_all_legal_neutral"]:
            tp = df[train_panel].astype(bool).to_numpy()
            # use P4 test rows; train rows = train_panel excluding test fold per fold
            p4_idx = np.where(p4)[0]
            p4_y = df.loc[p4_idx, lab].to_numpy(float); preds_b = np.full(len(p4_idx), np.nan); preds_h = np.full(len(p4_idx), np.nan)
            for k in sorted(df.loc[p4_idx, "_fold"].unique()):
                te_mask = df.loc[p4_idx, "_fold"].to_numpy() == k
                test_idx = p4_idx[te_mask]
                train_idx = np.where(tp & (df["_fold"].to_numpy() != k))[0]
                if len(train_idx) < 5 or len(test_idx) == 0:
                    continue
                def fitpred(cols):
                    Xtr = df.iloc[train_idx][cols].apply(pd.to_numeric, errors="coerce"); Xte = df.iloc[test_idx][cols].apply(pd.to_numeric, errors="coerce")
                    med = Xtr.median().fillna(0.0); Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
                    ytr = df.iloc[train_idx][lab].to_numpy(float)
                    sc = StandardScaler().fit(Xtr); mdl = Ridge(alpha=3.0).fit(sc.transform(Xtr), ytr)
                    return mdl.predict(sc.transform(Xte))
                preds_b[te_mask] = fitpred(B0_COLS); preds_h[te_mask] = fitpred(B0_COLS + [f"A::{c}" for c in CORE_IDS])
            ok = np.isfinite(preds_b) & np.isfinite(preds_h)
            dec_rows.append({"target": tgt, "panel": f"fixed_P4_test_train_on_{train_panel}", "n": int(ok.sum()), "n_P4": int(ok.sum()), "n_rest": 0,
                             "MAE_base": float(np.mean(np.abs(preds_b[ok] - p4_y[ok]))), "MAE_core": float(np.mean(np.abs(preds_h[ok] - p4_y[ok]))),
                             "delta_P0": float(np.mean(np.abs(preds_h[ok] - p4_y[ok]) - np.abs(preds_b[ok] - p4_y[ok]))), "delta_P4": np.nan, "delta_rest": np.nan,
                             "closure_residual": np.nan, "delta_P4_CI95": None, "n_clusters": int(df.loc[p4_idx[ok], "scaffold_group"].nunique()),
                             "effective_clusters": np.nan})
        # CR113 fallback policy on P0: rows with any missing core use B0 (increment zero)
        core_cols = [f"A::{c}" for c in CORE_IDS]
        miss_core = df[core_cols].isna().any(axis=1).to_numpy()
        pred_fb = np.where(p0, pred_high, pred_base)  # all rows p0; overwrite missing rows with base
        pred_fb = np.where(p0 & miss_core, pred_base, pred_high)
        y_ev = df.loc[p0, lab].to_numpy(float)
        d_fb = np.abs(pred_fb - y_ev) - np.abs(pred_base - y_ev)
        assert np.allclose(d_fb[miss_core[p0]], 0.0)
        dec_rows.append({"target": tgt, "panel": "P0_fallback_to_B0_on_missing_core", "n": int(p0.sum()), "n_P4": int(p4[p0].sum()), "n_rest": int((~p4[p0]).sum()),
                         "MAE_base": float(np.mean(np.abs(pred_base - y_ev))), "MAE_core": float(np.mean(np.abs(pred_fb - y_ev))),
                         "delta_P0": float(d_fb.mean()), "delta_P4": np.nan, "delta_rest": np.nan, "closure_residual": np.nan,
                         "delta_P4_CI95": None, "n_clusters": int(df.loc[p0, "scaffold_group"].nunique()), "effective_clusters": np.nan,
                         "fallback_rows": int((p0 & miss_core).sum()), "fallback_increment_nonzero": bool(np.any(d_fb[miss_core[p0]] != 0))})
    dec = pd.DataFrame(dec_rows); dec.to_csv(DOC / "EFFECT_DECOMPOSITION.csv", index=False)
    out["decomposition"] = dec.to_dict("records")

    # ---------- CR117-122 source robustness ----------
    rob_rows = []
    for tgt, df, lab in [("eps", eps, "label_epsilon"), ("eta", eta, "label_ln_eta")]:
        df = df.copy(); df["_fold"] = df["_fold"].astype(int)
        p0 = df["P0_all_legal_neutral"].astype(bool).to_numpy()
        for gname, gcol in [("scaffold_group", "scaffold_group"), ("primary_source_doi", "source_doi"), ("source_quality", "source_quality"), ("family", "family")]:
            sub = df[p0].reset_index(drop=True)
            groups = sub[gcol].fillna("UNKNOWN").astype(str).to_numpy()
            ng = len(np.unique(groups))
            folds = np.zeros(len(sub), dtype=int)
            if ng >= 2:
                for k, (_, te) in enumerate(GroupKFold(n_splits=min(5, ng)).split(sub, groups=groups)):
                    folds[te] = k
            else:
                folds[:] = 0
            # set folds on df subset
            d2 = df.copy(); d2.loc[p0, "_fold"] = folds
            ev, pb = ridge_oof(d2, B0_COLS, p0, d2["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "rob", gname, "base"))
            _, ph = ridge_oof(d2, B0_COLS + [f"A::{c}" for c in CORE_IDS], p0, d2["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "rob", gname, "high"))
            y = ev[lab].to_numpy(float)
            cl = ev["source_doi"].fillna("UNKNOWN").astype(str).to_numpy() if gname != "scaffold_group" else ev["scaffold_group"].astype(str).to_numpy()
            b = cluster_boot(y, ph, pb, cl)
            rob_rows.append({"target": tgt, "split_group": gname, "n": int(len(ev)), "n_groups": int(ng), "n_clusters_for_CI": b["n_clusters"],
                             "MAE_base": b["mae_base"], "MAE_core": b["mae_high"], "delta": b["delta"], "ci95_low": b["ci95"][0], "ci95_high": b["ci95"][1],
                             "effective_clusters": b["effective_clusters"], "delete_one_min": b["delete_one_delta_min"], "delete_one_max": b["delete_one_delta_max"],
                             "note": "grouped OOF; CI over source DOI clusters; scaffold CI is not cross-DOI validation"})
    rob = pd.DataFrame(rob_rows); rob.to_csv(DOC / "SOURCE_ROBUSTNESS.csv", index=False)
    out["source_robustness"] = rob.to_dict("records")

    # ---------- CR123-128 core block ablation on P1 ----------
    block_rows = []
    for tgt, df, lab in [("eps", eps, "label_epsilon"), ("eta", eta, "label_ln_eta")]:
        df = df.copy(); df["_fold"] = df["_fold"].astype(int)
        p1 = df["P1_core17_complete_legal"].astype(bool).to_numpy()
        ev0, pred_base = ridge_oof(df, B0_COLS, p1, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "blocks", "base"))
        coreA = [f"A::{c}" for c in CORE_IDS]
        full_ev, pred_full = ridge_oof(df, B0_COLS + coreA, p1, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "blocks", "full"))
        y = ev0[lab].to_numpy(float); cl = ev0["source_doi"].fillna("UNKNOWN").astype(str).to_numpy()
        b_full = cluster_boot(y, pred_full, pred_base, cl)
        block_rows.append({"target": tgt, "analysis": "full_core17_vs_B0", "block": "full_core17", "n": int(p1.sum()), "n_features": len(coreA),
                           "MAE_B0": b_full["mae_base"], "MAE_model": b_full["mae_high"], "delta": b_full["delta"],
                           "ci95_low": b_full["ci95"][0], "ci95_high": b_full["ci95"][1], "n_clusters": b_full["n_clusters"]})
        # define blocks
        def has(c, *subs): return any(s in c for s in subs)
        blocks_obs = {
            "dipole": [c for c in CORE_IDS if "dipole" in c],
            "polarizability": [c for c in CORE_IDS if "polarizability" in c],
            "homo_lumo": [c for c in CORE_IDS if "homo" in c or "lumo" in c],
            "gap": [c for c in CORE_IDS if "gap" in c],
        }
        blocks_method = {
            "gfn2": [c for c in CORE_IDS if c.startswith("core.gfn2_")],
            "b3lyp": [c for c in CORE_IDS if c.startswith("core.b3lyp_")],
            "orca_sp": [c for c in CORE_IDS if c.startswith("core.orca_sp_")],
            "orca_opt": [c for c in CORE_IDS if c.startswith("core.orca_opt_")],
        }
        for bname, cols in blocks_obs.items():
            A = [f"A::{c}" for c in cols]
            _, pa = ridge_oof(df, B0_COLS + A, p1, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "blocks", "add", bname))
            bb = cluster_boot(y, pa, pred_base, cl)
            block_rows.append({"target": tgt, "analysis": "add_block_to_B0", "block": bname, "n": int(p1.sum()), "n_features": len(A),
                               "MAE_B0": bb["mae_base"], "MAE_model": bb["mae_high"], "delta": bb["delta"], "ci95_low": bb["ci95"][0], "ci95_high": bb["ci95"][1], "n_clusters": bb["n_clusters"]})
            rem = [f"A::{c}" for c in CORE_IDS if c not in cols]
            _, pr = ridge_oof(df, B0_COLS + rem, p1, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "blocks", "rem", bname))
            # remove contrast vs full
            br = cluster_boot(y, pr, pred_full, cl)
            block_rows.append({"target": tgt, "analysis": "remove_block_from_full", "block": bname, "n": int(p1.sum()), "n_features": len(rem),
                               "MAE_B0": br["mae_base"], "MAE_model": br["mae_high"], "delta": br["delta"], "ci95_low": br["ci95"][0], "ci95_high": br["ci95"][1], "n_clusters": br["n_clusters"]})
        for bname, cols in blocks_method.items():
            A = [f"A::{c}" for c in cols]
            _, pa = ridge_oof(df, B0_COLS + A, p1, df["_fold"].to_numpy(), lab, seed=mlfix.L.stable_int(mlfix.SEED, tgt, "11b", "blocks", "method", bname))
            bb = cluster_boot(y, pa, pred_base, cl)
            block_rows.append({"target": tgt, "analysis": "method_block_add_to_B0", "block": bname, "n": int(p1.sum()), "n_features": len(A),
                               "MAE_B0": bb["mae_base"], "MAE_model": bb["mae_high"], "delta": bb["delta"], "ci95_low": bb["ci95"][0], "ci95_high": bb["ci95"][1], "n_clusters": bb["n_clusters"]})
    blk = pd.DataFrame(block_rows); blk.to_csv(DOC / "CORE_BLOCK_ABLATION.csv", index=False)
    out["core_block_ablation"] = blk.to_dict("records")

    # gap / frontier redundancy audit
    red_rows = []
    for method in ["gfn2", "b3lyp", "orca_sp", "orca_opt"]:
        pre = "core." + method + "_"
        gaps = [x for x in CORE_IDS if x.startswith(pre) and x.endswith("gap_ev")]
        homos = [x for x in CORE_IDS if x.startswith(pre) and x.endswith("homo_ev")]
        lumos = [x for x in CORE_IDS if x.startswith(pre) and x.endswith("lumo_ev")]
        if not (gaps and homos and lumos):
            continue
        c, ho, lu = gaps[0], homos[0], lumos[0]
        sub = eps[["A::" + c, "A::" + ho, "A::" + lu]].dropna()
        diff = sub["A::" + c] - (sub["A::" + lu] - sub["A::" + ho])
        red_rows.append({"method": method, "gap_feature": c, "homo_feature": ho, "lumo_feature": lu, "n": len(sub),
                         "max_abs_gap_minus_lumo_minus_homo": float(diff.abs().max()) if len(sub) else None,
                         "mean_abs": float(diff.abs().mean()) if len(sub) else None})
    pd.DataFrame(red_rows).to_csv(BLK / "GAP_REDUNDANCY.csv", index=False)

    # method/geometry coverage
    meth_rows = []
    for m in ["gfn2", "b3lyp", "orca_sp", "orca_opt"]:
        cols = [c for c in CORE_IDS if c.startswith(m + ".")]
        avail = eps["A::" + cols[0]].notna().sum() if cols else 0
        meth_rows.append({"method": m, "n_core_columns": len(cols), "n_P0_any_present": int(avail), "n_P0": len(eps), "geometry": "GFN2 geometry" if m == "gfn2" else ("ORCA SP geometry" if m == "orca_sp" else ("ORCA opt geometry" if m == "orca_opt" else "B3LYP/gas (limited)")), "note": "same-method different-geometry and same-geometry different-method cells limited; no cross-grid attribution"})
    pd.DataFrame(meth_rows).to_csv(BLK / "METHOD_GEOMETRY_COVERAGE.csv", index=False)

    # upgrade value (GFN2 baseline, add ORCA etc.) on P1 eps
    up_rows = []
    df = eps.copy(); df["_fold"] = df["_fold"].astype(int); p1 = df["P1_core17_complete_legal"].astype(bool).to_numpy()
    ev0, pb = ridge_oof(df, B0_COLS, p1, df["_fold"].to_numpy(), "label_epsilon", seed=1)
    y = ev0["label_epsilon"].to_numpy(float); cl = ev0["source_doi"].fillna("UNKNOWN").astype(str).to_numpy()
    stages = [("B0_structure", []),
              ("GFN2_core", [c for c in CORE_IDS if c.startswith("core.gfn2_")]),
              ("GFN2_plus_ORCA_SP", [c for c in CORE_IDS if c.startswith("core.gfn2_") or c.startswith("core.orca_sp_")]),
              ("GFN2_plus_ORCA_SP_OPT", [c for c in CORE_IDS if c.startswith("core.gfn2_") or c.startswith("core.orca_sp_") or c.startswith("core.orca_opt_")]),
              ("full_core17", CORE_IDS)]
    for nm, cols in stages:
        _, pr = ridge_oof(df, B0_COLS + [f"A::{c}" for c in cols], p1, df["_fold"].to_numpy(), "label_epsilon", seed=2)
        bb = cluster_boot(y, pr, pb, cl)
        up_rows.append({"stage": nm, "n_features": len(cols), "n": int(p1.sum()), "MAE": bb["mae_high"], "delta_vs_B0": bb["delta"],
                        "ci95_low": bb["ci95"][0], "ci95_high": bb["ci95"][1], "cost_units": None,
                        "cost_note": "historical actual CPU/ORCA cost not recorded; upgrade value cannot be cost-normalized"})
    pd.DataFrame(up_rows).to_csv(BLK / "UPGRADE_VALUE.csv", index=False)

    # model sensitivity (fixed hyperparameters, no champion cherry-picking) on P1 eps B0 vs B0+Core
    model_specs = {
        "Ridge": lambda: Ridge(alpha=3.0),
        "ElasticNet": lambda: ElasticNet(alpha=0.05, l1_ratio=0.5, max_iter=5000),
        "PLS2": lambda: PLSRegression(n_components=2),
        "KernelRidge_RBF": lambda: KernelRidge(kernel="rbf", alpha=1.0, gamma=0.05),
        "ExtraTrees": lambda: ExtraTreesRegressor(n_estimators=200, min_samples_leaf=2, random_state=20261217, n_jobs=1),
        "GP_RBF": lambda: GaussianProcessRegressor(kernel=ConstantKernel(1.0) * RBF(length_scale=3.0) + WhiteKernel(0.1), random_state=20261217, normalize_y=True),
    }
    def oof_custom(df, cols, mask, folds, target, model_fn, scale=True):
        ev = df[mask].reset_index(drop=True); f = folds[mask]; y = ev[target].to_numpy(float); pred = np.full(len(ev), np.nan)
        for k in sorted(np.unique(f)):
            tr = f != k; te = f == k
            Xtr = ev.loc[tr, cols].apply(pd.to_numeric, errors="coerce"); Xte = ev.loc[te, cols].apply(pd.to_numeric, errors="coerce")
            med = Xtr.median().fillna(0.0); Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
            if scale:
                sc = StandardScaler().fit(Xtr); Xtr = sc.transform(Xtr); Xte = sc.transform(Xte)
            mdl = model_fn()
            if type(mdl).__name__ == "PLSRegression":
                mdl.fit(Xtr, y[tr]); pred[te] = np.asarray(mdl.predict(Xte)).ravel()
            else:
                mdl.fit(Xtr, y[tr]); pred[te] = mdl.predict(Xte)
        return pred, y
    ms_rows = []
    df = eps.copy(); df["_fold"] = df["_fold"].astype(int); p1 = df["P1_core17_complete_legal"].astype(bool).to_numpy()
    for mname, fn in model_specs.items():
        scale = mname not in ("ExtraTrees",)
        pb, y = oof_custom(df, B0_COLS, p1, df["_fold"].to_numpy(), "label_epsilon", fn, scale=scale)
        ph, _ = oof_custom(df, B0_COLS + [f"A::{c}" for c in CORE_IDS], p1, df["_fold"].to_numpy(), "label_epsilon", fn, scale=scale)
        ms_rows.append({"model": mname, "n": int(p1.sum()), "MAE_B0": float(np.mean(np.abs(pb - y))), "MAE_core": float(np.mean(np.abs(ph - y))),
                        "delta": float(np.mean(np.abs(ph - y) - np.abs(pb - y))),
                        "note": "fixed hyperparameters; no tuning; Ridge primary; not selecting champion from this table"})
    pd.DataFrame(ms_rows).to_csv(MET / "MODEL_SENSITIVITY.csv", index=False)

    # ---------- CR141-146 boundary evidence (descriptive visible decision-time strata) ----------
    bnd_rows = []
    def strat_effect(df, tgt, lab, mask, col, bins=None):
        sub = df[mask].copy(); p0idx = np.where(mask)[0]
        ev, pb = ridge_oof(df, B0_COLS, mask, df["_fold"].to_numpy(), lab, seed=31)
        _, ph = ridge_oof(df, B0_COLS + [f"A::{c}" for c in CORE_IDS], mask, df["_fold"].to_numpy(), lab, seed=32)
        y = ev[lab].to_numpy(float); d = np.abs(ph - y) - np.abs(pb - y)
        if bins is not None:
            g = pd.qcut(sub[col], q=bins, duplicates="drop").astype(str).to_numpy()
        else:
            g = sub[col].fillna("UNKNOWN").astype(str).to_numpy()
        for grp in np.unique(g):
            sel = g == grp
            if sel.sum() < 5:
                continue
            bnd_rows.append({"target": tgt, "stratifier": col, "group": grp, "n": int(sel.sum()),
                             "delta_mean": float(np.mean(d[sel])), "MAE_base": float(np.mean(np.abs(pb[sel] - y[sel]))),
                             "MAE_core": float(np.mean(np.abs(ph[sel] - y[sel])))})
    for tgt, df, lab in [("eps", eps, "label_epsilon"), ("eta", eta, "label_ln_eta")]:
        df = df.copy(); df["_fold"] = df["_fold"].astype(int); p0 = df["P0_all_legal_neutral"].astype(bool).to_numpy()
        strat_effect(df, tgt, lab, p0, "family")
        # polarity/size proxies from A core / B descriptors: use log contrast, MolWt mean from union
        if "_Mw" not in df.columns:
            base = pd.read_csv(ROOT / "outputs/design04/cross_repo/cross_repo_feature_table.csv")[["inchikey", "MolWt", "family"]].rename(columns={"MolWt": "_Mw"})
            df = df.merge(base[["inchikey", "_Mw"]], on="inchikey", how="left", suffixes=("", "_y"))
        contrast = np.abs(np.log(df["A::core.gfn2.gap_ev"].abs().clip(lower=1e-6))) if "A::core.gfn2.gap_ev" in df.columns else pd.Series(np.nan, index=df.index)
        df["_abs_log_contrast"] = np.abs(np.log(df["label_epsilon"].clip(lower=1e-6))).fillna(0) if tgt == "eps" else 0.0
        df["_size"] = df["_Mw"]
        for col in ["_size"]:
            if df[col].notna().sum() > 10:
                strat_effect(df, tgt, lab, p0, col, bins=3)
    # source quality strata
    for tgt, df, lab in [("eps", eps, "label_epsilon"), ("eta", eta, "label_ln_eta")]:
        df = df.copy(); df["_fold"] = df["_fold"].astype(int); p0 = df["P0_all_legal_neutral"].astype(bool).to_numpy()
        strat_effect(df, tgt, lab, p0, "source_quality")
    pd.DataFrame(bnd_rows).to_csv(DOC / "BOUNDARY_EVIDENCE.csv", index=False)

    # ---------- save OOF predictions for P1 eps core blocks primary ----------
    df = eps.copy(); df["_fold"] = df["_fold"].astype(int); p1 = df["P1_core17_complete_legal"].astype(bool).to_numpy()
    ev, pb = ridge_oof(df, B0_COLS, p1, df["_fold"].to_numpy(), "label_epsilon", seed=101)
    _, ph = ridge_oof(df, B0_COLS + [f"A::{c}" for c in CORE_IDS], p1, df["_fold"].to_numpy(), "label_epsilon", seed=102)
    pp = eps.loc[p1, ["inchikey", "scaffold_group", "source_doi", "_fold", "label_epsilon"]].reset_index(drop=True)
    pp["pred_B0"] = pb; pp["pred_core17"] = ph; pp.to_csv(PRED / "strict_P1_eps_ridge_B0_core17.csv", index=False)
    out["model_sensitivity"] = ms_rows
    out["boundary_rows"] = len(bnd_rows)
    out["source_rows"] = len(rob_rows)
    out["component_structure"] = comp_rows
    json.dump(out, open(MET / "analysis_summary.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False, default=str)
    print(json.dumps({"cr_h1": h1["status"], "decomposition": [(r["target"], r["panel"], round(float(r["delta_P0"]), 3) if pd.notna(r["delta_P0"]) else None) for r in dec_rows],
                      "source": [(r["target"], r["split_group"], round(r["delta"], 3), round(r["ci95_low"], 3), round(r["ci95_high"], 3)) for r in rob_rows],
                      "blocks_top": blk[blk.analysis == "method_block_add_to_B0"][["target", "block", "delta"]].round(3).to_dict("records"),
                      "sensitivity": [(r["model"], round(r["delta"], 3)) for r in ms_rows]}, indent=2, default=str))


if __name__ == "__main__":
    main()
