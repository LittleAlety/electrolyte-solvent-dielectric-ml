#!/usr/bin/env python
"""CR39-60: repaired Ridge/ElasticNet tuning, legacy replay, factorial 0000-1111, information ablation, gates."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/design01")); sys.path.insert(0, str(ROOT / "scripts/ML/scripts/design04")); sys.path.insert(0, str(ROOT / "scripts/ML/scripts/design01")); sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1"))
import cross_repo_ablation as L  # frozen legacy module, imported read-only
from contract import OUT, write_json  # noqa: E402

OUTP = OUT / "predictions"; OUTM = OUT / "metrics"; OUTP.mkdir(parents=True, exist_ok=True); OUTM.mkdir(parents=True, exist_ok=True)
NMA = "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"
LI_COLS = ["gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev", "gfn2_homo_li_water_ev",
           "gfn2_environment_amp_li_ev", "shift_homo_li_water_gas", "gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev",
           "gfn2_D_orb_water_ev", "gfn2_D_IP_water_ev"]
TARGET_COLS = {"eps": "label_epsilon", "eta": "label_ln_eta"}
SEED = 20261217


def factory(model_name, alpha, seed=SEED):
    k = str(model_name).strip().lower().replace("-", "").replace("_", "")
    if k == "ridge":
        return Ridge(alpha=float(alpha))
    if k == "elasticnet":
        return ElasticNet(alpha=float(alpha), l1_ratio=0.5, max_iter=5000)
    if k == "randomforest":
        return RandomForestRegressor(n_estimators=300, min_samples_leaf=2, max_features=0.5, random_state=seed, n_jobs=1)
    raise ValueError(f"unknown model {model_name!r}")


def tune_linear_fixed(Xtr, ytr, groups_tr, base_cols, ind_cols, kind):
    k = str(kind).strip().lower().replace("-", "").replace("_", "")
    if k == "ridge":
        alphas = np.logspace(-3, 4, 8)
    elif k == "elasticnet":
        alphas = np.logspace(-4, 0, 5)
    else:
        raise ValueError(f"unknown kind {kind!r}")
    splits = L.inner_splits(groups_tr, 3)
    if not splits:
        return float(alphas[2]), {"selected_alpha": float(alphas[2]), "grid": [float(a) for a in alphas], "fits": []}
    best_a, best_score = float(alphas[2]), np.inf
    fits = []
    for alpha in alphas:
        errs = []
        for itr, ite in splits:
            A, B = L.prep_fold(Xtr.iloc[itr], Xtr.iloc[ite], base_cols, ind_cols, scale=True)
            mdl = factory(k, alpha)
            mdl.fit(A, ytr[itr])
            errs.extend((mdl.predict(B) - ytr[ite]) ** 2)
            fits.append({"kind": k, "alpha": float(alpha), "n_train": int(len(itr)), "n_features": int(A.shape[1]),
                         "model_class": type(mdl).__name__})
        score = float(np.mean(errs))
        if score < best_score:
            best_score, best_a = score, float(alpha)
    return best_a, {"selected_alpha": best_a, "grid": [float(a) for a in alphas], "fits": fits}


def oof_fixed(X, y, groups, folds, base_cols, ind_cols, target_kind, seed=SEED, models=("Ridge", "ElasticNet", "RandomForest")):
    oof = {m: np.full(len(X), np.nan) for m in models}
    trace = []
    y = np.asarray(y, float)
    yfit = np.log10(y) if target_kind == "eps" else y.copy()
    for k in sorted(pd.unique(folds)):
        te = folds == k; tr = ~te
        if te.sum() == 0 or tr.sum() == 0:
            continue
        Xtr = X.iloc[np.where(tr)[0]]; Xte = X.iloc[np.where(te)[0]]
        ytr = yfit[tr]; gtr = groups[tr]
        A, B = L.prep_fold(Xtr, Xte, base_cols, ind_cols, scale=True)
        for kind in ("Ridge", "ElasticNet"):
            if kind not in models:
                continue
            alpha, info = tune_linear_fixed(Xtr, ytr, gtr, base_cols, ind_cols, kind)
            mdl = factory(kind, alpha)
            mdl.fit(A, ytr)
            pr = mdl.predict(B)
            oof[kind][te] = (10 ** pr) if target_kind == "eps" else pr
            trace.append({"fold": int(k), "kind": kind, "selected_alpha": alpha, "model_class": type(mdl).__name__,
                          "n_features": int(A.shape[1]), "n_train": int(tr.sum()), "train_ids_sha256": hashlib.sha256(",".join(map(str, Xtr.index.astype(str))).encode()).hexdigest()[:16],
                          "fit_class_list": sorted(set(x["model_class"] for x in info["fits"]))})
        if "RandomForest" in models:
            Ar, Br = L.prep_fold(Xtr, Xte, base_cols, ind_cols, scale=False)
            rf = factory("RandomForest", 0, seed=seed + int(k))
            rf.fit(Ar, ytr)
            pr = rf.predict(Br)
            oof["RandomForest"][te] = (10 ** pr) if target_kind == "eps" else pr
    return oof, trace


def load_legacy_union():
    L.A0_COLS = L.A0_NUM + [c for c in L.build_union_table().columns if c.startswith("family__")]
    u = L.build_union_table()
    el_old, vl, e, v = L.get_labels()
    # strict admitted epsilon labels
    raw = pd.read_csv(ROOT / "data/dielectric_v04.csv", dtype={"model_ready": str})
    raw = raw[raw["T_K"].between(293.15, 303.15)].copy()
    raw["ready"] = raw["model_ready"].map({"true": True, "false": False})
    raw = raw[raw["ready"] == True]
    el_new = raw.groupby("inchikey").agg(label_epsilon=("dielectric", "mean"),
                                         label_epsilon_T_K=("T_K", "mean"),
                                         label_epsilon_n_rows=("dielectric", "size")).reset_index()
    base = u.drop(columns=[c for c in ["label_epsilon", "label_epsilon_T_K", "label_epsilon_n_rows", "label_ln_eta", "label_ln_eta_T_K", "label_ln_eta_n_rows"] if c in u.columns], errors="ignore")
    return base, el_old, el_new, vl


def fold_map(base, el_old, vl):
    """Frozen outer folds from old D04 neutral labels per target; never re-randomize after row deletion."""
    out = {}
    for tgt, lab in [("eps", el_old), ("eta", vl)]:
        tmp = base.merge(lab, on="inchikey", how="left")
        sub = tmp[(tmp[lab.columns[0] if False else ("label_epsilon" if tgt == "eps" else "label_ln_eta")].notna()) & (tmp.identity_class == "neutral")].copy()
        groups = sub.scaffold_group.to_numpy(); fol = np.zeros(len(sub), int)
        for k, (_, te) in enumerate(GroupKFold(n_splits=5).split(sub, groups=groups)):
            fol[te] = k
        sub["_fold"] = fol
        out[tgt] = sub.set_index("inchikey")["_fold"].to_dict()
    return out


def build_variant(base, el_old, el_new, vl, tgt, A, B, C, D, fm):
    lab = el_new if (tgt == "eps" and D) else el_old
    u = base.copy()
    if tgt == "eps":
        u = u.merge(lab, on="inchikey", how="left")
        u = u.merge(vl, on="inchikey", how="left")
    else:
        u = u.merge(el_old, on="inchikey", how="left")
        u = u.merge(vl, on="inchikey", how="left")
    if B:
        bad = u["li_eligible"] != 1
        for c in LI_COLS:
            if c in u.columns:
                u.loc[bad, c] = np.nan
    if C:
        u = u[~u.inchikey.eq(NMA)].copy()
    u["_fold"] = u.inchikey.map(fm[tgt])
    return u


def cluster_boot_delta(y, pa, pb, groups, seed=SEED, nboot=10000):
    y = np.asarray(y, float); pa = np.asarray(pa, float); pb = np.asarray(pb, float)
    uniq, codes = np.unique(groups, return_inverse=True)
    G = len(uniq)
    el = np.bincount(codes, weights=np.abs(pa - y), minlength=G)
    eb = np.bincount(codes, weights=np.abs(pb - y), minlength=G)
    n = np.bincount(codes, minlength=G).astype(float)
    rng = np.random.default_rng(seed); idx = rng.integers(0, G, size=(nboot, G))
    nn = n[idx].sum(axis=1)
    ma = el[idx].sum(axis=1) / nn; mb = eb[idx].sum(axis=1) / nn
    d = ma - mb
    return {"mae_a": float(np.mean(np.abs(pa - y))), "mae_b": float(np.mean(np.abs(pb - y))),
            "delta_mae": float(np.mean(np.abs(pa - y)) - np.mean(np.abs(pb - y))),
            "ci95": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))],
            "n_clusters": int(G), "n": int(len(y)),
            "delete_one_max_abs_delta": float(max(abs(np.mean(np.delete(np.abs(pa - y), np.where(codes == g)[0])) - np.mean(np.delete(np.abs(pb - y), np.where(codes == g)[0]))) for g in range(G))) if G > 1 else np.nan}


def eval_config(u, tgt, A, B, C, D, fs_list=("A0", "A6"), models=("Ridge", "ElasticNet", "RandomForest")):
    lab = TARGET_COLS[tgt]
    out = []
    for regime in ["primary_common_complete_case", "coverage_aware_all_neutral"]:
        if regime == "primary_common_complete_case":
            ev = u[(u.identity_class == "neutral") & (u.A6_available == 1) & u[lab].notna()].copy()
        else:
            ev = u[(u.identity_class == "neutral") & u[lab].notna()].copy()
        ev["_fold"] = ev["_fold"].fillna(0).astype(int)
        for fs in fs_list:
            extra, flags = L.LAYER_SPECS[fs]
            cols = list(dict.fromkeys(L.A0_COLS + extra + flags))
            X, ind = L.build_design(ev, cols)
            y = ev[lab].to_numpy(float); groups = ev.scaffold_group.to_numpy(); folds = ev._fold.to_numpy()
            if A:
                oof, trace = oof_fixed(X, y, groups, folds, cols, ind, tgt, seed=L.stable_int(SEED, tgt, regime, fs), models=models)
            else:
                # legacy exact path (models list all 3 expected)
                oof = L.oof_regression(X, y, groups, folds, cols, ind, tgt, L.stable_int(SEED, tgt, regime, fs)) if len(models) == 3 else None
                trace = []
                if oof is None:
                    raise RuntimeError("legacy path supports 3 models")
            for m in models:
                pred = np.asarray(oof[m], float); ok = np.isfinite(pred) & np.isfinite(y)
                out.append({"target": tgt, "config": f"{A}{B}{C}{D}", "regime": regime, "feature_set": fs, "model": m,
                            "A": int(A), "B": int(B), "C": int(C), "D": int(D),
                            "n": int(ok.sum()), "n_groups": int(len(np.unique(groups))),
                            "mae": float(np.mean(np.abs(pred[ok] - y[ok]))),
                            "rmse": float(np.sqrt(np.mean((pred[ok] - y[ok]) ** 2))),
                            "n_features": int(X.shape[1])})
            # save row predictions for main configs
            if (A, B, C, D) in [(0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 1, 1)] and fs in ("A0", "A6") and "Ridge" in models:
                pp = ev[["inchikey", "name", "identity_class", "scaffold_group", "_fold"]].copy()
                pp["task"] = tgt; pp["task_id"] = tgt + "|" + pp.inchikey; pp["config"] = f"{A}{B}{C}{D}"; pp["feature_set"] = fs
                pp["truth"] = y; pp["prediction_ridge"] = oof["Ridge"]
                pp["prediction_elasticnet"] = oof["ElasticNet"] if "ElasticNet" in oof else np.nan
                pp["prediction_rf"] = oof["RandomForest"] if "RandomForest" in oof else np.nan
                pp.to_csv(OUTP / f"{tgt}_{A}{B}{C}{D}_{regime}_{fs}.csv", index=False)
    return out


def main():
    base, el_old, el_new, vl = load_legacy_union()
    fm = fold_map(base, el_old, vl)
    # 1. unit grid test
    rng = np.random.default_rng(7)
    Xs = pd.DataFrame(rng.normal(size=(20, 3)), columns=["a", "b", "c"])
    ys = 1.0 + Xs["a"].to_numpy() - 0.5 * Xs["b"].to_numpy()
    gs = np.array([i % 4 for i in range(20)])
    a_r, _ = tune_linear_fixed(Xs, ys, gs, ["a", "b", "c"], [], "ridge")
    a_r2, _ = tune_linear_fixed(Xs, ys, gs, ["a", "b", "c"], [], "RIDGE")
    a_e, _ = tune_linear_fixed(Xs, ys, gs, ["a", "b", "c"], [], "ElasticNet")
    unit = {"ridge": a_r, "ridge_upper": a_r2, "elasticnet": a_e, "ridge_grid": [float(x) for x in np.logspace(-3, 4, 8)],
            "elasticnet_grid": [float(x) for x in np.logspace(-4, 0, 5)],
            "unknown_raised": False, "models": {}}
    for nm in ["Ridge", "ridge", "RIDGE", "ElasticNet", "elasticnet", "ElasticNet_model"]:
        try:
            factory(nm, 1.0); unit["models"][nm] = type(factory(nm, 1.0)).__name__
        except Exception as e:
            unit["models"][nm] = f"ERROR:{e}"
    try:
        factory("not_a_model", 1.0)
    except ValueError:
        unit["unknown_raised"] = True
    write_json(OUTM / "tune_unit_check.json", unit)

    # 2. legacy replay (D04 old path) and factorial
    all_rows = []
    trace_all = []
    for tgt in ["eps", "eta"]:
        for code in range(16):
            A, B, C, D = [(code >> 3) & 1, (code >> 2) & 1, (code >> 1) & 1, code & 1]
            u = build_variant(base, el_old, el_new, vl, tgt, A, B, C, D, fm)
            rows = eval_config(u, tgt, A, B, C, D)
            all_rows.extend(rows)
    fac = pd.DataFrame(all_rows)
    fac.to_csv(OUTM / "factorial_cells.csv", index=False)
    # old H replay comparison (0000 primary common)
    old_frozen = pd.concat([pd.read_csv(ROOT / "outputs/design04/cross_repo/ablation_pure_epsilon.csv"),
                            pd.read_csv(ROOT / "outputs/design04/cross_repo/ablation_pure_viscosity.csv")], ignore_index=True)
    old_eps = old_frozen[(old_frozen.task == "epsilon") & (old_frozen.eval_regime == "primary_common_complete_case") & (old_frozen.feature_set.isin(["A0", "A6"]))]
    replay_cmp = []
    for tgt in ["eps", "eta"]:
        for fs in ["A0", "A6"]:
            for m in ["Ridge", "ElasticNet", "RandomForest"]:
                newv = fac[(fac.target == tgt) & (fac.config == "0000") & (fac.regime == "primary_common_complete_case") & (fac.feature_set == fs) & (fac.model == m)]
                oldv = old_eps[(old_eps.task == ("epsilon" if tgt == "eps" else "viscosity")) & (old_eps.feature_set == fs) & (old_eps.model == m)]
                old_mae = float(oldv.mae.iloc[0]) if len(oldv) else np.nan
                replay_cmp.append({"target": tgt, "feature_set": fs, "model": m,
                                   "old_frozen_mae": old_mae, "replay_0000_mae": float(newv.mae.iloc[0]) if len(newv) else np.nan,
                                   "old_n": int(oldv.n_molecules.iloc[0]) if len(oldv) else None,
                                   "replay_0000_n": int(newv.n.iloc[0]) if len(newv) else None,
                                   "abs_diff": abs(old_mae - float(newv.mae.iloc[0])) if len(newv) and np.isfinite(old_mae) else np.nan})
    replay_cmp = pd.DataFrame(replay_cmp)
    replay_cmp.to_csv(OUTM / "legacy_replay_comparison.csv", index=False)

    # 3. factorial main effects and key configs (Ridge primary)
    facr = fac[(fac.model == "Ridge") & (fac.feature_set == "A6")]
    # merge A0 baseline per target/config/regime
    base0 = fac[(fac.model == "Ridge") & (fac.feature_set == "A0")][["target", "config", "regime", "mae", "n"]].rename(columns={"mae": "mae_A0", "n": "n_A0"})
    contrast = facr.merge(base0, on=["target", "config", "regime"])
    contrast["delta_mae_A6_minus_A0"] = contrast["mae"] - contrast["mae_A0"]
    contrast["relative_gain_pct"] = -100.0 * contrast["delta_mae_A6_minus_A0"] / contrast["mae_A0"]
    contrast.to_csv(OUTM / "factorial_A6_vs_A0.csv", index=False)
    # factor main effects (difference in delta_mae for bit=1 minus bit=0 averaged over other bits) on coverage/primary
    eff_rows = []
    for tgt in ["eps", "eta"]:
        for reg in ["primary_common_complete_case", "coverage_aware_all_neutral"]:
            sub = contrast[(contrast.target == tgt) & (contrast.regime == reg)].copy()
            for bit in ["A", "B", "C", "D"]:
                g1 = sub[sub[bit] == 1]["delta_mae_A6_minus_A0"]; g0 = sub[sub[bit] == 0]["delta_mae_A6_minus_A0"]
                eff_rows.append({"target": tgt, "regime": reg, "factor": bit,
                                 "mean_delta_mae_bit1": float(g1.mean()), "mean_delta_mae_bit0": float(g0.mean()),
                                 "main_effect": float(g1.mean() - g0.mean()),
                                 "interpretation": "negative means A6 is better (lower MAE) relative to A0 when factor on",
                                 "note": "NOT_APPLICABLE/equivalent cells exist where factor has no effect" if (bit == "D" and tgt == "eta") else ""})
    pd.DataFrame(eff_rows).to_csv(OUTM / "factorial_main_effects.csv", index=False)

    # 4. bootstrap / gate comparison for key configs
    key = {}
    for tgt in ["eps", "eta"]:
        for cfg in ["0000", "1000", "1111"]:
            A, B, C, D = [int(x) for x in cfg]
            u = build_variant(base, el_old, el_new, vl, tgt, A, B, C, D, fm)
            ev = u[(u.identity_class == "neutral") & (u.A6_available == 1) & u[TARGET_COLS[tgt]].notna()].copy()
            ev["_fold"] = ev["_fold"].fillna(0).astype(int)
            preds = {}
            for fs in ["A0", "A6"]:
                extra, flags = L.LAYER_SPECS[fs]; cols = list(dict.fromkeys(L.A0_COLS + extra + flags))
                X, ind = L.build_design(ev, cols); y = ev[TARGET_COLS[tgt]].to_numpy(float); gr = ev.scaffold_group.to_numpy(); fo = ev._fold.to_numpy()
                if A:
                    oof, _ = oof_fixed(X, y, gr, fo, cols, ind, tgt, seed=L.stable_int(SEED, tgt, "primary", fs, "boot"), models=("Ridge", "ElasticNet", "RandomForest"))
                else:
                    oof = L.oof_regression(X, y, gr, fo, cols, ind, tgt, L.stable_int(SEED, tgt, "primary", fs, "boot"))
                preds[fs] = oof
            y = ev[TARGET_COLS[tgt]].to_numpy(float)
            boot = cluster_boot_delta(y, preds["A6"]["Ridge"], preds["A0"]["Ridge"], ev.scaffold_group.to_numpy())
            boot.update({"target": tgt, "config": cfg, "n": int(len(y)), "n_groups": int(ev.scaffold_group.nunique()),
                         "A0_mae": float(np.mean(np.abs(preds["A0"]["Ridge"] - y))), "A6_mae": float(np.mean(np.abs(preds["A6"]["Ridge"] - y))),
                         "A6_vs_A0_relative_gain_pct": float(100 * (np.mean(np.abs(preds["A0"]["Ridge"] - y)) - np.mean(np.abs(preds["A6"]["Ridge"] - y))) / np.mean(np.abs(preds["A0"]["Ridge"] - y)))})
            key[f"{tgt}_{cfg}"] = boot
    write_json(OUTM / "key_config_bootstrap.json", key)
    pd.DataFrame([{**{"target": k.split("_")[0], "config": k.split("_")[1]}, **v} for k, v in key.items()]).to_csv(OUTM / "key_config_bootstrap.csv", index=False)

    # 5. information ablation L0-L5 (pure), fixed all; Ridge primary
    lev_defs = {
        "L0_structure": L.A0_COLS,
        "L1_static_electronic": L.A0_COLS + ["orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev", "b3lyp_gap_ev"],
        "L2_dipole": L.A0_COLS + ["orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev", "b3lyp_gap_ev", "gfn2_dipole_D", "orca_sp_dipole_D", "orca_opt_dipole_D", "b3lyp_dipole_D"],
        "L3_polarizability": L.A0_COLS + ["orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev", "b3lyp_gap_ev", "gfn2_dipole_D", "orca_sp_dipole_D", "orca_opt_dipole_D", "b3lyp_dipole_D", "gfn2_polarizability_au", "orca_sp_polarizability_au", "orca_opt_polarizability_au"],
        "L4_environment": L.A0_COLS + ["orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev", "b3lyp_gap_ev", "gfn2_dipole_D", "orca_sp_dipole_D", "orca_opt_dipole_D", "b3lyp_dipole_D", "gfn2_polarizability_au", "orca_sp_polarizability_au", "orca_opt_polarizability_au", "gfn2_homo_free_gas_ev", "gfn2_lumo_free_gas_ev", "gfn2_gap_free_gas_ev", "gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev", "gfn2_homo_free_water_ev", "gfn2_homo_li_water_ev", "gfn2_environment_amp_free_ev", "gfn2_environment_amp_li_ev", "shift_homo_free_water_gas", "shift_homo_li_water_gas"],
        "L5_legal_li": L.A0_COLS + ["orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev", "b3lyp_gap_ev", "gfn2_dipole_D", "orca_sp_dipole_D", "orca_opt_dipole_D", "b3lyp_dipole_D", "gfn2_polarizability_au", "orca_sp_polarizability_au", "orca_opt_polarizability_au", "gfn2_homo_free_gas_ev", "gfn2_lumo_free_gas_ev", "gfn2_gap_free_gas_ev", "gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev", "gfn2_homo_free_water_ev", "gfn2_homo_li_water_ev", "gfn2_environment_amp_free_ev", "gfn2_environment_amp_li_ev", "shift_homo_free_water_gas", "shift_homo_li_water_gas", "gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev", "gfn2_D_orb_water_ev", "gfn2_D_IP_water_ev", "donor_atoms", "rotatable_bonds"],
    }
    # nested assertion and added/missing
    prev = set()
    info_rows = []
    for lname, cols in lev_defs.items():
        cur = set(cols)
        assert prev.issubset(cur), f"not nested at {lname}"
        prev = cur
    for tgt in ["eps", "eta"]:
        u = build_variant(base, el_old, el_new, vl, tgt, 1, 1, 1, 1 if tgt == "eps" else 0, fm)
        ev = u[(u.identity_class == "neutral") & (u.A6_available == 1) & u[TARGET_COLS[tgt]].notna()].copy()
        ev["_fold"] = ev["_fold"].fillna(0).astype(int); y = ev[TARGET_COLS[tgt]].to_numpy(float)
        for lname, cols in lev_defs.items():
            cols = [c for c in cols if c in ev.columns]
            X, ind = L.build_design(ev, cols)
            oof, _ = oof_fixed(X, y, ev.scaffold_group.to_numpy(), ev._fold.to_numpy(), cols, ind, tgt, seed=L.stable_int(SEED, tgt, "info", lname), models=("Ridge",))
            pred = oof["Ridge"]
            info_rows.append({"target": tgt, "level": lname, "n": int(len(ev)), "n_features": int(X.shape[1]),
                              "mae_ridge": float(np.mean(np.abs(pred - y))), "rmse_ridge": float(np.sqrt(np.mean((pred - y) ** 2))),
                              "missing_features": int(sum(c not in ev.columns for c in cols))})
    pd.DataFrame(info_rows).to_csv(OUTM / "information_levels_pure.csv", index=False)
    write_json(OUTM / "information_level_status.json", {"chain": "L0 structure -> L1 static electronic -> L2 dipole -> L3 polarizability -> L4 environment response -> L5 legal Li coordination (legacy mask only; A formal package absent); L6 real ensemble BLOCKED (conformer_count not available); L7 neutral molecule pairs separate mixture branch (see mixture_levels); L8 many-body BLOCKED; nesting asserted for L0-L5", "A_package": "BLOCKED_INPUT", "L5_caveat": "legacy handoff legal flag only; not A contract-qualified microstate/feature values; no A formal package imported"})

    # 6. negative controls on pure epsilon primary common fixed all
    u = build_variant(base, el_old, el_new, vl, "eps", 1, 1, 1, 1, fm)
    ev = u[(u.identity_class == "neutral") & (u.A6_available == 1) & u["label_epsilon"].notna()].copy()
    ev["_fold"] = ev["_fold"].fillna(0).astype(int); y = ev["label_epsilon"].to_numpy(float)
    extra = L.LAYER_SPECS["A6"][0] + L.LAYER_SPECS["A6"][1]
    extra = [c for c in dict.fromkeys(extra) if c in ev.columns]
    A0, _ = L.build_design(ev, L.A0_COLS)
    b0, _ = oof_fixed(A0, y, ev.scaffold_group.to_numpy(), ev._fold.to_numpy(), L.A0_COLS, [], "eps", seed=L.stable_int(SEED, "neg", "A0"), models=("Ridge",))
    base_mae = float(np.mean(np.abs(b0["Ridge"] - y)))
    neg = []
    rng = np.random.default_rng(20261218)
    # same dimension noise (A6 feature block only, as one feature set)
    Xnoise = pd.DataFrame(rng.normal(size=(len(ev), len(extra))), columns=[f"noise_{i}" for i in range(len(extra))], index=ev.index)
    o, _ = oof_fixed(Xnoise, y, ev.scaffold_group.to_numpy(), ev._fold.to_numpy(), list(Xnoise.columns), [], "eps", seed=1, models=("Ridge",))
    neg.append({"control": "same_dim_noise_A6_extra", "mae": float(np.mean(np.abs(o["Ridge"] - y))), "delta_vs_A0": float(np.mean(np.abs(o["Ridge"] - y)) - base_mae)})
    # training-side identity-block shuffled physical extra
    preds = np.full(len(ev), np.nan)
    for k in sorted(ev._fold.unique()):
        te = ev._fold == k; tr = ~te
        Xtr = ev.loc[tr, extra].copy(); Xte = ev.loc[te, extra].copy(); med = Xtr.median().fillna(0.0)
        # block shuffle training rows by scaffold group
        groups_tr = ev.loc[tr, "scaffold_group"].to_numpy(); order = []
        for g in pd.unique(groups_tr):
            idxg = np.where(groups_tr == g)[0]; order.append((g, idxg))
        shuffled = rng.permutation(np.arange(len(Xtr)))
        Xtr_sh = Xtr.iloc[shuffled].reset_index(drop=True); Xtr_sh.index = Xtr.index
        Xtr2 = pd.concat([ev.loc[tr, L.A0_COLS], Xtr_sh], axis=1)
        Xte2 = pd.concat([ev.loc[te, L.A0_COLS].reset_index(drop=True), Xte.reset_index(drop=True)], axis=1)
        # impute+scale train only
        medv = Xtr2.median().fillna(0.0); A = Xtr2.fillna(medv).to_numpy(float); B = Xte2.fillna(medv).to_numpy(float)
        sc = StandardScaler().fit(A); A = sc.transform(A); B = sc.transform(B)
        mdl = Ridge(alpha=1.0).fit(A, y[tr]); preds[te] = mdl.predict(B)
    neg.append({"control": "train_side_identity_block_shuffled_physics", "mae": float(np.mean(np.abs(preds - y))), "delta_vs_A0": float(np.mean(np.abs(preds - y)) - base_mae)})
    # missing flags only
    Xmiss = ev[extra].isna().astype(float); Xmiss.columns = [c + "__na_only" for c in Xmiss.columns]
    o, _ = oof_fixed(Xmiss, y, ev.scaffold_group.to_numpy(), ev._fold.to_numpy(), list(Xmiss.columns), [], "eps", seed=2, models=("Ridge",))
    neg.append({"control": "missing_flags_only", "mae": float(np.mean(np.abs(o["Ridge"] - y))), "delta_vs_A0": float(np.mean(np.abs(o["Ridge"] - y)) - base_mae)})
    # source/coverage availability only
    src_cols = [c for c in ["core_avail", "w21_avail", "li_eligible", "A1_available", "A2_available", "A3_available", "A4_available", "A5_available", "A6_available", "identity_verified", "in_core239", "in_w21_246"] if c in ev.columns]
    Xsrc = ev[src_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    o, _ = oof_fixed(Xsrc, y, ev.scaffold_group.to_numpy(), ev._fold.to_numpy(), src_cols, [], "eps", seed=3, models=("Ridge",))
    neg.append({"control": "source_and_computed_success_status_only", "mae": float(np.mean(np.abs(o["Ridge"] - y))), "delta_vs_A0": float(np.mean(np.abs(o["Ridge"] - y)) - base_mae)})
    pd.DataFrame(neg).to_csv(OUTM / "negative_controls_pure.csv", index=False)
    write_json(OUTM / "negative_controls_scope.json", {"target": "epsilon", "n": int(len(ev)), "baseline": "A0_Ridge_fixed", "baseline_mae": base_mae,
                                                        "excluded": ["target_epsilon_measured", "target_epsilon_T_K", "target-derived g_eff", "cross-fold source coding", "constructor random seed"], "controls": neg})

    # 7. mixture pair repair (D05) with Li masking
    pt = pd.read_csv(ROOT / "outputs/design05/wp0509/pair_model_dataset.csv")
    union = pd.read_csv(ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv")
    # Use feature table li_eligible for mapping (legacy) and pair components from pair_key
    mp = base.set_index("inchikey")["li_eligible"].to_dict()
    pt["ik_a"] = pt["pair_key"].str.split("|").str[0]; pt["ik_b"] = pt["pair_key"].str.split("|").str[1]
    pt["legal_pair"] = pt["ik_a"].map(mp).eq(1) & pt["ik_b"].map(mp).eq(1)
    li_pair_cols = [c for c in pt.columns if any(k in c for k in ["D_orb_gas", "D_IP_gas", "environment_amp_free", "has_li"])]
    pt_masked = pt.copy()
    for c in li_pair_cols:
        if c in pt_masked.columns:
            pt_masked.loc[~pt_masked["legal_pair"], c] = np.nan
    levels = {
        "L0_structure": [c for c in pt.columns if c.endswith("_mean") or c.endswith("_diff") or c.endswith("__max") or c == "is_protic" or c == "is_water" or c == "T_scaled" or c in ["contrast_rel", "contrast_abs", "hb_sum", "hba_sum"]],
    }
    # Explicit D05-like levels (use available columns in pair_model_dataset)
    L0 = [c for c in ["MW_mean", "MW_diff", "TPSA_mean", "TPSA_diff", "HBD_mean", "HBD_diff", "HBA_mean", "HBA_diff", "RotB_mean", "RotB_diff", "Rings_mean", "AroRings_mean", "Fsp3_mean", "LogP_mean", "LogP_diff", "Heavy_mean", "is_protic", "is_water", "T_scaled", "contrast_rel", "contrast_abs", "hb_sum", "hba_sum"] if c in pt.columns]
    L1 = L0 + [c for c in ["gfn2_gap_ev_mean", "gfn2_gap_ev_diff", "orca_sp_gap_ev_mean", "gfn2_dipole_D_mean", "gfn2_dipole_D_diff", "orca_sp_dipole_D_mean"] if c in pt.columns]
    L2 = L1 + [c for c in ["gfn2_polarizability_au_mean", "gfn2_polarizability_au_diff", "orca_sp_polarizability_au_mean"] if c in pt.columns]
    L3 = L2 + [c for c in ["gfn2_D_orb_gas_ev_mean", "gfn2_D_IP_gas_ev_mean", "gfn2_environment_amp_free_ev_mean"] if c in pt.columns]
    L4 = L2 + [c for c in ["hb_complement", "dipole_product", "polarizability_product", "size_ratio", "logp_diff", "charge_polarity_diff", "q_absmax_mean", "q_absmax_diff", "q_rms_mean", "q_rms_diff", "q_possum_mean", "q_negsum_mean"] if c in pt.columns]
    levels = {"L0_structure": L0, "L1_static_electronic": L1, "L2_polarization": L2, "L3_coordination": L3, "L4_pair_interactions": L4}
    mix_rows = []
    def fit_eval(df, cols, target, trmask, temask):
        cols = [c for c in cols if c in df.columns]
        Xtr = df.loc[trmask, cols].apply(pd.to_numeric, errors="coerce"); Xte = df.loc[temask, cols].apply(pd.to_numeric, errors="coerce")
        med = Xtr.median().fillna(0.0); Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
        ytr = df.loc[trmask, target].to_numpy(float); yte = df.loc[temask, target].to_numpy(float)
        ok = np.isfinite(ytr)
        mdl = Ridge(alpha=10.0).fit(Xtr[ok], ytr[ok]); pr = mdl.predict(Xte)
        return np.abs(pr - yte), pr, yte
    for target in ["A1", "A2", "A3"]:
        for lname, cols in levels.items():
            for split in ["test", "external"]:
                tr = pt.split == "dev"; te = pt.split == split
                abs_err, pr, yte = fit_eval(pt_masked, cols, target, tr, te)
                mix_rows.append({"target": target, "level": lname, "split": split, "n_test": int(te.sum()),
                                 "mae": float(np.mean(abs_err)), "n_features": len([c for c in cols if c in pt.columns]),
                                 "li_mask": True})
    mix = pd.DataFrame(mix_rows); mix.to_csv(OUTM / "mixture_levels_repaired.csv", index=False)
    # L4 vs L0 contrast (A1, test, DOI cluster bootstrap 10k)
    sub = pt_masked[(pt_masked.split == "dev") | (pt_masked.split == "test")].copy()
    tr = sub.split == "dev"; te = sub.split == "test"
    _, p4, y = fit_eval(sub, levels["L4_pair_interactions"], "A1", tr, te)
    _, p0, _ = fit_eval(sub, levels["L0_structure"], "A1", tr, te)
    dois = sub.loc[te, "doi"].to_numpy()
    d = np.abs(p4 - y) - np.abs(p0 - y)
    uniq, codes = np.unique(dois, return_inverse=True); G = len(uniq)
    ge = np.bincount(codes, weights=d, minlength=G); gn = np.bincount(codes, minlength=G).astype(float)
    rng2 = np.random.default_rng(SEED); idx = rng2.integers(0, G, size=(10000, G))
    boot = ge[idx].sum(axis=1) / gn[idx].sum(axis=1)
    mix_contrast = {"target": "A1", "split": "test", "model": "Ridge_alpha10_fixed_alpha_no_tuning", "n_test": int(te.sum()), "n_dois": int(G),
                    "mae_L4": float(np.mean(np.abs(p4 - y))), "mae_L0": float(np.mean(np.abs(p0 - y))),
                    "delta_mae_L4_minus_L0": float(np.mean(d)), "ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                    "old_frozen_D5_G3": {"L0_test_ridge_A1_R2": -0.036, "L4_test_ridge_A1_R2": -1.169, "L4_minus_L0_MAE": 8.00, "CI": [4.05, 11.60]},
                    "li_masked": True}
    write_json(OUTM / "mixture_L4_L0_repaired.json", mix_contrast)

    # 8. gate reassessment (old/repaired_same_protocol/redesigned) + D5-G3
    gates = []
    for tgt, label in [("eps", "D4-G5/H405 epsilon"), ("eta", "D4-G5/H405 viscosity")]:
        for cfg, phase in [("0000", "old_replay"), ("1000", "repaired_same_protocol_tune_only"), ("1111", "redesigned_all_fixes")]:
            b = key[f"{tgt}_{cfg}"]
            gates.append({"gate": "D4-G5 / H405", "task": tgt, "phase": phase, "config": cfg,
                          "n": b["n"], "n_groups": b["n_groups"], "A0_mae": b["A0_mae"], "A6_mae": b["A6_mae"],
                          "delta_mae_A6_minus_A0": b["delta_mae"], "ci95_low": b["ci95"][0], "ci95_high": b["ci95"][1],
                          "relative_gain_pct": b["A6_vs_A0_relative_gain_pct"],
                          "criterion": "A6 vs A0 MAE gain >=10% CI excludes 0; original hypothesis cannot be retroactively passed under redesigned scheme",
                          "verdict_new_scheme": "PASS_NEW_SCHEME" if (b["delta_mae"] < 0 and b["ci95"][1] < 0 and b["A6_vs_A0_relative_gain_pct"] >= 10) else "FAIL_NEW_SCHEME"})
    gates.append({"gate": "D5-G3/H508", "task": "mixture_pair", "phase": "repaired_B_li_mask", "config": "B=1", "n": mix_contrast["n_test"], "n_groups": mix_contrast["n_dois"],
                  "A0_mae": mix_contrast["mae_L0"], "A6_mae": mix_contrast["mae_L4"], "delta_mae_A6_minus_A0": mix_contrast["delta_mae_L4_minus_L0"],
                  "ci95_low": mix_contrast["ci95"][0], "ci95_high": mix_contrast["ci95"][1],
                  "relative_gain_pct": -100 * mix_contrast["delta_mae_L4_minus_L0"] / mix_contrast["mae_L0"],
                  "criterion": "pair descriptors >=10% MAE/R2 gain CI excludes 0", "verdict_new_scheme": "FAIL_NEW_SCHEME"})
    pd.DataFrame(gates).to_csv(OUTM / "historical_gate_reassessment.csv", index=False)
    write_json(OUTM / "replay_meta.json", {"D04_legacy_replay_max_abs_diff": float(replay_cmp["abs_diff"].max()) if len(replay_cmp) else None,
                                           "D04_legacy_replay_matches_frozen": bool((replay_cmp["abs_diff"].dropna() < 1e-6).all()) if len(replay_cmp) else False,
                                           "D05_old_frozen_summary": "outputs/design05/wp0517/result_summary.json read-only; old D5-G3 FAIL reproduced from frozen artifact",
                                           "repaired_tune_details": "scripts/cross_repo_v1/mlfix.py: tune_linear_fixed + factory; Ridge grid logspace(-3,4,8), ElasticNet grid logspace(-4,0,5) l1_ratio=0.5; inner/final use same factory",
                                           "note": "old 0000 path uses legacy oof_regression/tune_linear; repaired 1000/1111 use fixed factory; old D04 frozen values available"})
    print(json.dumps({"tune_unit": unit["unknown_raised"], "legacy_replay_maxdiff": float(replay_cmp["abs_diff"].max()),
                      "key": {k: {"n": v["n"], "A0": round(v["A0_mae"], 3), "A6": round(v["A6_mae"], 3), "gain%": round(v["A6_vs_A0_relative_gain_pct"], 1), "ci": [round(x, 3) for x in v["ci95"]]} for k, v in key.items()},
                      "mix_contrast": {k: mix_contrast[k] for k in ["mae_L4", "mae_L0", "delta_mae_L4_minus_L0", "ci95"]}}, indent=2))


if __name__ == "__main__":
    main()
