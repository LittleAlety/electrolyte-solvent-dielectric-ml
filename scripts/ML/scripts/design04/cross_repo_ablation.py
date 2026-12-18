#!/usr/bin/env python
"""WP04F: integrate Repo A microphysical descriptors and run fair A0-A7 ablation.

Deterministic (seed 20261217).  Reproduces:
  outputs/design04/cross_repo/cross_repo_feature_table.csv
  outputs/design04/cross_repo/ablation_pure_epsilon.csv
  outputs/design04/cross_repo/ablation_pure_viscosity.csv
  outputs/design04/cross_repo/ablation_mixture_nonideality.csv
  outputs/design04/cross_repo/ablation_design_risk.csv
  outputs/design04/cross_repo/cross_repo_audit.json

Pre-registered protocol
-----------------------
* Molecule labels:
  - epsilon: mean of dielectric_v04 rows in [293.15, 303.15] K (units dimensionless).
  - viscosity: dynamic, measured Pa*s, Liquid phase only, then the temperature
    closest to 298.15 K within +/-5 K; mean ln(eta/Pa*s) across rows at that T.
* Pure-component ablation:
  - Global 5-fold GroupKFold split by composite scaffold/family group
    (RDKit Murcko scaffold if present, else acyclic:<family>).
  - Primary comparison: common complete-case set where A1 (ORCA SP), A3/A5 (W21),
    and legal Li (A4) are all available; all layers use exactly the same molecules
    and folds.  Secondary: layer-max-availability complete-case and coverage-aware
    (all neutral labelled molecules, fold-wise median imputation + missing
    indicators), plus all-label sensitivity including salts/neutral metal complex.
  - Primary model: Ridge (standardised, alpha by inner grouped CV); secondary:
    ElasticNet and RandomForest.  Targets: epsilon modelled as log10(epsilon);
    viscosity modelled as ln(eta/Pa*s).  Metrics in original units (epsilon) and
    ln(Pa*s) (viscosity).  Primary metric MAE.
  - 95% CI: 2000-rep cluster bootstrap over held-out groups.  Permutation check:
    5000-rep paired sign-flip test on per-molecule absolute-error differences.
* Mixture nonideality: residual target is log(eps_meas/eps_rule), where the
  classical rule is selected on dev by RMSE; train dev, test independent test.
  A7 = structural pair features + physical pair interactions; A0 = structural
  pair features only.  DOI-cluster bootstrap.
* Design risk: train logistic/GBM on dev tasks (labels computed here with the
  budget-0 S1 Looyenga rule), test on frozen independent tasks using the labels
  in outputs/design03/designability_scores.csv.  Compare A0 task features, A6
  task features, and the classical F_x baseline.

No target_* or derived legality/EA columns are used as features.  Repo A and
outputs/design01-03 are read-only.
"""

from __future__ import annotations

import hashlib
import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingClassifier, RandomForestRegressor
from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
from sklearn.metrics import brier_score_loss, log_loss, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

warnings.filterwarnings("ignore")

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/cross_repo"
DATA = ROOT / "data"
HANDOFF = DATA / "design04/repoA_handoff"
UNION = HANDOFF / "cross_repo_identity_union.csv"
CORE = HANDOFF / "core239_microphysics.csv"
W21 = HANDOFF / "w21_246_microphysics.csv"
DIEL = DATA / "dielectric_v04.csv"
VISC = DATA / "viscosity_v02.csv"
DEV_MIX = ROOT / "outputs/design04/common/dev_mixture.csv"
TEST_MIX = ROOT / "outputs/design04/common/test_mixture.csv"
DEV_TASKS = ROOT / "outputs/design04/common/dev_tasks.csv"
TEST_TASKS = ROOT / "outputs/design01/inverse_design_tasks.csv"
TEST_ORIG = ROOT / "outputs/design01/independent_mixture_testset.csv"
D3_SCORES = ROOT / "outputs/design03/designability_scores.csv"
VISC_MIX_DIR = ROOT / "outputs/design04/viscosity"
OUT.mkdir(parents=True, exist_ok=True)
if str(ROOT / "scripts/design01") not in __import__("sys").path:
    __import__("sys").path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

SEED = 20261217
N_BOOT = 2000
N_PERM = 5000
WATER_IK = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
INVALID_LI_KEYS = {"VLKZOEOYAKHREP-UHFFFAOYSA-N", "NEZRFXZYPAIZAD-UHFFFAOYSA-N"}

# ---------------------------------------------------------------------------
# Feature definitions (frozen)
# ---------------------------------------------------------------------------
A0_NUM = [
    "MolWt", "MolLogP", "TPSA", "HBD", "HBA", "RotBonds", "HeavyAtomCount",
    "RingCount", "NumAromaticRings", "NumAliphaticRings", "NumSaturatedRings",
    "FractionCSP3", "NumHeteroatoms", "formal_charge", "n_components",
]
# static DFT blocks (all CORE239-only)
A1_STATIC = ["orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_homo_ev",
             "orca_sp_lumo_ev", "orca_sp_gap_ev"]
A1_GFN2 = ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev",
           "gfn2_lumo_ev", "gfn2_gap_ev"]
A1_ORCA_OPT = ["orca_opt_dipole_D", "orca_opt_polarizability_au",
               "orca_opt_homo_ev", "orca_opt_lumo_ev", "orca_opt_gap_ev"]
A1_B3LYP = ["b3lyp_dipole_D", "b3lyp_gap_ev"]
A1_ALL = A1_STATIC + A1_GFN2 + A1_ORCA_OPT + A1_B3LYP
A2_COLS = ["orca_sp_dipole_D", "orca_sp_polarizability_au",
           "orca_opt_dipole_D", "orca_opt_polarizability_au",
           "gfn2_dipole_D", "gfn2_polarizability_au"]
A3_COLS = [
    "gfn2_homo_free_gas_ev", "gfn2_lumo_free_gas_ev", "gfn2_gap_free_gas_ev",
    "gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev",
    "gfn2_homo_free_water_ev", "gfn2_homo_li_water_ev",
    "gfn2_environment_amp_free_ev", "gfn2_environment_amp_li_ev",
    "shift_homo_free_water_gas", "shift_homo_li_water_gas",
]
A4_COLS = ["gfn2_D_orb_gas_ev", "gfn2_D_IP_gas_ev",
           "gfn2_D_orb_water_ev", "gfn2_D_IP_water_ev"]
A5_COLS = ["donor_atoms", "rotatable_bonds"]
A6_PHYS = list(dict.fromkeys(A1_STATIC + A2_COLS + A3_COLS + A4_COLS + A5_COLS))
A6_EXT_PHYS = list(dict.fromkeys(A1_ALL + A2_COLS + A3_COLS + A4_COLS + A5_COLS))
W21_RAW = [
    "donor_atoms", "rotatable_bonds", "eligible_neutral_single",
    "gfn2_homo_free_gas_ev", "gfn2_lumo_free_gas_ev", "gfn2_gap_free_gas_ev",
    "gfn2_homo_li_gas_ev", "gfn2_lumo_li_gas_ev", "gfn2_gap_li_gas_ev",
    "gfn2_D_orb_gas_ev", "gfn2_homo_free_water_ev", "gfn2_homo_li_water_ev",
    "gfn2_D_orb_water_ev", "gfn2_D_IP_gas_ev", "gfn2_D_IP_water_ev",
    "gfn2_environment_amp_free_ev", "gfn2_environment_amp_li_ev",
]
STATIC_RAW = ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_homo_ev",
              "gfn2_lumo_ev", "gfn2_gap_ev", "b3lyp_dipole_D", "b3lyp_gap_ev",
              "orca_sp_dipole_D", "orca_sp_polarizability_au", "orca_sp_homo_ev",
              "orca_sp_lumo_ev", "orca_sp_gap_ev", "orca_opt_dipole_D",
              "orca_opt_polarizability_au", "orca_opt_homo_ev",
              "orca_opt_lumo_ev", "orca_opt_gap_ev"]

# feature-set -> (extra columns, availability flags added)
LAYER_SPECS = {
    "A0": ([], []),
    "A1": (A1_STATIC, ["core_avail"]),
    "A1_GFN2": (A1_GFN2, ["core_avail"]),
    "A1_ORCA_OPT": (A1_ORCA_OPT, ["core_avail"]),
    "A1_B3LYP": (A1_B3LYP, ["core_avail"]),
    "A1_ALL": (A1_ALL, ["core_avail"]),
    "A2": (A2_COLS, ["core_avail"]),
    "A3": (A3_COLS, ["w21_avail"]),
    "A4": (A4_COLS, ["w21_avail", "li_eligible"]),
    "A5": (A5_COLS, ["w21_avail"]),
    "A6": (A6_PHYS, ["core_avail", "w21_avail", "li_eligible"]),
    "A6_EXT": (A6_EXT_PHYS, ["core_avail", "w21_avail", "li_eligible"]),
}


def stable_int(*parts) -> int:
    h = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).hexdigest()
    return int(h[:8], 16)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# IO and molecule table
# ---------------------------------------------------------------------------
def rdkit_desc(smiles: str):
    try:
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return None
        return {
            "MolWt": Descriptors.MolWt(m),
            "MolLogP": Descriptors.MolLogP(m),
            "TPSA": Descriptors.TPSA(m),
            "HBD": rdMolDescriptors.CalcNumHBD(m),
            "HBA": rdMolDescriptors.CalcNumHBA(m),
            "RotBonds": rdMolDescriptors.CalcNumRotatableBonds(m),
            "HeavyAtomCount": m.GetNumHeavyAtoms(),
            "RingCount": rdMolDescriptors.CalcNumRings(m),
            "NumAromaticRings": rdMolDescriptors.CalcNumAromaticRings(m),
            "NumAliphaticRings": rdMolDescriptors.CalcNumAliphaticRings(m),
            "NumSaturatedRings": rdMolDescriptors.CalcNumSaturatedRings(m),
            "FractionCSP3": rdMolDescriptors.CalcFractionCSP3(m),
            "NumHeteroatoms": rdMolDescriptors.CalcNumHeteroatoms(m),
            "rdkit_formal_charge": Chem.GetFormalCharge(m),
            "n_components_rdkit": len(Chem.GetMolFrags(m)),
            "scaffold": MurckoScaffoldSmiles(mol=m, includeChirality=False),
        }
    except Exception:
        return None


CORE2W21 = {
    "aromatic": "aromatic_hydrocarbon", "other_neutral_liquid": "other",
    "alcohol_polyol": "alcohol", "ester": "ester", "halocarbon": "halogenated",
    "ketone_aldehyde": "ketone_aldehyde", "ether": "ether", "nitro": "nitro",
    "amine": "amine", "carboxylic_acid": "carboxylic_acid", "nitrile": "nitrile",
    "carbonate": "carbonate", "amide": "amide", "phosphate": "phosphate",
}


def build_union_table():
    u = pd.read_csv(UNION)
    c = pd.read_csv(CORE)
    w = pd.read_csv(W21)
    c = c.rename(columns={"family": "family_core"})
    w = w.rename(columns={"family": "family_w21"})
    u = u.merge(c[["inchikey", "family_core"] + STATIC_RAW], on="inchikey", how="left")
    u = u.merge(w[["inchikey", "family_w21"] + W21_RAW], on="inchikey", how="left")
    # One harmonised family: W21 taxonomy where present, mapped CORE taxonomy otherwise.
    u["family"] = np.where(
        u["in_w21_246"].fillna(0).astype(int) == 1,
        u["family_w21"],
        u["family_core"].map(CORE2W21).fillna(u["family_core"]),
    )
    u["family"] = u["family"].fillna("unknown")
    # RDKit descriptors from canonical SMILES
    recs = [rdkit_desc(s) for s in u["canonical_smiles"]]
    if any(r is None for r in recs):
        raise RuntimeError("RDKit failed on some union SMILES")
    rd = pd.DataFrame(recs)
    u = pd.concat([u.reset_index(drop=True), rd.reset_index(drop=True)], axis=1)
    u["formal_charge"] = u["formal_charge"].astype(float)
    u["n_components"] = u["n_components"].astype(float)
    # derived environmental shifts
    u["shift_homo_free_water_gas"] = (u["gfn2_homo_free_water_ev"]
                                      - u["gfn2_homo_free_gas_ev"])
    u["shift_homo_li_water_gas"] = u["gfn2_homo_li_water_ev"] - u["gfn2_homo_li_gas_ev"]
    # availability flags
    u["core_avail"] = u["in_core239"].fillna(0).astype(int)
    u["w21_avail"] = u["in_w21_246"].fillna(0).astype(int)
    u["li_eligible"] = (
        (u["eligible_neutral_single"].fillna(0) == 1)
        & (u["donor_atoms"].fillna(0) > 0)
        & (~u["inchikey"].isin(INVALID_LI_KEYS))
    ).astype(int)
    u["li_qc_invalid"] = u["inchikey"].isin(INVALID_LI_KEYS).astype(int)
    u["scaffold_group"] = np.where(
        u["scaffold"].astype(str).str.len() > 0,
        "scaf:" + u["scaffold"].astype(str),
        "acyc:" + u["family"].astype(str),
    )
    # A0 family dummies
    fam_cats = sorted(u["family"].dropna().unique().tolist())
    for cat in fam_cats:
        u[f"family__{cat}"] = (u["family"] == cat).astype(float)
    u.attrs["fam_cats"] = fam_cats
    # layer availability
    u["A0_available"] = 1
    u["A1_available"] = ((u["core_avail"] == 1)
                         & u[A1_STATIC].notna().all(axis=1)).astype(int)
    u["A2_available"] = (u["core_avail"] == 1).astype(int)
    u["A3_available"] = (u["w21_avail"] == 1).astype(int)
    u["A4_available"] = (u["li_eligible"] == 1).astype(int)
    u["A5_available"] = (u["w21_avail"] == 1).astype(int)
    u["A6_available"] = ((u["A1_available"] == 1) & (u["A3_available"] == 1)
                         & (u["A4_available"] == 1) & (u["A5_available"] == 1)).astype(int)
    u["conformer_count"] = np.nan
    u["Li_motif_count"] = np.nan
    u["conformer_count_available"] = 0
    u["Li_motif_count_available"] = 0
    return u


def get_labels():
    e = pd.read_csv(DIEL)
    ewin = e[e["T_K"].between(293.15, 303.15)].copy()
    el = ewin.groupby("inchikey").agg(
        label_epsilon=("dielectric", "mean"),
        label_epsilon_T_K=("T_K", "mean"),
        label_epsilon_n_rows=("dielectric", "size"),
    ).reset_index()
    v = pd.read_csv(VISC, low_memory=False)
    vdyn = v[(v["value_origin"] == "pa_s_measured") & (v["phase"] == "Liquid")
             & v["T_K"].between(293.15, 303.15)].copy()
    vdyn["dT"] = (vdyn["T_K"] - 298.15).abs()
    vdyn = vdyn.sort_values(["inchikey", "dT", "T_K"])
    sel_T = vdyn.groupby("inchikey", as_index=False)["T_K"].first()
    vsel = vdyn.merge(sel_T, on=["inchikey", "T_K"], how="inner")
    vsel["label_ln_eta"] = np.log(vsel["viscosity_Pa_s"].astype(float))
    vl = vsel.groupby("inchikey").agg(
        label_ln_eta=("label_ln_eta", "mean"),
        label_ln_eta_T_K=("T_K", "mean"),
        label_ln_eta_n_rows=("label_ln_eta", "size"),
    ).reset_index()
    return el, vl, e, v


# ---------------------------------------------------------------------------
# General model utilities
# ---------------------------------------------------------------------------
def build_design(X: pd.DataFrame, base_cols):
    Xb = X[base_cols].apply(pd.to_numeric, errors="coerce").astype(float).copy()
    ind_cols = []
    for c in base_cols:
        if Xb[c].isna().any():
            ind = c + "__na"
            Xb[ind] = Xb[c].isna().astype(float)
            ind_cols.append(ind)
    return Xb, ind_cols


def prep_fold(Xtr: pd.DataFrame, Xte: pd.DataFrame, base_cols, ind_cols, scale=True):
    A = Xtr[base_cols].to_numpy(dtype=float).copy()
    B = Xte[base_cols].to_numpy(dtype=float).copy()
    for j in range(A.shape[1]):
        col = A[:, j]
        med = float(np.nanmedian(col)) if np.isfinite(col).any() else 0.0
        A[np.isnan(A[:, j]), j] = med
        B[np.isnan(B[:, j]), j] = med
    if ind_cols:
        A = np.column_stack([A, Xtr[ind_cols].to_numpy(dtype=float)])
        B = np.column_stack([B, Xte[ind_cols].to_numpy(dtype=float)])
    if scale:
        sc = StandardScaler().fit(A)
        A = sc.transform(A)
        B = sc.transform(B)
    return A, B


def inner_splits(groups, n_splits=3):
    ng = len(np.unique(groups))
    if ng < 2:
        return []
    gkf = GroupKFold(n_splits=min(n_splits, ng))
    return list(gkf.split(np.zeros(len(groups)), groups=groups))


def tune_linear(Xtr, ytr, groups_tr, base_cols, ind_cols, kind):
    if kind == "ridge":
        alphas = np.logspace(-3, 4, 8)
    else:
        alphas = np.logspace(-4, 0, 5)
    splits = inner_splits(groups_tr, 3)
    if not splits:
        return float(alphas[2])
    best_a, best_score = float(alphas[2]), np.inf
    for alpha in alphas:
        errs = []
        for itr, ite in splits:
            A, B = prep_fold(Xtr.iloc[itr], Xtr.iloc[ite], base_cols, ind_cols, scale=True)
            if kind == "ridge":
                mdl = Ridge(alpha=float(alpha))
            else:
                mdl = ElasticNet(alpha=float(alpha), l1_ratio=0.5, max_iter=5000)
            mdl.fit(A, ytr[itr])
            errs.extend((mdl.predict(B) - ytr[ite]) ** 2)
        score = float(np.mean(errs))
        if score < best_score:
            best_score, best_a = score, float(alpha)
    return best_a


def make_folds(eval_df, global_fold_col):
    folds = eval_df[global_fold_col].to_numpy()
    uniq = sorted(pd.unique(folds))
    ok = (len(uniq) >= 2 and all(((folds == k).sum() > 0 and (folds != k).sum() > 0)
                                 for k in uniq))
    if ok:
        return folds, "global"
    # local fallback by group (only for very small secondary sets)
    groups = eval_df["scaffold_group"].to_numpy()
    out = np.zeros(len(eval_df), dtype=int)
    ng = len(np.unique(groups))
    if ng >= 2:
        for k, (_, te) in enumerate(GroupKFold(n_splits=min(5, ng)).split(eval_df, groups=groups)):
            out[te] = k
    return out, "local_fallback"


def oof_regression(X, y, groups, fold_ids, base_cols, ind_cols, target_kind, seed):
    models = ["Ridge", "ElasticNet", "RandomForest"]
    oof = {m: np.full(len(X), np.nan) for m in models}
    y = np.asarray(y, dtype=float)
    yfit = np.log10(y) if target_kind == "eps" else y.copy()
    for k in sorted(pd.unique(fold_ids)):
        te = fold_ids == k
        tr = ~te
        if te.sum() == 0 or tr.sum() == 0:
            continue
        Xtr = X.iloc[np.where(tr)[0]]
        Xte = X.iloc[np.where(te)[0]]
        ytr = yfit[tr]
        gtr = groups[tr]
        A, B = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=True)
        for kind in ("Ridge", "ElasticNet"):
            alpha = tune_linear(Xtr, ytr, gtr, base_cols, ind_cols, kind)
            if kind == "Ridge":
                mdl = Ridge(alpha=alpha)
            else:
                mdl = ElasticNet(alpha=alpha, l1_ratio=0.5, max_iter=5000)
            mdl.fit(A, ytr)
            pr = mdl.predict(B)
            oof[kind][te] = (10 ** pr) if target_kind == "eps" else pr
        Ar, Br = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=False)
        rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=2,
                                   max_features=0.5, random_state=seed + int(k),
                                   n_jobs=1)
        rf.fit(Ar, ytr)
        pr = rf.predict(Br)
        oof["RandomForest"][te] = (10 ** pr) if target_kind == "eps" else pr
    return oof


def reg_point_metrics(y, p):
    y = np.asarray(y, float); p = np.asarray(p, float)
    mae = float(np.mean(np.abs(p - y)))
    rmse = float(np.sqrt(np.mean((p - y) ** 2)))
    try:
        rho = float(spearmanr(y, p).statistic)
    except Exception:
        rho = np.nan
    return mae, rmse, rho


def cluster_bootstrap_regression(y, pred_layer, pred_base, groups, seed):
    y = np.asarray(y, float)
    pl = np.asarray(pred_layer, float)
    pb = np.asarray(pred_base, float)
    uniq, codes = np.unique(groups, return_inverse=True)
    G = len(uniq)
    el = np.abs(pl - y); eb = np.abs(pb - y)
    sl = (pl - y) ** 2; sb = (pb - y) ** 2
    g_el = np.bincount(codes, weights=el, minlength=G)
    g_eb = np.bincount(codes, weights=eb, minlength=G)
    g_sl = np.bincount(codes, weights=sl, minlength=G)
    g_sb = np.bincount(codes, weights=sb, minlength=G)
    g_n = np.bincount(codes, minlength=G).astype(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, G, size=(N_BOOT, G))
    n = g_n[idx].sum(axis=1)
    mae_l = g_el[idx].sum(axis=1) / n
    mae_b = g_eb[idx].sum(axis=1) / n
    rmse_l = np.sqrt(g_sl[idx].sum(axis=1) / n)
    rmse_b = np.sqrt(g_sb[idx].sum(axis=1) / n)
    d_mae = mae_l - mae_b
    d_rmse = rmse_l - rmse_b
    q = lambda a: (float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5)))
    return {
        "mae_l_ci": q(mae_l), "mae_b_ci": q(mae_b),
        "rmse_l_ci": q(rmse_l), "rmse_b_ci": q(rmse_b),
        "d_mae_ci": q(d_mae), "d_rmse_ci": q(d_rmse),
    }


def paired_perm_p(y, pred_layer, pred_base, seed):
    y = np.asarray(y, float)
    d = np.abs(np.asarray(pred_layer, float) - y) - np.abs(np.asarray(pred_base, float) - y)
    obs = float(d.mean())
    if np.allclose(d, 0):
        return 1.0
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(N_PERM, len(d)))
    perm = (signs * d).mean(axis=1)
    return float(np.mean(np.abs(perm) >= abs(obs) - 1e-15))


def run_feature_set(eval_df, feature_set, task, regime, target_kind, global_fold_col,
                    cache, rows, model_list=("Ridge", "ElasticNet", "RandomForest")):
    """Fit one feature set (A0 + layer extras) on eval_df and compare with A0."""
    base_extra, flags = LAYER_SPECS[feature_set]
    base_cols = list(dict.fromkeys(A0_COLS + base_extra + flags))
    eval_iks = eval_df["inchikey"].astype(str).tolist()
    eval_df = eval_df.reset_index(drop=True)
    folds, fold_kind = make_folds(eval_df, global_fold_col)
    y = eval_df[target_label_col[target_kind]].to_numpy(float)
    groups = eval_df["scaffold_group"].to_numpy()
    X_all = eval_df
    Xd, ind_cols = build_design(X_all, base_cols)
    preds = oof_regression(Xd, y, groups, folds, base_cols, ind_cols,
                           target_kind, stable_int(SEED, task, regime, feature_set))
    key = f"{target_kind}|{regime}|" + hashlib.md5(
        ("|".join(eval_iks) + "|" + "|".join(map(str, folds))).encode()).hexdigest()
    if feature_set == "A0":
        base_preds = preds
        cache[key] = preds
    elif key in cache:
        base_preds = cache[key]
    else:
        A0_d, A0_ind = build_design(X_all, A0_COLS)
        base_preds = oof_regression(A0_d, y, groups, folds, A0_COLS, A0_ind,
                                    target_kind, stable_int(SEED, task, regime, "A0"))
        cache[key] = base_preds
    for model in model_list:
        pl = preds[model]; pb = base_preds[model]
        if np.isnan(pl).any() or np.isnan(pb).any():
            continue
        mae, rmse, rho = reg_point_metrics(y, pl)
        b_mae, b_rmse, _ = reg_point_metrics(y, pb)
        boot = cluster_bootstrap_regression(
            y, pl, pb, groups,
            stable_int(SEED, task, regime, feature_set, model, "boot"))
        perm_p = paired_perm_p(y, pl, pb,
                               stable_int(SEED, task, regime, feature_set, model, "perm"))
        rows.append({
            "task": task,
            "eval_regime": regime,
            "feature_set": feature_set,
            "model": model,
            "n_molecules": int(len(eval_df)),
            "n_groups": int(len(np.unique(groups))),
            "n_features": int(Xd.shape[1]),
            "fold_source": fold_kind,
            "target_transform": ("log10(epsilon)" if target_kind == "eps"
                                 else "ln(eta_Pa_s)"),
            "mae": mae, "rmse": rmse, "spearman": rho,
            "mae_ci_low": boot["mae_l_ci"][0], "mae_ci_high": boot["mae_l_ci"][1],
            "rmse_ci_low": boot["rmse_l_ci"][0], "rmse_ci_high": boot["rmse_l_ci"][1],
            "baseline_feature_set": "A0",
            "baseline_mae": b_mae, "baseline_rmse": b_rmse,
            "baseline_mae_ci_low": boot["mae_b_ci"][0],
            "baseline_mae_ci_high": boot["mae_b_ci"][1],
            "delta_mae": mae - b_mae,
            "delta_mae_ci_low": boot["d_mae_ci"][0],
            "delta_mae_ci_high": boot["d_mae_ci"][1],
            "delta_mae_pct": (100.0 * (mae - b_mae) / b_mae if b_mae else np.nan),
            "delta_rmse": rmse - b_rmse,
            "delta_rmse_ci_low": boot["d_rmse_ci"][0],
            "delta_rmse_ci_high": boot["d_rmse_ci"][1],
            "permutation_p": perm_p,
        })
    # cache A0 predictions when this was A0 (already done above)


# ---------------------------------------------------------------------------
# Pure-component ablation
# ---------------------------------------------------------------------------
target_label_col = {"eps": "label_epsilon", "visc": "label_ln_eta"}


def run_pure_task(u, target_kind, task_name):
    label_col = target_label_col[target_kind]
    lab = u[u[label_col].notna()].copy()
    # Global fold assignment on neutral labelled molecules
    neutral = lab[lab["identity_class"] == "neutral"].copy()
    groups = neutral["scaffold_group"].to_numpy()
    folds = np.zeros(len(neutral), dtype=int)
    ng = len(np.unique(groups))
    if ng >= 2:
        for k, (_, te) in enumerate(GroupKFold(n_splits=min(5, ng)).split(neutral, groups=groups)):
            folds[te] = k
    neutral["_fold"] = folds
    fold_map = neutral["_fold"].to_dict()
    u = u.copy()
    u["_fold"] = u.index.map(fold_map)
    u = u[u[label_col].notna()].copy()
    rows = []
    cache = {}
    # --- primary common complete case: all layers on identical molecules/folds ---
    common = u[(u["identity_class"] == "neutral") & (u["A6_available"] == 1)].copy()
    common["_fold"] = common["_fold"].fillna(0).astype(int)
    for fs in LAYER_SPECS:
        run_feature_set(common, fs, task_name, "primary_common_complete_case",
                        target_kind, "_fold", cache, rows)
    # --- layer max availability ---
    layer_main = ["A0", "A1", "A2", "A3", "A4", "A5", "A6"]
    for fs in layer_main:
        if fs == "A0":
            mask = (u["identity_class"] == "neutral")
        else:
            mask = (u["identity_class"] == "neutral") & (u[f"{fs}_available"] == 1)
        ev = u[mask].copy()
        ev["_fold"] = ev["_fold"].fillna(0).astype(int)
        run_feature_set(ev, fs, task_name, "layer_max_availability",
                        target_kind, "_fold", cache, rows)
    # --- coverage-aware all neutral ---
    cov = u[u["identity_class"] == "neutral"].copy()
    cov["_fold"] = cov["_fold"].fillna(0).astype(int)
    for fs in LAYER_SPECS:
        run_feature_set(cov, fs, task_name, "coverage_aware_all_neutral",
                        target_kind, "_fold", cache, rows)
    # --- all labels including salts/complex ---
    for fs in ["A0", "A1", "A6"]:
        ev = u.copy()
        ev["_fold"] = ev["_fold"].fillna(0).astype(int)
        run_feature_set(ev, fs, task_name, "all_labels_including_salts",
                        target_kind, "_fold", cache, rows)
    return pd.DataFrame(rows), neutral


# ---------------------------------------------------------------------------
# Component table for arbitrary molecules (mixture / tasks)
# ---------------------------------------------------------------------------
def build_component_table(u, smiles_map):
    fam_cols = [c for c in u.columns if c.startswith("family__")]
    cols = ["name"] + A0_NUM + fam_cols + A6_PHYS + ["core_avail", "w21_avail",
                                                     "li_eligible"]
    ux = u.set_index("inchikey")
    rows = {}
    for ik, s in smiles_map.items():
        if ik in ux.index:
            r = ux.loc[ik]
            rows[ik] = r[cols].to_dict()
        else:
            d = rdkit_desc(s)
            if d is None:
                continue
            rec = {"name": None}
            for c in A0_NUM:
                if c == "formal_charge":
                    rec[c] = d["rdkit_formal_charge"]
                elif c == "n_components":
                    rec[c] = d["n_components_rdkit"]
                else:
                    rec[c] = d.get(c, np.nan)
            for c in fam_cols:
                rec[c] = 0.0
            for c in A6_PHYS:
                rec[c] = np.nan
            rec["core_avail"] = 0
            rec["w21_avail"] = 0
            rec["li_eligible"] = 0
            rows[ik] = rec
    comp = pd.DataFrame.from_dict(rows, orient="index")
    comp.index.name = "inchikey"
    return comp


def smiles_map_from(mixes):
    m = {}
    for df in mixes:
        for a, b in [("ik_a", "smiles_a"), ("ik_b", "smiles_b"),
                     ("ik1", "smiles1"), ("ik2", "smiles2")]:
            if a in df.columns and b in df.columns:
                for ik, s in zip(df[a], df[b]):
                    if isinstance(ik, str) and isinstance(s, str):
                        m.setdefault(ik, s)
    return m


# ---------------------------------------------------------------------------
# Mixture nonideality
# ---------------------------------------------------------------------------
def build_mixture_pair_features(df, comp, pair_cols, include_phys):
    A0_COLS_LOCAL = A0_NUM
    fam_cols = [c for c in comp.columns if c.startswith("family__")]
    A = comp.reindex(df["ik_a"].to_numpy())
    B = comp.reindex(df["ik_b"].to_numpy())
    if A.isna().all(axis=1).any() or B.isna().all(axis=1).any():
        raise RuntimeError("missing component in mixture feature table")
    A = A.reset_index(drop=True); B = B.reset_index(drop=True)
    out = pd.DataFrame(index=range(len(df)))
    out["x_a"] = df["x_a"].to_numpy(float)
    out["phi_a"] = df["phi_a"].to_numpy(float)
    out["x_a_x1mx"] = out["x_a"] * (1 - out["x_a"])
    out["T_K"] = df["T"].to_numpy(float)
    out["eps_a"] = df["eps_a"].to_numpy(float)
    out["eps_b"] = df["eps_b"].to_numpy(float)
    out["contrast_abs"] = np.abs(out["eps_a"] - out["eps_b"])
    out["contrast_rel"] = np.abs(np.log(out["eps_a"] / out["eps_b"]))
    out["water_flag"] = (df["stratum"].to_numpy() == "water").astype(float)
    out["protic_flag"] = (df["stratum"].to_numpy() == "protic").astype(float)
    out["hbd_a"] = A["HBD"].to_numpy(float)
    out["hbd_b"] = B["HBD"].to_numpy(float)
    for c in A0_COLS_LOCAL:
        a = A[c].to_numpy(float); b = B[c].to_numpy(float)
        out[f"a0_{c}__mean"] = (a + b) / 2.0
        out[f"a0_{c}__absdiff"] = np.abs(a - b)
    for c in fam_cols:
        a = A[c].to_numpy(float); b = B[c].to_numpy(float)
        out[f"{c}__max"] = np.maximum(a, b)
    hbd_a = A["HBD"].to_numpy(float); hba_a = A["HBA"].to_numpy(float)
    hbd_b = B["HBD"].to_numpy(float); hba_b = B["HBA"].to_numpy(float)
    out["hbd_hba_cross"] = hbd_a * hba_b + hbd_b * hba_a
    out["hbd_hba_cross_both"] = hbd_a * hbd_b + hba_a * hba_b
    out["hbd_sum"] = hbd_a + hbd_b
    out["hba_sum"] = hba_a + hba_b
    if include_phys:
        for c in A6_PHYS:
            a = A[c].to_numpy(float); b = B[c].to_numpy(float)
            out[f"phys_{c}__mean"] = (a + b) / 2.0
            out[f"phys_{c}__absdiff"] = np.abs(a - b)
        out["both_core"] = (A["core_avail"].to_numpy(float) * B["core_avail"].to_numpy(float))
        out["both_w21"] = (A["w21_avail"].to_numpy(float) * B["w21_avail"].to_numpy(float))
        out["both_li_eligible"] = (A["li_eligible"].to_numpy(float) * B["li_eligible"].to_numpy(float))
        for c in ["orca_sp_dipole_D", "gfn2_dipole_D", "orca_opt_dipole_D"]:
            if c in A.columns:
                out[f"{c}__product"] = A[c].to_numpy(float) * B[c].to_numpy(float)
        for c in ["orca_sp_polarizability_au", "gfn2_polarizability_au"]:
            if c in A.columns:
                out[f"{c}__product"] = A[c].to_numpy(float) * B[c].to_numpy(float)
    out = out.loc[:, ~out.columns.duplicated()]
    return out


def fit_predict_mixture(Xtr, ytr, gtr, Xte, base_cols, ind_cols, seed):
    # Ridge alpha by inner DOI-grouped CV
    alphas = np.logspace(-3, 4, 8)
    splits = inner_splits(gtr, 5)
    best_a, best_score = 1.0, np.inf
    for alpha in alphas:
        errs = []
        for itr, ite in splits:
            A, B = prep_fold(Xtr.iloc[itr], Xtr.iloc[ite], base_cols, ind_cols, scale=True)
            mdl = Ridge(alpha=float(alpha)).fit(A, ytr[itr])
            errs.extend((mdl.predict(B) - ytr[ite]) ** 2)
        score = float(np.mean(errs)) if errs else np.inf
        if score < best_score:
            best_score, best_a = score, float(alpha)
    A, B = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=True)
    ridge = Ridge(alpha=best_a).fit(A, ytr)
    preds = {"Ridge": ridge.predict(B)}
    Ar, Br = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=False)
    rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=5,
                               max_features=0.5, random_state=seed, n_jobs=1)
    rf.fit(Ar, ytr)
    preds["RandomForest"] = rf.predict(Br)
    return preds, best_a


def cluster_bootstrap_mixture(y, pred_layer, pred_base, dois, seed):
    y = np.asarray(y, float)
    pl = np.asarray(pred_layer, float); pb = np.asarray(pred_base, float)
    uniq, codes = np.unique(dois, return_inverse=True)
    G = len(uniq)
    g_el = np.bincount(codes, weights=np.abs(pl - y), minlength=G)
    g_eb = np.bincount(codes, weights=np.abs(pb - y), minlength=G)
    g_sl = np.bincount(codes, weights=(pl - y) ** 2, minlength=G)
    g_sb = np.bincount(codes, weights=(pb - y) ** 2, minlength=G)
    g_n = np.bincount(codes, minlength=G).astype(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, G, size=(N_BOOT, G))
    n = g_n[idx].sum(axis=1)
    mae_l = g_el[idx].sum(axis=1) / n
    mae_b = g_eb[idx].sum(axis=1) / n
    rmse_l = np.sqrt(g_sl[idx].sum(axis=1) / n)
    rmse_b = np.sqrt(g_sb[idx].sum(axis=1) / n)
    q = lambda a: (float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5)))
    return {
        "mae_l_ci": q(mae_l), "mae_b_ci": q(mae_b),
        "rmse_l_ci": q(rmse_l), "rmse_b_ci": q(rmse_b),
        "d_mae_ci": q(mae_l - mae_b), "d_rmse_ci": q(rmse_l - rmse_b),
    }


def run_mixture(u, dev, test, comp):
    # select classical rule on dev by RMSE
    dev_rules = rules(dev["x_a"].to_numpy(float), dev["phi_a"].to_numpy(float),
                      dev["eps_a"].to_numpy(float), dev["eps_b"].to_numpy(float))
    test_rules = rules(test["x_a"].to_numpy(float), test["phi_a"].to_numpy(float),
                       test["eps_a"].to_numpy(float), test["eps_b"].to_numpy(float))
    rule_names = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]
    rule_rmse = {k: float(np.sqrt(np.mean((dev["epsilon_meas"].to_numpy(float)
                                           - dev_rules[k]) ** 2)))
                 for k in rule_names}
    best_rule = min(rule_names, key=lambda k: rule_rmse[k])
    dev["_rule"] = dev_rules[best_rule]
    test["_rule"] = test_rules[best_rule]
    dev["_y_logexcess"] = np.log(dev["epsilon_meas"].to_numpy(float)
                                 / dev["_rule"].to_numpy(float))
    test["_y_logexcess"] = np.log(test["epsilon_meas"].to_numpy(float)
                                  / test["_rule"].to_numpy(float))
    # pair feature frames (same columns)
    F0_dev = build_mixture_pair_features(dev, comp, None, False)
    F7_dev = build_mixture_pair_features(dev, comp, None, True)
    F0_test = build_mixture_pair_features(test, comp, None, False)
    F7_test = build_mixture_pair_features(test, comp, None, True)
    A0_PAIR_COLS = list(F0_dev.columns)
    A7_PAIR_COLS = list(F7_dev.columns)
    rows = []
    regimes = ["all_test_coverage_aware", "both_components_physical_complete"]
    for regime in regimes:
        if regime == "all_test_coverage_aware":
            tr_mask = np.ones(len(dev), dtype=bool)
            te_mask = np.ones(len(test), dtype=bool)
        else:
            tr_mask = ((dev["ik_a"].map(comp["core_avail"]).fillna(0).to_numpy() == 1)
                       & (dev["ik_b"].map(comp["core_avail"]).fillna(0).to_numpy() == 1)
                       & (dev["ik_a"].map(comp["w21_avail"]).fillna(0).to_numpy() == 1)
                       & (dev["ik_b"].map(comp["w21_avail"]).fillna(0).to_numpy() == 1)
                       & (dev["ik_a"].map(comp["li_eligible"]).fillna(0).to_numpy() == 1)
                       & (dev["ik_b"].map(comp["li_eligible"]).fillna(0).to_numpy() == 1))
            te_mask = ((test["ik_a"].map(comp["core_avail"]).fillna(0).to_numpy() == 1)
                       & (test["ik_b"].map(comp["core_avail"]).fillna(0).to_numpy() == 1)
                       & (test["ik_a"].map(comp["w21_avail"]).fillna(0).to_numpy() == 1)
                       & (test["ik_b"].map(comp["w21_avail"]).fillna(0).to_numpy() == 1)
                       & (test["ik_a"].map(comp["li_eligible"]).fillna(0).to_numpy() == 1)
                       & (test["ik_b"].map(comp["li_eligible"]).fillna(0).to_numpy() == 1))
        dev_sub = dev.loc[tr_mask].reset_index(drop=True)
        test_sub = test.loc[te_mask].reset_index(drop=True)
        if len(dev_sub) < 20 or len(test_sub) < 20:
            continue
        for fs, Fdev, Ftest, cols in [
                ("A0_pair", F0_dev.loc[tr_mask].reset_index(drop=True),
                 F0_test.loc[te_mask].reset_index(drop=True), A0_PAIR_COLS),
                ("A7_pair", F7_dev.loc[tr_mask].reset_index(drop=True),
                 F7_test.loc[te_mask].reset_index(drop=True), A7_PAIR_COLS)]:
            Xall = pd.concat([Fdev, Ftest], ignore_index=True)
            Xd, ind_cols = build_design(Xall, cols)
            Xtr = Xd.iloc[:len(Fdev)].reset_index(drop=True)
            Xte = Xd.iloc[len(Fdev):].reset_index(drop=True)
            ytr = dev_sub["_y_logexcess"].to_numpy(float)
            gtr = dev_sub["doi"].to_numpy()
            pred_log, alpha = fit_predict_mixture(
                Xtr, ytr, gtr, Xte, cols, ind_cols,
                stable_int(SEED, "mixture", regime, fs, best_rule))
            base_log = None
            if fs == "A7_pair":
                # refit A0 pair on identical rows for paired comparison
                Xall0 = pd.concat([F0_dev.loc[tr_mask].reset_index(drop=True),
                                   F0_test.loc[te_mask].reset_index(drop=True)], ignore_index=True)
                Xd0, ind0 = build_design(Xall0, A0_PAIR_COLS)
                base_log, _ = fit_predict_mixture(
                    Xd0.iloc[:len(dev_sub)].reset_index(drop=True), ytr, gtr,
                    Xd0.iloc[len(dev_sub):].reset_index(drop=True),
                    A0_PAIR_COLS, ind0, stable_int(SEED, "mixture", regime, "A0_pair", best_rule))
            else:
                base_log = pred_log
            y_test = test_sub["epsilon_meas"].to_numpy(float)
            rule_test = test_sub["_rule"].to_numpy(float)
            for model in ("Ridge", "RandomForest"):
                pl = rule_test * np.exp(pred_log[model])
                pb = rule_test * np.exp(base_log[model])
                mae, rmse, rho = reg_point_metrics(y_test, pl)
                b_mae, b_rmse, _ = reg_point_metrics(y_test, pb)
                boot = cluster_bootstrap_mixture(
                    y_test, pl, pb, test_sub["doi"].to_numpy(),
                    stable_int(SEED, "mixture", regime, fs, model, best_rule, "boot"))
                lm = float(np.sqrt(np.mean((pred_log[model]
                                            - test_sub["_y_logexcess"].to_numpy(float)) ** 2)))
                lmae = float(np.mean(np.abs(pred_log[model]
                                            - test_sub["_y_logexcess"].to_numpy(float))))
                rows.append({
                    "task": "mixture_dielectric_excess",
                    "eval_regime": regime,
                    "feature_set": fs,
                    "model": model,
                    "n_train": int(len(dev_sub)),
                    "n_test": int(len(test_sub)),
                    "n_test_dois": int(test_sub["doi"].nunique()),
                    "n_train_dois": int(dev_sub["doi"].nunique()),
                    "n_features": int(Xd.shape[1]),
                    "classical_rule_selected_on_dev": best_rule,
                    "dev_rule_rmse": rule_rmse[best_rule],
                    "target_transform": "log(epsilon_meas/epsilon_rule)",
                    "rmse": rmse, "mae": mae, "spearman": rho,
                    "rmse_ci_low": boot["rmse_l_ci"][0], "rmse_ci_high": boot["rmse_l_ci"][1],
                    "mae_ci_low": boot["mae_l_ci"][0], "mae_ci_high": boot["mae_l_ci"][1],
                    "baseline_feature_set": "A0_pair",
                    "baseline_rmse": b_rmse, "baseline_mae": b_mae,
                    "delta_rmse": rmse - b_rmse,
                    "delta_rmse_ci_low": boot["d_rmse_ci"][0],
                    "delta_rmse_ci_high": boot["d_rmse_ci"][1],
                    "delta_mae": mae - b_mae,
                    "delta_mae_ci_low": boot["d_mae_ci"][0],
                    "delta_mae_ci_high": boot["d_mae_ci"][1],
                    "logratio_rmse": lm, "logratio_mae": lmae,
                    "ridge_alpha_selected": (alpha if model == "Ridge" else np.nan),
                })
    out = pd.DataFrame(rows)
    meta = {"rule_rmse_dev": rule_rmse, "best_rule": best_rule}
    return out, meta


# ---------------------------------------------------------------------------
# Viscosity nonideality on matched dielectric-viscosity data (WP04D output)
# ---------------------------------------------------------------------------
def oof_ridge_rf(X, y, groups, folds, base_cols, ind_cols, seed):
    oof = {"Ridge": np.full(len(X), np.nan), "RandomForest": np.full(len(X), np.nan)}
    alphas = []
    for k in sorted(pd.unique(folds)):
        te = folds == k
        tr = ~te
        if te.sum() == 0 or tr.sum() == 0:
            continue
        Xtr = X.iloc[np.where(tr)[0]]
        Xte = X.iloc[np.where(te)[0]]
        A, B = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=True)
        alpha = tune_linear(Xtr, y[tr], groups[tr], base_cols, ind_cols, "ridge")
        alphas.append(alpha)
        oof["Ridge"][te] = Ridge(alpha=alpha).fit(A, y[tr]).predict(B)
        Ar, Br = prep_fold(Xtr, Xte, base_cols, ind_cols, scale=False)
        rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=5,
                                   max_features=0.5, random_state=seed + int(k),
                                   n_jobs=1)
        rf.fit(Ar, y[tr])
        oof["RandomForest"][te] = rf.predict(Br)
    return oof, (float(np.median(alphas)) if alphas else np.nan)


def run_matched_viscosity(u, comp):
    path = VISC_MIX_DIR / "joint_property_dataset.csv"
    meta = {"source": str(path.relative_to(ROOT)),
            "available": bool(path.exists())}
    if not path.exists():
        meta["status"] = "skipped: matched viscosity file absent"
        return pd.DataFrame(), meta
    j = pd.read_csv(path)
    j = j[j["viscosity_excess"].notna()].copy()
    j["ik_a"] = j["pair_key"].str.split("|").str[0]
    j["ik_b"] = j["pair_key"].str.split("|").str[1]
    meta.update({
        "status": "analyzed",
        "n_rows_with_excess": int(len(j)),
        "n_dois": int(j["doi"].nunique()),
        "n_pairs": int(j["pair_key"].nunique()),
        "n_systems": int(j["system_key"].nunique()),
        "tier_counts": {str(k): int(v) for k, v in j["tier"].value_counts().items()},
        "note": "matched Tier A/B/C rows with non-missing viscosity_excess; the source "
                "has no dev/test split, so evaluation uses pair-grouped 5-fold OOF CV",
    })
    F0 = build_mixture_pair_features(j, comp, None, False)
    F7 = build_mixture_pair_features(j, comp, None, True)
    cols0 = list(F0.columns); cols7 = list(F7.columns)
    union_iks = set(u["inchikey"])
    rows = []
    for regime in ["matched_grouped_cv_all_excess",
                   "matched_grouped_cv_both_components_in_union"]:
        if regime == "matched_grouped_cv_all_excess":
            mask = np.ones(len(j), dtype=bool)
        else:
            mask = (j["ik_a"].isin(union_iks) & j["ik_b"].isin(union_iks)).to_numpy()
        sub = j.loc[mask].reset_index(drop=True)
        if len(sub) < 20:
            continue
        F0s = F0.loc[mask].reset_index(drop=True)
        F7s = F7.loc[mask].reset_index(drop=True)
        groups = sub["pair_key"].to_numpy()
        folds = np.zeros(len(sub), dtype=int)
        ng = len(np.unique(groups))
        if ng >= 2:
            for k, (_, te) in enumerate(GroupKFold(n_splits=min(5, ng)).split(sub, groups=groups)):
                folds[te] = k
        y = sub["viscosity_excess"].to_numpy(float)
        preds = {}
        for fs, F, cols in [("A0_pair", F0s, cols0), ("A7_pair", F7s, cols7)]:
            Xd, ind_cols = build_design(F, cols)
            oof, alpha = oof_ridge_rf(Xd, y, groups, folds, cols, ind_cols,
                                      stable_int(SEED, "viscosity_nonideality", regime, fs))
            preds[fs] = (oof, alpha, Xd.shape[1])
        for fs in ["A0_pair", "A7_pair"]:
            oof, alpha, nfeat = preds[fs]
            base_oof = preds["A0_pair"][0]
            for model in ("Ridge", "RandomForest"):
                pl = oof[model]; pb = base_oof[model]
                mae, rmse, rho = reg_point_metrics(y, pl)
                b_mae, b_rmse, _ = reg_point_metrics(y, pb)
                boot = cluster_bootstrap_mixture(
                    y, pl, pb, sub["doi"].to_numpy(),
                    stable_int(SEED, "viscosity_nonideality", regime, fs, model, "boot"))
                rows.append({
                    "task": "viscosity_excess",
                    "eval_regime": regime,
                    "feature_set": fs,
                    "model": model,
                    "n_train": np.nan,
                    "n_test": int(len(sub)),
                    "n_test_dois": int(sub["doi"].nunique()),
                    "n_test_pairs": int(sub["pair_key"].nunique()),
                    "n_test_systems": int(sub["system_key"].nunique()),
                    "n_train_dois": np.nan,
                    "n_features": int(nfeat),
                    "classical_rule_selected_on_dev": "viscosity_loglin_baseline (provided; not dev-selected)",
                    "dev_rule_rmse": np.nan,
                    "target_transform": "ln(eta)-loglin_baseline (viscosity_excess)",
                    "metric_units": "ln(Pa*s) excess",
                    "rmse": rmse, "mae": mae, "spearman": rho,
                    "rmse_ci_low": boot["rmse_l_ci"][0], "rmse_ci_high": boot["rmse_l_ci"][1],
                    "mae_ci_low": boot["mae_l_ci"][0], "mae_ci_high": boot["mae_l_ci"][1],
                    "baseline_feature_set": "A0_pair",
                    "baseline_rmse": b_rmse, "baseline_mae": b_mae,
                    "delta_rmse": rmse - b_rmse,
                    "delta_rmse_ci_low": boot["d_rmse_ci"][0],
                    "delta_rmse_ci_high": boot["d_rmse_ci"][1],
                    "delta_mae": mae - b_mae,
                    "delta_mae_ci_low": boot["d_mae_ci"][0],
                    "delta_mae_ci_high": boot["d_mae_ci"][1],
                    "logratio_rmse": rmse, "logratio_mae": mae,
                    "ridge_alpha_selected": (alpha if model == "Ridge" else np.nan),
                })
    out = pd.DataFrame(rows)
    meta["n_feature_sets"] = 2
    meta["cv"] = "pair-grouped 5-fold OOF"
    return out, meta


# ---------------------------------------------------------------------------
# Design-time risk
# ---------------------------------------------------------------------------
def task_context(mix, tasks, mode):
    if mode == "dev":
        mix = mix.copy()
        mix["_group"] = mix["doi"].astype(str) + "|" + mix["pair_key"].astype(str) + "|" + mix["T"].astype(str)
        xcol, e1c, e2c = "x_a", "eps_a", "eps_b"
        vm1 = mix["V_m_a_cm3_mol"].to_numpy(float); vm2 = mix["V_m_b_cm3_mol"].to_numpy(float)
        ik1c, ik2c = "ik_a", "ik_b"
        mix["_vm1"] = vm1; mix["_vm2"] = vm2
    else:
        mix = mix.copy()
        mix["_group"] = mix["doi"].astype(str) + "|" + mix["pair"].astype(str) + "|" + mix["T"].astype(str)
        xcol, e1c, e2c = "x1", "eps1", "eps2"
        mix["_vm1"] = mix["mw1"].to_numpy(float) / mix["rho1"].to_numpy(float)
        mix["_vm2"] = mix["mw2"].to_numpy(float) / mix["rho2"].to_numpy(float)
        ik1c, ik2c = "ik1", "ik2"
    interp = {}
    for g, sub in mix.groupby("_group"):
        sub = sub.sort_values(xcol)
        if sub[xcol].nunique() >= 3:
            interp[g] = PchipInterpolator(sub[xcol].to_numpy(float),
                                          sub["epsilon_meas"].to_numpy(float), extrapolate=True)
    gd = {}
    for g, sub in mix.groupby("_group"):
        sub = sub.sort_values(xcol)
        gd[g] = {
            "e1": float(sub[e1c].iloc[0]), "e2": float(sub[e2c].iloc[0]),
            "vm1": float(sub["_vm1"].iloc[0]), "vm2": float(sub["_vm2"].iloc[0]),
        }
    rows = []
    for _, t in tasks.iterrows():
        g = t["group"]
        if g not in interp or g not in gd:
            continue
        z = gd[g]
        e1, e2, vm1v, vm2v = z["e1"], z["e2"], z["vm1"], z["vm2"]
        xg = np.linspace(float(t["allowed_x_min"]), float(t["allowed_x_max"]), 801)
        phig = xg * vm1v / (xg * vm1v + (1 - xg) * vm2v)
        rr = rules(xg, phig, e1, e2)
        looy = rr["looyenga"]
        center = float(t["eps_target_center"])
        j = int(np.argmin(np.abs(looy - center)))
        xrec = float(xg[j])
        eps_true = float(interp[g](xrec))
        half = float(t["half_width"])
        fx = 3.0 * looy[j] ** (2 / 3) * (e1 ** (1 / 3) - e2 ** (1 / 3))
        spread = float(max(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga"))
                       - min(rr[k][j] for k in ("mole_linear", "lichtenecker", "looyenga")))
        xs = []
        for k in ("mole_linear", "lichtenecker", "looyenga"):
            jj = int(np.argmin(np.abs(rr[k] - center)))
            xs.append(float(xg[jj]))
        eps_lo, eps_hi = min(e1, e2), max(e1, e2)
        interp_pos = float((center - eps_lo) / max(eps_hi - eps_lo, 1e-9))
        rows.append({
            "task_id": t["task_id"], "group": g, "doi": t["doi"],
            "pair_key": t["pair"] if "pair" in t else t.get("pair_key", ""),
            "ik_a": t[ik1c] if mode == "dev" else t["ik1"],
            "ik_b": t[ik2c] if mode == "dev" else t["ik2"],
            "stratum": t["stratum"], "T_K": float(t["T_K"]),
            "x_star": float(t["x_star"]), "eps_target": center,
            "half_width": half, "half_width_tier": float(t["half_width_tier"]),
            "eps_a": e1, "eps_b": e2,
            "contrast_abs": abs(e1 - e2), "contrast_rel": abs(np.log(e1 / e2)),
            "F_x_abs": abs(float(fx)), "model_spread": spread,
            "rule_spread_x": max(xs) - min(xs), "interp_position": interp_pos,
            "in_range": bool(eps_lo <= center <= eps_hi),
            "x_star_x1mx": float(t["x_star"]) * (1.0 - float(t["x_star"])),
            "x_rec": xrec, "eps_true_at_xrec": eps_true,
            "hit": bool(abs(eps_true - center) <= half),
            "abs_dev": abs(eps_true - center),
        })
    return pd.DataFrame(rows)


def build_task_features(ctx, comp, a0_num, family_cols, phys_cols, include_fx=False,
                        include_phys=False):
    out = pd.DataFrame(index=range(len(ctx)))
    for c in ["T_K", "x_star", "eps_target", "half_width", "half_width_tier",
              "eps_a", "eps_b", "contrast_abs", "contrast_rel", "model_spread",
              "rule_spread_x", "interp_position", "in_range"]:
        out[c] = ctx[c].to_numpy(float)
    out["x_star_x1mx"] = ctx["x_star"].to_numpy(float) * (1 - ctx["x_star"].to_numpy(float))
    if include_fx:
        out["F_x_abs"] = ctx["F_x_abs"].to_numpy(float)
    A = comp.reindex(ctx["ik_a"].to_numpy()).reset_index(drop=True)
    B = comp.reindex(ctx["ik_b"].to_numpy()).reset_index(drop=True)
    if A.isna().all(axis=1).any() or B.isna().all(axis=1).any():
        raise RuntimeError("missing component for risk task features")
    for c in a0_num:
        a = A[c].to_numpy(float); b = B[c].to_numpy(float)
        out[f"a0_{c}__mean"] = (a + b) / 2.0
        out[f"a0_{c}__min"] = np.minimum(a, b)
        out[f"a0_{c}__max"] = np.maximum(a, b)
    for c in family_cols:
        out[f"{c}__max"] = np.maximum(A[c].to_numpy(float), B[c].to_numpy(float))
    hbd_a = A["HBD"].to_numpy(float); hba_a = A["HBA"].to_numpy(float)
    hbd_b = B["HBD"].to_numpy(float); hba_b = B["HBA"].to_numpy(float)
    out["hbd_hba_cross"] = hbd_a * hba_b + hbd_b * hba_a
    out["hbd_hba_cross_both"] = hbd_a * hbd_b + hba_a * hba_b
    out["hbd_sum"] = hbd_a + hbd_b
    out["hba_sum"] = hba_a + hba_b
    if include_phys:
        for c in phys_cols:
            a = A[c].to_numpy(float); b = B[c].to_numpy(float)
            out[f"phys_{c}__mean"] = (a + b) / 2.0
            out[f"phys_{c}__min"] = np.minimum(a, b)
            out[f"phys_{c}__max"] = np.maximum(a, b)
        out["both_core"] = A["core_avail"].to_numpy(float) * B["core_avail"].to_numpy(float)
        out["both_w21"] = A["w21_avail"].to_numpy(float) * B["w21_avail"].to_numpy(float)
        out["both_li_eligible"] = A["li_eligible"].to_numpy(float) * B["li_eligible"].to_numpy(float)
        for c in ["orca_sp_dipole_D", "gfn2_dipole_D", "orca_opt_dipole_D"]:
            if c in A.columns:
                out[f"{c}__product"] = A[c].to_numpy(float) * B[c].to_numpy(float)
        for c in ["orca_sp_polarizability_au", "gfn2_polarizability_au"]:
            if c in A.columns:
                out[f"{c}__product"] = A[c].to_numpy(float) * B[c].to_numpy(float)
    return out


def cluster_bootstrap_class(y, p_layer, p_base, clusters, seed):
    y = np.asarray(y, float)
    pl = np.asarray(p_layer, float); pb = np.asarray(p_base, float)
    uniq, codes = np.unique(clusters, return_inverse=True)
    G = len(uniq)
    rng = np.random.default_rng(seed)
    auc_l, auc_b, brier_l, brier_b, d_auc, d_brier = [], [], [], [], [], []
    for _ in range(N_BOOT):
        pick = rng.integers(0, G, size=G)
        mask = np.isin(codes, pick)
        yk = y[mask]
        if len(np.unique(yk)) < 2:
            continue
        pk = pl[mask]; bk = pb[mask]
        a1 = roc_auc_score(yk, pk); a0 = roc_auc_score(yk, bk)
        b1 = brier_score_loss(yk, pk); b0 = brier_score_loss(yk, bk)
        auc_l.append(a1); auc_b.append(a0); brier_l.append(b1); brier_b.append(b0)
        d_auc.append(a1 - a0); d_brier.append(b1 - b0)
    q = lambda a: (float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))) if a else (np.nan, np.nan)
    return {"auc_l_ci": q(auc_l), "auc_b_ci": q(auc_b),
            "brier_l_ci": q(brier_l), "brier_b_ci": q(brier_b),
            "d_auc_ci": q(d_auc), "d_brier_ci": q(d_brier)}


def tune_logistic(Xtr, ytr, groups_tr, base_cols, ind_cols):
    Cs = [0.01, 0.1, 1.0, 10.0]
    splits = inner_splits(groups_tr, 3)
    if not splits:
        return 0.1
    best_c, best_score = 0.1, np.inf
    for C in Cs:
        losses = []
        for itr, ite in splits:
            A, B = prep_fold(Xtr.iloc[itr], Xtr.iloc[ite], base_cols, ind_cols, scale=True)
            if len(np.unique(ytr[itr])) < 2:
                continue
            mdl = LogisticRegression(C=C, max_iter=3000, solver="lbfgs").fit(A, ytr[itr])
            losses.append(log_loss(ytr[ite], mdl.predict_proba(B)[:, 1], labels=[0, 1]))
        score = float(np.mean(losses)) if losses else np.inf
        if score < best_score:
            best_score, best_c = score, C
    return best_c


def run_design_risk(u, dev_mix, test_orig, dev_tasks, test_tasks, comp):
    dev_t = dev_tasks[dev_tasks["budget_measurements"] == 0].copy()
    test_t = test_tasks[test_tasks["budget_measurements"] == 0].copy()
    dev_ctx = task_context(dev_mix, dev_t, "dev")
    test_ctx = task_context(test_orig, test_t, "test")
    # labels for dev are computed here; test labels are taken from DESIGN-03
    d3 = pd.read_csv(D3_SCORES)
    test_ctx = test_ctx.merge(d3[["task_id", "hit", "abs_dev", "fail"]],
                              on="task_id", how="left", suffixes=("_calc", ""))
    test_verify = {
        "n_tasks_d3": int(len(d3)),
        "n_test_ctx": int(len(test_ctx)),
        "hit_agreement": float((test_ctx["hit_calc"].astype(bool)
                                == test_ctx["hit"].astype(bool)).mean()),
        "max_abs_dev_diff": float((test_ctx["abs_dev_calc"] - test_ctx["abs_dev"]).abs().max()),
    }
    test_ctx["hit"] = test_ctx["hit"].astype(bool)
    test_ctx["fail"] = (~test_ctx["hit"]).astype(int)
    dev_ctx["fail"] = (~dev_ctx["hit"]).astype(int)
    fam_cols = [c for c in u.columns if c.startswith("family__")]
    a0_cols = list(build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS,
                                       include_fx=False, include_phys=False).columns)
    a6_cols = list(build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS,
                                       include_fx=False, include_phys=True).columns)
    A0_TASK_COLS = [c for c in a0_cols if c not in ["T_K", "x_star", "eps_target", "half_width",
                                                    "half_width_tier", "eps_a", "eps_b",
                                                    "contrast_abs", "contrast_rel", "model_spread",
                                                    "rule_spread_x", "interp_position", "in_range",
                                                    "x_star_x1mx"]]
    A6_TASK_COLS = [c for c in a6_cols if c not in a0_cols]
    C_CTX = ["T_K", "x_star", "eps_target", "half_width", "half_width_tier",
             "eps_a", "eps_b", "contrast_abs", "contrast_rel", "model_spread",
             "rule_spread_x", "interp_position", "in_range", "x_star_x1mx"]
    f0_dev = build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, False)
    f0_test = build_task_features(test_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, False)
    f6_dev = build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, True)
    f6_test = build_task_features(test_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, True)
    specs = {
        "classical_Fx_only": (["F_x_abs"], False, False),
        "classical_Fx_context": (C_CTX + ["F_x_abs"], False, False),
        "A0_features": (C_CTX + A0_TASK_COLS, True, False),
        "A6_features": (C_CTX + A0_TASK_COLS + A6_TASK_COLS, True, True),
        "A0_plus_Fx": (C_CTX + ["F_x_abs"] + A0_TASK_COLS, True, False),
        "A6_plus_Fx": (C_CTX + ["F_x_abs"] + A0_TASK_COLS + A6_TASK_COLS, True, True),
    }
    y_train = dev_ctx["fail"].to_numpy(int)
    y_test = test_ctx["fail"].to_numpy(int)
    g_train = dev_ctx["group"].to_numpy()
    rows = []
    for fs, (cols, _use_a0, _use_phys) in specs.items():
        if fs == "classical_Fx_only":
            Xtr_df = dev_ctx[["F_x_abs"]].copy()
            Xte_df = test_ctx[["F_x_abs"]].copy()
        elif fs == "classical_Fx_context":
            Xtr_df = dev_ctx[C_CTX + ["F_x_abs"]].copy()
            Xte_df = test_ctx[C_CTX + ["F_x_abs"]].copy()
        elif fs in ("A0_features", "A6_features", "A0_plus_Fx", "A6_plus_Fx"):
            use_phys = fs.startswith("A6")
            fdev = build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS,
                                       include_fx=("plus_Fx" in fs), include_phys=use_phys)
            fte = build_task_features(test_ctx, comp, A0_NUM, fam_cols, A6_PHYS,
                                      include_fx=("plus_Fx" in fs), include_phys=use_phys)
            Xtr_df = fdev[cols].copy() if cols else fdev.copy()
            Xte_df = fte[cols].copy() if cols else fte.copy()
        else:
            continue
        Xall = pd.concat([Xtr_df.reset_index(drop=True), Xte_df.reset_index(drop=True)],
                         ignore_index=True)
        Xd, ind_cols = build_design(Xall, cols)
        Xtr = Xd.iloc[:len(Xtr_df)].reset_index(drop=True)
        Xte = Xd.iloc[len(Xtr_df):].reset_index(drop=True)
        # Logistic with inner grouped CV by task group
        C = tune_logistic(Xtr, y_train, g_train, cols, ind_cols)
        A, B = prep_fold(Xtr, Xte, cols, ind_cols, scale=True)
        logit = LogisticRegression(C=C, max_iter=5000, solver="lbfgs").fit(A, y_train)
        p_logit = logit.predict_proba(B)[:, 1]
        # GBM secondary
        Ar, Br = prep_fold(Xtr, Xte, cols, ind_cols, scale=False)
        gbm = GradientBoostingClassifier(n_estimators=100, max_depth=2, learning_rate=0.05,
                                         subsample=0.8, min_samples_leaf=20,
                                         random_state=stable_int(SEED, "risk", fs, "gbm"))
        gbm.fit(Ar, y_train)
        p_gbm = gbm.predict_proba(Br)[:, 1]
        # baseline A0 predictions for deltas: refit A0 with same preprocessing
        if fs == "A0_features":
            base_logit, base_gbm = p_logit, p_gbm
            base_cache = {"logit": base_logit, "gbm": base_gbm}
        elif "base_cache" not in locals():
            # build A0 feature frame for baseline
            fdev0 = build_task_features(dev_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, False)
            fte0 = build_task_features(test_ctx, comp, A0_NUM, fam_cols, A6_PHYS, False, False)
            cols0 = C_CTX + A0_TASK_COLS
            Xa = pd.concat([fdev0[cols0].reset_index(drop=True),
                            fte0[cols0].reset_index(drop=True)], ignore_index=True)
            Xd0, ind0 = build_design(Xa, cols0)
            Xtr0 = Xd0.iloc[:len(dev_ctx)].reset_index(drop=True)
            Xte0 = Xd0.iloc[len(dev_ctx):].reset_index(drop=True)
            C0 = tune_logistic(Xtr0, y_train, g_train, cols0, ind0)
            A0m, B0m = prep_fold(Xtr0, Xte0, cols0, ind0, scale=True)
            base_logit = LogisticRegression(C=C0, max_iter=5000, solver="lbfgs").fit(A0m, y_train).predict_proba(B0m)[:, 1]
            Ar0, Br0 = prep_fold(Xtr0, Xte0, cols0, ind0, scale=False)
            base_gbm = GradientBoostingClassifier(n_estimators=100, max_depth=2, learning_rate=0.05,
                                                  subsample=0.8, min_samples_leaf=20,
                                                  random_state=stable_int(SEED, "risk", "A0_features", "gbm")).fit(Ar0, y_train).predict_proba(Br0)[:, 1]
            base_cache = {"logit": base_logit, "gbm": base_gbm}
        for model, p in [("Logistic", p_logit), ("GBM", p_gbm)]:
            base = base_cache["logit" if model == "Logistic" else "gbm"]
            auc = float(roc_auc_score(y_test, p))
            brier = float(brier_score_loss(y_test, p))
            pc = np.clip(p, 1e-6, 1 - 1e-6)
            base_auc = float(roc_auc_score(y_test, base))
            base_brier = float(brier_score_loss(y_test, base))
            boot = cluster_bootstrap_class(
                y_test, p, base, test_ctx["doi"].to_numpy(),
                stable_int(SEED, "risk", fs, model, "boot"))
            rows.append({
                "task": "design_risk",
                "feature_set": fs, "model": model,
                "n_train": int(len(dev_ctx)), "n_test": int(len(test_ctx)),
                "n_train_dois": int(dev_ctx["doi"].nunique()),
                "n_test_dois": int(test_ctx["doi"].nunique()),
                "n_features": int(Xd.shape[1]),
                "train_fail_rate": float(y_train.mean()),
                "test_fail_rate": float(y_test.mean()),
                "auc": auc, "auc_ci_low": boot["auc_l_ci"][0], "auc_ci_high": boot["auc_l_ci"][1],
                "brier": brier, "brier_ci_low": boot["brier_l_ci"][0],
                "brier_ci_high": boot["brier_l_ci"][1],
                "baseline_feature_set": "A0_features",
                "baseline_auc": base_auc, "baseline_brier": base_brier,
                "delta_auc": auc - base_auc,
                "delta_auc_ci_low": boot["d_auc_ci"][0],
                "delta_auc_ci_high": boot["d_auc_ci"][1],
                "delta_brier": brier - base_brier,
                "delta_brier_ci_low": boot["d_brier_ci"][0],
                "delta_brier_ci_high": boot["d_brier_ci"][1],
                "selected_C": (C if model == "Logistic" else np.nan),
            })
    out = pd.DataFrame(rows)
    meta = {"test_label_verification": test_verify,
            "dev_hit_rate": float(dev_ctx["hit"].mean()),
            "test_hit_rate": float(test_ctx["hit"].mean()),
            "n_dev_tasks": int(len(dev_ctx)), "n_test_tasks": int(len(test_ctx))}
    return out, meta, dev_ctx, test_ctx


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("[1] building union feature table ...")
    u = build_union_table()
    global A0_COLS
    fam_cols = [c for c in u.columns if c.startswith("family__")]
    A0_COLS = A0_NUM + fam_cols
    u["A0_available"] = 1
    el, vl, e_raw, v_raw = get_labels()
    u = u.merge(el, on="inchikey", how="left").merge(vl, on="inchikey", how="left")
    # label-derived coverage counts
    lab_e = u[u["label_epsilon"].notna()]
    lab_v = u[u["label_ln_eta"].notna()]
    cov = {}
    for name, lab in [("epsilon", lab_e), ("viscosity", lab_v)]:
        d = {}
        for tag, sub in [("all_label", lab),
                         ("neutral_label", lab[lab["identity_class"] == "neutral"]),
                         ("primary_common_neutral", lab[(lab["identity_class"] == "neutral")
                                                        & (lab["A6_available"] == 1)])]:
            d[tag] = {
                "n": int(len(sub)), "core": int(sub["core_avail"].sum()),
                "w21": int(sub["w21_avail"].sum()),
                "core_and_w21": int(((sub["core_avail"] == 1) & (sub["w21_avail"] == 1)).sum()),
                "li_eligible": int(sub["li_eligible"].sum()),
                "A6_available": int(sub["A6_available"].sum()),
                "n_groups": int(sub["scaffold_group"].nunique()),
            }
        cov[name] = d
    print("[2] pure-component ablation epsilon/viscosity ...")
    eps_res, _ = run_pure_task(u, "eps", "epsilon")
    print("    epsilon done", len(eps_res), f"rows, {time.time()-t0:.1f}s")
    visc_res, _ = run_pure_task(u, "visc", "viscosity")
    print("    viscosity done", len(visc_res), f"rows, {time.time()-t0:.1f}s")
    eps_res.to_csv(OUT / "ablation_pure_epsilon.csv", index=False)
    visc_res.to_csv(OUT / "ablation_pure_viscosity.csv", index=False)
    print("[3] mixture nonideality ...")
    dev = pd.read_csv(DEV_MIX)
    test = pd.read_csv(TEST_MIX)
    dev_orig = pd.read_csv(TEST_ORIG)
    # component table needs smiles for all mixture components (union + mixtures)
    smi = smiles_map_from([u.rename(columns={"canonical_smiles": "canonical_smiles"}),
                           dev, test])
    # union smiles map and smiles for matched viscosity components
    for ik, s in zip(u["inchikey"], u["canonical_smiles"]):
        smi.setdefault(ik, s)
    for ik, s in zip(v_raw["inchikey"], v_raw["smiles"]):
        if isinstance(ik, str) and isinstance(s, str):
            smi.setdefault(ik, s)
    comp = build_component_table(u, smi)
    mix_res, mix_meta = run_mixture(u, dev, test, comp)
    mix_res["metric_units"] = "epsilon (dimensionless)"
    visc_mix_res, visc_mix_meta = run_matched_viscosity(u, comp)
    if len(visc_mix_res):
        mix_res = pd.concat([mix_res, visc_mix_res], ignore_index=True)
    mix_res.to_csv(OUT / "ablation_mixture_nonideality.csv", index=False)
    print("    mixture done", len(mix_res), f"rows, {time.time()-t0:.1f}s")
    print("[4] design risk ...")
    dev_tasks = pd.read_csv(DEV_TASKS)
    test_tasks = pd.read_csv(TEST_TASKS)
    risk_res, risk_meta, dev_ctx, test_ctx = run_design_risk(
        u, dev, dev_orig, dev_tasks, test_tasks, comp)
    risk_res.to_csv(OUT / "ablation_design_risk.csv", index=False)
    print("    risk done", len(risk_res), f"rows, {time.time()-t0:.1f}s")
    # feature table output (no target_* columns; only used raw features + metadata + labels)
    used_phys = list(dict.fromkeys(STATIC_RAW + W21_RAW + ["shift_homo_free_water_gas",
                                                           "shift_homo_li_water_gas"]))
    meta_cols = ["inchikey", "name", "canonical_smiles", "formula", "formal_charge",
                 "n_components", "identity_class", "identity_verified", "in_core239",
                 "in_w21_246", "membership", "family", "family_core", "family_w21",
                 "scaffold", "scaffold_group", "core_avail", "w21_avail",
                 "li_eligible", "li_qc_invalid", "A0_available", "A1_available",
                 "A2_available", "A3_available", "A4_available", "A5_available",
                 "A6_available", "conformer_count_available",
                 "Li_motif_count_available", "label_epsilon", "label_epsilon_T_K",
                 "label_epsilon_n_rows", "label_ln_eta", "label_ln_eta_T_K",
                 "label_ln_eta_n_rows"]
    feat_cols = meta_cols + A0_COLS + used_phys + ["donor_atoms", "rotatable_bonds",
                                                   "conformer_count", "Li_motif_count"]
    feat_cols = list(dict.fromkeys(feat_cols))
    # make sure no forbidden column is present
    forbidden = [c for c in feat_cols if c.startswith("target_")
                 or c in {"gfn2_state_legal_gas", "gfn2_ea_positive_gas",
                          "gfn2_homo_bound_gas"} or "EA_" in c or c.startswith("gfn2_EA")]
    if forbidden:
        raise RuntimeError(f"forbidden columns in feature table: {forbidden}")
    ft = u[feat_cols].copy()
    ft.to_csv(OUT / "cross_repo_feature_table.csv", index=False)
    # audit json
    def counts(df):
        return {str(k): int(v) for k, v in df.value_counts().items()}
    audit = {
        "schema": "design04.cross_repo_ablation/v1",
        "seed": SEED,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "inputs": {
            "union": {"path": str(UNION.relative_to(ROOT)), "sha256": sha256(UNION)},
            "core239": {"path": str(CORE.relative_to(ROOT)), "sha256": sha256(CORE)},
            "w21_246": {"path": str(W21.relative_to(ROOT)), "sha256": sha256(W21)},
            "dielectric_v04": {"path": str(DIEL.relative_to(ROOT)), "sha256": sha256(DIEL)},
            "viscosity_v02": {"path": str(VISC.relative_to(ROOT)), "sha256": sha256(VISC)},
        },
        "identity": {
            "union_n": int(len(u)),
            "core239_n": int(pd.read_csv(CORE).shape[0]),
            "w21_246_n": int(pd.read_csv(W21).shape[0]),
            "core_w21_overlap": int(len(set(pd.read_csv(CORE)["inchikey"])
                                         & set(pd.read_csv(W21)["inchikey"]))),
            "identity_class_union": counts(u["identity_class"]),
            "salt_or_ion_pair_union": int((u["identity_class"] == "salt_or_ion_pair").sum()),
            "neutral_complex_union": int((u["identity_class"] == "neutral_complex_disconnected").sum()),
            "li_qc": {
                "w21_donor_atoms_zero": int((pd.read_csv(W21)["donor_atoms"] == 0).sum()),
                "invalid_li_mulliken_keys": sorted(INVALID_LI_KEYS),
                "invalid_li_names": ["n-Hexane", "Ethylcyclobutane"],
                "li_eligible_union": int(u["li_eligible"].sum()),
                "li_eligible_identity_class": counts(u.loc[u["li_eligible"] == 1, "identity_class"]),
                "excluded_salt_complex_from_li": int((u["identity_class"] != "neutral").sum()),
            },
        },
        "labels": {
            "epsilon": {
                "source": "data/dielectric_v04.csv",
                "units": "dimensionless (static relative permittivity)",
                "rule": "mean of rows with 293.15 <= T_K <= 303.15 (multiple rows averaged)",
                "rows_total": int(len(e_raw)),
                "unique_keys_total": int(e_raw["inchikey"].nunique()),
                "unique_keys_in_union_total": int(
                    e_raw.loc[e_raw["inchikey"].isin(u["inchikey"]), "inchikey"].nunique()),
                "rows_window": int(len(e_raw[e_raw["T_K"].between(293.15, 303.15)])),
                "unique_keys_window": int(el.shape[0]),
                "unique_keys_window_in_union": int(el["inchikey"].isin(u["inchikey"]).sum()),
                "neutral_keys_label": int((lab_e["identity_class"] == "neutral").sum()),
                "identity_class_label": counts(lab_e["identity_class"]),
                "T_distribution_window": counts(e_raw.loc[e_raw["T_K"].between(293.15, 303.15), "T_K"].round(2)),
                "rows_outside_window": e_raw.loc[~e_raw["T_K"].between(293.15, 303.15),
                                                 ["inchikey", "name", "T_K", "dielectric"]].to_dict("records"),
                "duplicate_averaged": e_raw[e_raw.duplicated("inchikey", keep=False)][
                    ["inchikey", "name", "T_K", "dielectric"]].to_dict("records"),
            },
            "viscosity": {
                "source": "data/viscosity_v02.csv",
                "units": "Pa*s rows; molecule label ln(eta/Pa*s)",
                "rule": "value_origin=pa_s_measured, phase=Liquid, 293.15<=T_K<=303.15; "
                        "for each molecule take T closest to 298.15 K (ties -> lower T); "
                        "mean ln(eta) across rows at that T",
                "rows_total": int(len(v_raw)),
                "unique_keys_total": int(v_raw["inchikey"].nunique()),
                "unique_keys_in_union_total": int(
                    v_raw.loc[v_raw["inchikey"].isin(u["inchikey"]), "inchikey"].nunique()),
                "value_origin_counts": counts(v_raw["value_origin"]),
                "phase_counts": counts(v_raw["phase"]),
                "kinematic_excluded_rows": int((v_raw["value_origin"] == "kinematic_converted").sum()),
                "dynamic_measured_rows": int((v_raw["value_origin"] == "pa_s_measured").sum()),
                "dynamic_liquid_rows": int(((v_raw["value_origin"] == "pa_s_measured")
                                            & (v_raw["phase"] == "Liquid")).sum()),
                "rows_window_dynamic_liquid": int(len(v_raw[(v_raw["value_origin"] == "pa_s_measured")
                                                            & (v_raw["phase"] == "Liquid")
                                                            & v_raw["T_K"].between(293.15, 303.15)])),
                "unique_keys_window": int(vl.shape[0]),
                "unique_keys_window_in_union": int(vl["inchikey"].isin(u["inchikey"]).sum()),
                "neutral_keys_label": int((lab_v["identity_class"] == "neutral").sum()),
                "identity_class_label": counts(lab_v["identity_class"]),
                "T_distribution_selected": counts(vl["label_ln_eta_T_K"].round(2)),
                "selected_T_rows_per_key": counts(vl["label_ln_eta_n_rows"]),
            },
        },
        "coverage": cov,
        "feature_layers": {
            "A0": {"columns": A0_COLS, "n": int(len(A0_COLS)),
                   "description": "RDKit descriptors + formal charge + n_components + family one-hot"},
            "A1": {"columns": A1_STATIC, "n": int(len(A1_STATIC)),
                   "description": "primary static DFT = ORCA r2SCAN-3c SP (all 239 CORE239 complete); "
                                  "robustness variants: A1_GFN2, A1_ORCA_OPT, A1_B3LYP, A1_ALL"},
            "A2": {"columns": A2_COLS, "description": "dipole/polarizability GFN2 + ORCA SP/Opt; "
                                                      "GFN2 polarizability missing (26/239) imputed fold-wise with indicator"},
            "A3": {"columns": A3_COLS, "description": "W21 gas/water orbitals + environment amplitudes + water-gas shifts"},
            "A4": {"columns": A4_COLS, "description": "legal Li D_orb/D_IP gas/water; eligible neutral single donors only (n=156 W21)"},
            "A5": {"columns": A5_COLS, "description": "donor_atoms, rotatable_bonds; conformer_count/Li_motif_count "
                                                      "are 'not_available_in_repo' (all 246) and not used"},
            "A6": {"columns": A6_PHYS, "description": "A0 + A1 + A2 + A3 + A4 + A5 (coverage-aware)"},
            "A6_EXT": {"columns": A6_EXT_PHYS, "description": "A6 with A1_ALL static blocks"},
            "A7": {"description": "pair interaction features (mixture/risk tasks only): A0 pair + physical pair terms"},
            "missing_handling": "fold-wise median imputation with missing indicators; availability flags; "
                                "no target information used",
        },
        "feature_coverage_union": {
            "A0": int((u["A0_available"] == 1).sum()),
            "A1": int((u["A1_available"] == 1).sum()),
            "A2": int((u["A2_available"] == 1).sum()),
            "A3": int((u["A3_available"] == 1).sum()),
            "A4": int((u["A4_available"] == 1).sum()),
            "A5": int((u["A5_available"] == 1).sum()),
            "A6": int((u["A6_available"] == 1).sum()),
            "A1_GFN2_polarizability_missing": int(u["gfn2_polarizability_au"].isna().sum()),
            "orca_sp_missing": int(u[A1_STATIC].isna().any(axis=1).sum()),
        },
        "splits": {
            "pure_components": "5-fold GroupKFold on composite group: RDKit Murcko scaffold if "
                               "non-empty else 'acyc:<harmonised_family>'; global fold ids assigned "
                               "on neutral labelled molecules per task; layers compared on identical rows",
            "primary_common_complete_case": "neutral label & A1 & A3 & A4 & A5 all available",
            "coverage_aware": "all neutral labelled molecules with fold-wise median imputation + indicators",
            "mixture": "train dev 2278 pts / 13 DOI / 36 pairs; test independent 2788 pts / 22 DOI",
            "design_risk": "train dev budget-0 tasks (1341) / 12 DOI; test frozen independent tasks "
                           "(1737) / 21 DOI; labels: dev = budget-0 S1 Looyenga rule computed here, "
                           "test = outputs/design03/designability_scores.csv",
        },
        "evaluation": {
            "pure_models": {"primary": "Ridge (standardised, alpha inner grouped CV; target log10 eps / ln eta)",
                            "secondary": ["ElasticNet", "RandomForest"]},
            "primary_metric": "MAE (original units: epsilon dimensionless; viscosity ln(Pa*s))",
            "uncertainty": "2000-rep cluster bootstrap over held-out scaffold groups; paired sign-flip "
                           "permutation test on per-molecule absolute-error differences (5000 reps)",
            "mixture_models": {"primary": "Ridge", "secondary": ["RandomForest"]},
            "risk_models": {"primary": "LogisticRegression", "secondary": ["GradientBoostingClassifier"]},
            "risk_metric": "AUC, Brier; 2000-rep DOI-cluster bootstrap",
        },
        "mixture": {
            "dev_rule_rmse": mix_meta["rule_rmse_dev"],
            "best_classical_rule_selected_on_dev": mix_meta["best_rule"],
            "target": "log(epsilon_meas/epsilon_rule); final prediction epsilon_rule*exp(pred)",
            "viscosity_nonideality": visc_mix_meta,
        },
        "design_risk": risk_meta,
        "limitations": [
            "static DFT (A1/A2) exists only for CORE239; the epsilon label set is W21-246, so A1 coverage among labelled molecules is partial",
            "environmental/Li/conformer (A3/A4/A5) exist only for W21-246; CORE-only viscosity labels lack them",
            "conformer_count and Li_motif_count are unavailable in the handoff; the 12-molecule C_ref/C_stat table is not in the handoff",
            "primary common complete-case is much smaller than the full label sets; coverage-aware results are reported alongside",
            "salt/ion pairs and the neutral metal complex are excluded from primary neutral analyses and shown only in the all-label sensitivity",
            "Li D_orb/D_IP are ranking proxies only, not Li+ binding free energies; GFN2 vertical IP/EA and legality are not used",
            "mixture A7 physical features are missing for mixture components outside union360; coverage-aware imputation is reported and a physical-complete subset is given",
            "matched viscosity nonideality (WP04D joint_property_dataset) has no dev/test split; it is evaluated by pair-grouped 5-fold OOF CV with DOI-cluster bootstrap, and most of its components are outside union360",
            "design-risk train (dev) and test (independent) have different failure prevalence; Brier reflects this shift",
            "historical negative results (D3-G3 FAIL, D3-G5 FAIL, D3-G8 NOT_ACHIEVED, historical G2 FAIL, historical G5/G6 NOT_ACHIEVED) are unchanged",
        ],
        "timing_seconds": None,
    }
    audit["historical_negative_results_unchanged"] = [
        "D3-G3 FAIL", "D3-G5 FAIL", "D3-G8 NOT_ACHIEVED", "historical G2 FAIL",
        "historical G5/G6 NOT_ACHIEVED", "CRAFT-epsilon training overlap",
        "comprehensive risk_score AUC 0.631 (CI crosses 0.5)",
        "interval coverage uncalibrated (0.143/0.746)",
        "viscosity joint design only 7 systems / joint hit 0.095",
    ]
    audit["timing_seconds"] = round(time.time() - t0, 2)
    (OUT / "cross_repo_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print("[done] runtime", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
