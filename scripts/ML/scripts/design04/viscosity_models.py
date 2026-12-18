#!/usr/bin/env python
"""DESIGN-04 WP04D: viscosity models, H403, joint design test and report.

Run after scripts/design04/viscosity_data.py.  All randomness is seeded with
20261217 (or a deterministic SHA-256-derived child seed).  Models are fitted on
viscosity mixture systems whose DOI and pair are disjoint from all 22 dielectric
test DOIs and all 83 test pairs; pure-component viscosity endpoints used by the
mixture models are same-DOI, same-T measured endpoints (x=0, x=1), never a
pure-property model.  The dielectric excess reference for H403 is Lichtenecker
with the frozen measured phi_a.  The joint-design epsilon rule is selected on
the development mixture set only (RMSE on interior dev points).

Outputs (owned by WP04D) under outputs/design04/viscosity/:
  viscosity_model_benchmark.csv, viscosity_test_predictions.csv,
  joint_design_results.csv, h403_correlation.csv, viscosity_summary.json
plus docs/design04/VISCOSITY_DATA_AND_MODEL_REPORT.md.
"""
from __future__ import annotations

import hashlib
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.interpolate import PchipInterpolator
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from viscosity_data import load_dynamic_viscosity  # noqa: E402

warnings.filterwarnings("ignore")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import Descriptors, rdMolDescriptors  # noqa: E402

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/viscosity"
TEST = ROOT / "outputs/design04/common/test_mixture.csv"
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
PURE = ROOT / "data/viscosity_v02.csv"
DENSITY = ROOT / "data/density_v01.csv"
UNION = ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv"
JD = OUT / "joint_property_dataset.csv"
MATCHED = OUT / "matched_systems.csv"
SEED = 20261217
N_BOOT = 2000
TARGET_XS = (0.30, 0.50, 0.70)
HALF_WIDTHS = (0.5, 1.0, 2.0)
ALLOWED_X = (0.10, 0.90)
LIQUID_PHASES = {"Liquid", "Metastable liquid", "Liquid crystal of unknown type"}

MODELS = [
    "arrhenius",
    "grunberg_nissan_G0",
    "grunberg_nissan_Gglobal",
    "grunberg_nissan_GT",
    "eyring_ideal",
    "eyring_excess_global",
    "physics_hbd_contrast",
    "ridge",
    "random_forest",
    "gradient_boosting",
]

TRAIN_MODELS = ["arrhenius", "grunberg_nissan_G0", "grunberg_nissan_Gglobal",
                "grunberg_nissan_GT", "eyring_ideal", "eyring_excess_global",
                "physics_hbd_contrast"]

FEATURE_COLS = [
    "x_a", "T", "invT", "x1mx", "log_eta_a", "log_eta_b", "log_eta_base",
    "log_eta_contrast", "hbd_a", "hbd_b", "hbd_sum", "hbd_cross", "hbd_both",
    "tpsa_a", "tpsa_b", "tpsa_diff", "tpsa_sum", "molwt_a", "molwt_b",
    "mw_contrast", "rot_a", "rot_b", "ring_a", "ring_b", "frac_csp3_a",
    "frac_csp3_b", "V_a", "V_b", "V_ratio", "logV_a", "logV_b",
]


# --------------------------------------------------------------------------
# deterministic helpers
# --------------------------------------------------------------------------
def child_seed(label: str) -> int:
    h = hashlib.sha256(f"{SEED}:{label}".encode("utf-8")).hexdigest()
    return int(h[:8], 16)


def jdump(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(type(obj))


def finite_or_none(v):
    try:
        v = float(v)
    except Exception:
        return None
    return v if np.isfinite(v) else None


def bootstrap_mean_ci(df: pd.DataFrame, col: str, cluster: str = "doi",
                      n_boot: int = N_BOOT, label: str = ""):
    """Cluster bootstrap 95% CI of a row mean (fast cluster-sum formulation)."""
    if len(df) == 0:
        return {"estimate": np.nan, "ci95": [np.nan, np.nan], "n_clusters": 0, "n_obs": 0}
    g = df.groupby(cluster)[col]
    sums = g.sum()
    counts = g.size()
    vals = sums.to_numpy(float)
    cnts = counts.to_numpy(float)
    n = len(vals)
    rng = np.random.default_rng(child_seed(label if label else col))
    idx = rng.integers(0, n, size=(n_boot, n))
    bmean = vals[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    est = float(df[col].mean())
    return {"estimate": est, "ci95": [float(np.quantile(bmean, 0.025)),
                                      float(np.quantile(bmean, 0.975))],
            "n_clusters": int(n), "n_obs": int(len(df))}


# --------------------------------------------------------------------------
# descriptors / density / features
# --------------------------------------------------------------------------
def load_smiles_map(test: pd.DataFrame) -> dict:
    mp = {}
    for path, ikcol, scol in [
        (UNION, "inchikey", "canonical_smiles"),
        (PURE, "inchikey", "smiles"),
        (DENSITY, "inchikey", "smiles"),
    ]:
        d = pd.read_csv(path, low_memory=False)
        if ikcol not in d.columns or scol not in d.columns:
            continue
        for ik, s in zip(d[ikcol], d[scol]):
            if isinstance(s, str) and s and ik not in mp:
                mp[ik] = s
    for ik, s in zip(test["ik_a"], test["smiles_a"]):
        if isinstance(s, str) and s:
            mp.setdefault(ik, s)
    for ik, s in zip(test["ik_b"], test["smiles_b"]):
        if isinstance(s, str) and s:
            mp.setdefault(ik, s)
    return mp


def compute_descriptors(iks, smiles_map: dict) -> pd.DataFrame:
    rows = []
    for ik in sorted(set(iks)):
        smi = smiles_map.get(ik)
        rec = {"inchikey": ik, "smiles": smi}
        if isinstance(smi, str):
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                rec.update({
                    "hbd": float(rdMolDescriptors.CalcNumHBD(mol)),
                    "hba": float(rdMolDescriptors.CalcNumHBA(mol)),
                    "tpsa": float(rdMolDescriptors.CalcTPSA(mol)),
                    "molwt": float(Descriptors.MolWt(mol)),
                    "rot": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
                    "rings": float(rdMolDescriptors.CalcNumRings(mol)),
                    "frac_csp3": float(rdMolDescriptors.CalcFractionCSP3(mol)),
                    "heavy": float(mol.GetNumHeavyAtoms()),
                })
        rows.append(rec)
    d = pd.DataFrame(rows)
    for c in ["hbd", "hba", "tpsa", "molwt", "rot", "rings", "frac_csp3", "heavy"]:
        if c not in d:
            d[c] = np.nan
    return d.set_index("inchikey")


def build_density_index():
    d = pd.read_csv(DENSITY, low_memory=False)
    d = d[d["phase"].isin(LIQUID_PHASES)].copy()
    d = d.groupby(["inchikey", "T_K"], as_index=False)["density_kg_m3"].median()
    idx = {}
    for ik, g in d.groupby("inchikey"):
        g = g.sort_values("T_K")
        idx[ik] = (g["T_K"].to_numpy(float), g["density_kg_m3"].to_numpy(float))
    return idx


class DensityLookup:
    def __init__(self, index):
        self.index = index
        self.cache = {}

    def density(self, ik: str, T: float):
        key = (ik, round(float(T), 6))
        if key in self.cache:
            return self.cache[key]
        if ik not in self.index:
            self.cache[key] = np.nan
            return np.nan
        Ts, Rs = self.index[ik]
        if len(Ts) == 0:
            self.cache[key] = np.nan
            return np.nan
        near = np.abs(Ts - T)
        if near.min() <= 0.05:
            val = float(np.median(Rs[near <= 0.05]))
        else:
            lo = np.where(Ts <= T)[0]
            hi = np.where(Ts >= T)[0]
            if len(lo) and len(hi):
                i0, i1 = lo[-1], hi[0]
                if Ts[i1] - Ts[i0] <= 20.0 and Ts[i1] != Ts[i0]:
                    w = (T - Ts[i0]) / (Ts[i1] - Ts[i0])
                    val = float(Rs[i0] + w * (Rs[i1] - Rs[i0]))
                else:
                    val = np.nan
            elif near.min() <= 2.0:
                val = float(Rs[np.argmin(near)])
            else:
                val = np.nan
        self.cache[key] = val
        return val

    def molar_volume(self, ik: str, T: float, molwt: float):
        rho = self.density(ik, T)
        if not np.isfinite(rho) or not np.isfinite(molwt) or rho <= 0:
            return np.nan
        return float(molwt * 1000.0 / rho)  # cm3/mol


def add_descriptors(df: pd.DataFrame, desc: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    for comp in ("a", "b"):
        ikcol = f"ik_{comp}"
        for c in ["hbd", "hba", "tpsa", "molwt", "rot", "rings", "frac_csp3", "heavy"]:
            df[f"{c}_{comp}"] = df[ikcol].map(desc[c])
        df[f"ring_{comp}"] = df[f"rings_{comp}"]
    return df


def add_pair_features(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    x = df["x_a"].to_numpy(float)
    df["invT"] = 1000.0 / df["T"]
    df["x1mx"] = x * (1.0 - x)
    df["log_eta_a"] = np.log(df["eta_a"].to_numpy(float))
    df["log_eta_b"] = np.log(df["eta_b"].to_numpy(float))
    df["log_eta_base"] = x * df["log_eta_a"] + (1.0 - x) * df["log_eta_b"]
    df["log_eta_contrast"] = np.abs(df["log_eta_a"] - df["log_eta_b"])
    df["hbd_sum"] = df["hbd_a"] + df["hbd_b"]
    df["hbd_cross"] = ((df["hbd_a"] > 0) ^ (df["hbd_b"] > 0)).astype(float)
    df["hbd_both"] = ((df["hbd_a"] > 0) & (df["hbd_b"] > 0)).astype(float)
    df["tpsa_diff"] = np.abs(df["tpsa_a"] - df["tpsa_b"])
    df["tpsa_sum"] = df["tpsa_a"] + df["tpsa_b"]
    df["mw_contrast"] = np.abs(df["molwt_a"] - df["molwt_b"])
    df["V_ratio"] = df["V_a"] / df["V_b"]
    df["logV_a"] = np.log(df["V_a"])
    df["logV_b"] = np.log(df["V_b"])
    return df


def all_features_finite(df: pd.DataFrame) -> pd.Series:
    return np.isfinite(df[FEATURE_COLS].to_numpy(float)).all(axis=1)


# --------------------------------------------------------------------------
# training / evaluation frames
# --------------------------------------------------------------------------
def build_training_frame(dyn: pd.DataFrame, test: pd.DataFrame, desc: pd.DataFrame,
                         dens: DensityLookup):
    test_dois = set(test["doi"].unique())
    test_pairs = set(test["pair_key"].unique())
    tr = dyn[~dyn["doi"].isin(test_dois) & ~dyn["pair_key"].isin(test_pairs)].copy()
    ep = tr.groupby(["doi", "pair_key", "T"]).apply(
        lambda g: pd.Series({
            "eta_a": g.loc[np.isclose(g["x_a"], 1.0, atol=1e-6), "viscosity_Pa_s"].median(),
            "eta_b": g.loc[np.isclose(g["x_a"], 0.0, atol=1e-6), "viscosity_Pa_s"].median(),
        })
    ).reset_index()
    ep = ep[ep["eta_a"].notna() & ep["eta_b"].notna()]
    tr = tr.merge(ep, on=["doi", "pair_key", "T"], how="inner")
    tr["system_key"] = tr["doi"] + "|" + tr["pair_key"] + "|" + tr["T"].astype(str)
    tr = add_descriptors(tr, desc)
    # molar volumes from the pure density dataset
    cache = {}
    Va, Vb = [], []
    for ik, T, mw in zip(tr["ik_a"], tr["T"], tr["molwt_a"]):
        k = (ik, round(float(T), 6))
        if k not in cache:
            cache[k] = dens.molar_volume(ik, float(T), float(mw))
        Va.append(cache[k])
    for ik, T, mw in zip(tr["ik_b"], tr["T"], tr["molwt_b"]):
        k = (ik, round(float(T), 6))
        if k not in cache:
            cache[k] = dens.molar_volume(ik, float(T), float(mw))
        Vb.append(cache[k])
    tr["V_a"] = Va
    tr["V_b"] = Vb
    tr["stratum"] = np.where(tr["ik_a"].eq("XLYOFNOQVPJJNP-UHFFFAOYSA-N") |
                             tr["ik_b"].eq("XLYOFNOQVPJJNP-UHFFFAOYSA-N"), "water",
                             np.where((tr["hbd_a"].fillna(0) + tr["hbd_b"].fillna(0)) > 0,
                                      "protic", "aprotic"))
    tr = add_pair_features(tr)
    tr = tr[all_features_finite(tr)].copy()
    tr["log_eta"] = np.log(tr["viscosity_Pa_s"].to_numpy(float))
    return tr, ep


def build_eval_frame(test: pd.DataFrame, jd: pd.DataFrame, desc: pd.DataFrame,
                     dens: DensityLookup, ep: pd.DataFrame):
    # system-level pure densities from the frozen test set (for epsilon phi and fallback V)
    tm = test.copy()
    Vm1 = tm["mw1"] * 1000.0 / tm["rho1"]
    Vm2 = tm["mw2"] * 1000.0 / tm["rho2"]
    swap = tm["ik1"].to_numpy() > tm["ik2"].to_numpy()
    tm["Vm_a_test"] = np.where(swap, Vm2, Vm1)
    tm["Vm_b_test"] = np.where(swap, Vm1, Vm2)
    tm = tm[["doi", "pair_key", "T", "x_a", "Vm_a_test", "Vm_b_test"]].copy()
    tm["T"] = tm["T"].astype(float)
    tm["x_a"] = tm["x_a"].astype(float)
    ev = jd[jd["tier"].isin(["A", "B", "C"]) & jd["viscosity_Pa_s"].notna()].copy()
    ev = ev.rename(columns={"eta_a_pure_Pa_s": "eta_a", "eta_b_pure_Pa_s": "eta_b",
                            "viscosity_Pa_s": "eta"})
    ev = ev[ev["eta_a"].notna() & ev["eta_b"].notna()].copy()
    ev["ik_a"] = ev["pair_key"].str.split("|").str[0]
    ev["ik_b"] = ev["pair_key"].str.split("|").str[1]
    ev = add_descriptors(ev, desc)
    cache = {}
    Va, Vb = [], []
    for ik, T, mw in zip(ev["ik_a"], ev["T"], ev["molwt_a"]):
        k = (ik, round(float(T), 6))
        if k not in cache:
            cache[k] = dens.molar_volume(ik, float(T), float(mw))
        Va.append(cache[k])
    for ik, T, mw in zip(ev["ik_b"], ev["T"], ev["molwt_b"]):
        k = (ik, round(float(T), 6))
        if k not in cache:
            cache[k] = dens.molar_volume(ik, float(T), float(mw))
        Vb.append(cache[k])
    ev["V_a"] = Va
    ev["V_b"] = Vb
    # fallback to test-set pure densities for any missing pure-density lookup
    ev = ev.merge(tm, on=["doi", "pair_key", "T", "x_a"], how="left")
    for comp in ("a", "b"):
        col = f"V_{comp}"
        fb = ev[f"Vm_{comp}_test"]
        ev[col] = ev[col].where(ev[col].notna(), fb)
    ev = ev.drop(columns=["Vm_a_test", "Vm_b_test"])
    ev = add_pair_features(ev)
    ev = ev[all_features_finite(ev)].copy()
    ev["log_eta"] = np.log(ev["eta"].to_numpy(float))
    ev = ev.merge(ep[["doi", "pair_key", "T", "eta_a", "eta_b"]].rename(
        columns={"eta_a": "eta_a_ref", "eta_b": "eta_b_ref"}),
        on=["doi", "pair_key", "T"], how="left")
    return ev


# --------------------------------------------------------------------------
# physics/global models
# --------------------------------------------------------------------------
def _baseline(df):
    x = df["x_a"].to_numpy(float)
    return x * np.log(df["eta_a"].to_numpy(float)) + (1 - x) * np.log(df["eta_b"].to_numpy(float))


def _eyring_ln(df):
    x = df["x_a"].to_numpy(float)
    Va = df["V_a"].to_numpy(float)
    Vb = df["V_b"].to_numpy(float)
    return (_baseline(df) + x * np.log(Va) + (1 - x) * np.log(Vb)
            - np.log(x * Va + (1 - x) * Vb))


def _sys_weights(df):
    # each (doi,pair,T) system equal weight across its interior points
    w = np.ones(len(df), float)
    sys = df["system_key"].to_numpy()
    _u, inv, cnt = np.unique(sys, return_inverse=True, return_counts=True)
    return w / cnt[inv]


def _wls(A, y, w):
    sw = np.sqrt(w)
    coef, *_ = np.linalg.lstsq(A * sw[:, None], y * sw, rcond=None)
    return coef


def _phys_design(df, kind):
    x = df["x_a"].to_numpy(float)
    w = x * (1 - x)
    hcross = ((df["hbd_a"].to_numpy(float) > 0) ^ (df["hbd_b"].to_numpy(float) > 0)).astype(float)
    hboth = ((df["hbd_a"].to_numpy(float) > 0) & (df["hbd_b"].to_numpy(float) > 0)).astype(float)
    contrast = np.abs(np.log(df["eta_a"].to_numpy(float)) - np.log(df["eta_b"].to_numpy(float)))
    ts = (df["T"].to_numpy(float) - 298.15) / 100.0
    if kind == "GNglobal":
        return w[:, None]
    if kind == "GNGT":
        return np.column_stack([w, w * ts])
    if kind == "physics":
        return np.column_stack([w, w * hcross, w * hboth, w * contrast, w * ts])
    if kind == "eyring":
        return w[:, None]
    raise ValueError(kind)


def fit_physics(train_df: pd.DataFrame):
    df = train_df[(train_df["x_a"] > 1e-9) & (train_df["x_a"] < 1 - 1e-9)].copy()
    sw = _sys_weights(df)
    base = _baseline(df)
    res = df["log_eta"].to_numpy(float) - base
    w = df["x_a"].to_numpy(float) * (1 - df["x_a"].to_numpy(float))
    G = _wls(_phys_design(df, "GNglobal"), res, sw)
    GT = _wls(_phys_design(df, "GNGT"), res, sw)
    ey_res = df["log_eta"].to_numpy(float) - _eyring_ln(df)
    gE = _wls(_phys_design(df, "eyring"), ey_res, sw)
    theta = _wls(_phys_design(df, "physics"), res, sw)
    # per-pair Grunberg-Nissan G on training pairs (identifiability diagnostic)
    pair_rows = []
    for pair, g in df.groupby("pair_key"):
        ww = g["x_a"].to_numpy(float) * (1 - g["x_a"].to_numpy(float))
        rr = g["log_eta"].to_numpy(float) - _baseline(g)
        if len(g) >= 3 and np.sum(ww ** 2) > 0:
            pair_rows.append((pair, float(np.sum(ww * rr) / np.sum(ww ** 2)), int(len(g))))
    pair_g = pd.DataFrame(pair_rows, columns=["pair_key", "G_pair", "n_points"])
    return {
        "G_global": float(G[0]),
        "GN_GT_coef": [float(v) for v in GT],
        "eyring_gE": float(gE[0]),
        "physics_theta": [float(v) for v in theta],
        "physics_theta_names": ["w", "w*hbd_cross", "w*hbd_both", "w*log_eta_contrast", "w*Tscaled"],
        "pair_G": pair_g,
    }


def predict_physics(params: dict, df: pd.DataFrame):
    x = df["x_a"].to_numpy(float)
    w = x * (1 - x)
    base = _baseline(df)
    out = {}
    out["arrhenius"] = np.exp(base)
    out["grunberg_nissan_G0"] = np.exp(base)
    out["grunberg_nissan_Gglobal"] = np.exp(base + params["G_global"] * w)
    g0, g1 = params["GN_GT_coef"]
    ts = (df["T"].to_numpy(float) - 298.15) / 100.0
    out["grunberg_nissan_GT"] = np.exp(base + (g0 + g1 * ts) * w)
    ey = _eyring_ln(df)
    out["eyring_ideal"] = np.exp(ey)
    out["eyring_excess_global"] = np.exp(ey + params["eyring_gE"] * w)
    theta = params["physics_theta"]
    hcross = ((df["hbd_a"].to_numpy(float) > 0) ^ (df["hbd_b"].to_numpy(float) > 0)).astype(float)
    hboth = ((df["hbd_a"].to_numpy(float) > 0) & (df["hbd_b"].to_numpy(float) > 0)).astype(float)
    contrast = np.abs(np.log(df["eta_a"].to_numpy(float)) - np.log(df["eta_b"].to_numpy(float)))
    exc = w * (theta[0] + theta[1] * hcross + theta[2] * hboth + theta[3] * contrast + theta[4] * ts)
    out["physics_hbd_contrast"] = np.exp(base + exc)
    return out


# --------------------------------------------------------------------------
# empirical ML models
# --------------------------------------------------------------------------
def _cv_folds(df):
    return list(GroupKFold(n_splits=3).split(df, groups=df["pair_key"]))


def _score_interior(df, pred):
    m = (df["x_a"].to_numpy(float) > 0.05) & (df["x_a"].to_numpy(float) < 0.95)
    return float(np.mean(np.abs(np.log(pred[m]) - df["log_eta"].to_numpy(float)[m])))


def fit_ridge_cv(train_df, folds):
    X = train_df[FEATURE_COLS].to_numpy(float)
    y = train_df["log_eta"].to_numpy(float)
    best = None
    for alpha in (0.1, 1.0, 10.0, 100.0):
        oof = np.zeros(len(train_df))
        for tr_i, te_i in folds:
            model = make_pipeline(StandardScaler(), Ridge(alpha=alpha))
            model.fit(X[tr_i], y[tr_i])
            oof[te_i] = model.predict(X[te_i])
        s = _score_interior(train_df, np.exp(oof))
        if best is None or s < best["score"]:
            best = {"params": {"alpha": alpha}, "score": s, "oof": oof}
    model = make_pipeline(StandardScaler(), Ridge(alpha=best["params"]["alpha"]))
    model.fit(X, y)
    return model, best


def fit_rf_cv(train_df, folds):
    X = train_df[FEATURE_COLS].to_numpy(float)
    y = train_df["log_eta"].to_numpy(float)
    best = None
    combos = [(14, 2), (22, 2)]
    for depth, leaf in combos:
        oof = np.zeros(len(train_df))
        for tr_i, te_i in folds:
            model = RandomForestRegressor(
                n_estimators=120, max_depth=depth, min_samples_leaf=leaf,
                n_jobs=-1, random_state=SEED, max_features=1.0,
            )
            model.fit(X[tr_i], y[tr_i])
            oof[te_i] = model.predict(X[te_i])
        s = _score_interior(train_df, np.exp(oof))
        if best is None or s < best["score"]:
            best = {"params": {"max_depth": depth, "min_samples_leaf": leaf,
                               "n_estimators": 120}, "score": s, "oof": oof}
    p = best["params"]
    model = RandomForestRegressor(
        n_estimators=p["n_estimators"], max_depth=p["max_depth"],
        min_samples_leaf=p["min_samples_leaf"], n_jobs=-1, random_state=SEED,
        max_features=1.0,
    )
    model.fit(X, y)
    return model, best


def fit_gbr_cv(train_df, folds):
    X = train_df[FEATURE_COLS].to_numpy(float)
    y = train_df["log_eta"].to_numpy(float)
    best = None
    combos = [(200, 0.06), (400, 0.06)]
    for max_iter, lr in combos:
        oof = np.zeros(len(train_df))
        for tr_i, te_i in folds:
            model = HistGradientBoostingRegressor(
                max_iter=max_iter, learning_rate=lr, max_leaf_nodes=31,
                l2_regularization=1.0, random_state=SEED, early_stopping=False,
            )
            model.fit(X[tr_i], y[tr_i])
            oof[te_i] = model.predict(X[te_i])
        s = _score_interior(train_df, np.exp(oof))
        if best is None or s < best["score"]:
            best = {"params": {"max_iter": max_iter, "learning_rate": lr,
                               "max_leaf_nodes": 31}, "score": s, "oof": oof}
    p = best["params"]
    model = HistGradientBoostingRegressor(
        max_iter=p["max_iter"], learning_rate=p["learning_rate"],
        max_leaf_nodes=p["max_leaf_nodes"], l2_regularization=1.0,
        random_state=SEED, early_stopping=False,
    )
    model.fit(X, y)
    return model, best


def predict_ml(models: dict, df: pd.DataFrame):
    X = df[FEATURE_COLS].to_numpy(float)
    out = {}
    out["ridge"] = np.exp(models["ridge"].predict(X))
    out["random_forest"] = np.exp(models["random_forest"].predict(X))
    out["gradient_boosting"] = np.exp(models["gradient_boosting"].predict(X))
    return out


# --------------------------------------------------------------------------
# benchmark helpers
# --------------------------------------------------------------------------
def metric_rows(pred_df: pd.DataFrame, eval_set: str, tiers: list, model_list: list,
                notes_map: dict | None = None):
    rows = []
    for model in model_list:
        pm = pred_df[pred_df["model"] == model]
        for tier in tiers:
            if tier == "A+B":
                base = pm[pm["tier"].isin(["A", "B"])]
            else:
                base = pm[pm["tier"] == tier]
            if len(base) == 0:
                continue
            for subset in ("all", "interior"):
                b = base
                if subset == "interior":
                    b = b[(b["x_a"] > 0.05) & (b["x_a"] < 0.95)]
                if len(b) == 0:
                    continue
                for stratum in ("all", "protic", "aprotic", "water"):
                    s = b if stratum == "all" else b[b["stratum"] == stratum]
                    if len(s) == 0:
                        continue
                    s = s.copy()
                    s["abs_log_error"] = np.abs(s["log_error"])
                    s["rel_abs_error"] = np.abs(s["viscosity_pred_Pa_s"] - s["viscosity_true_Pa_s"]) / s["viscosity_true_Pa_s"]
                    s["sq_log_error"] = s["log_error"] ** 2
                    lab = f"{eval_set}|{tier}|{subset}|{stratum}|{model}"
                    b1 = bootstrap_mean_ci(s, "abs_log_error", "doi", label=lab + "|mae")
                    b2 = bootstrap_mean_ci(s, "rel_abs_error", "doi", label=lab + "|rel")
                    rows.append({
                        "eval_set": eval_set, "tier": tier, "subset": subset,
                        "stratum": stratum, "model": model,
                        "n_points": int(len(s)), "n_systems": int(s["system_key"].nunique()),
                        "n_pairs": int(s["pair_key"].nunique()), "n_dois": int(s["doi"].nunique()),
                        "log_mae": b1["estimate"],
                        "log_mae_ci95_low": b1["ci95"][0], "log_mae_ci95_high": b1["ci95"][1],
                        "log_rmse": float(np.sqrt(s["sq_log_error"].mean())),
                        "rel_mae": b2["estimate"],
                        "rel_mae_ci95_low": b2["ci95"][0], "rel_mae_ci95_high": b2["ci95"][1],
                        "bias_log": float(s["log_error"].mean()),
                        "n_clusters_doi": b1["n_clusters"], "n_bootstrap": N_BOOT,
                        "cluster_unit": "doi",
                        "notes": (notes_map or {}).get((tier, subset), ""),
                    })
    return rows


# --------------------------------------------------------------------------
# H403
# --------------------------------------------------------------------------
def partial_corr_stat(g: pd.DataFrame):
    x = g["dielectric_excess"].to_numpy(float)
    y = g["viscosity_excess"].to_numpy(float)
    dummies = pd.get_dummies(g["stratum"], drop_first=True).astype(float)
    A = np.column_stack([np.ones(len(g)), dummies.to_numpy(float)]) if dummies.shape[1] else np.ones((len(g), 1))
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    if np.std(rx) < 1e-14 or np.std(ry) < 1e-14:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def partial_spearman_stat(g: pd.DataFrame):
    x = g["dielectric_excess"].to_numpy(float)
    y = g["viscosity_excess"].to_numpy(float)
    xr = stats.rankdata(x)
    yr = stats.rankdata(y)
    dummies = pd.get_dummies(g["stratum"], drop_first=True).astype(float)
    A = np.column_stack([np.ones(len(g)), dummies.to_numpy(float)]) if dummies.shape[1] else np.ones((len(g), 1))
    rx = xr - A @ np.linalg.lstsq(A, xr, rcond=None)[0]
    ry = yr - A @ np.linalg.lstsq(A, yr, rcond=None)[0]
    if np.std(rx) < 1e-14 or np.std(ry) < 1e-14:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def corr_stat(g: pd.DataFrame, method: str, adjust: str):
    if adjust == "partial_stratum":
        return partial_corr_stat(g) if method == "pearson" else partial_spearman_stat(g)
    if len(g) < 3 or g["dielectric_excess"].nunique() < 2 or g["viscosity_excess"].nunique() < 2:
        return np.nan
    if method == "pearson":
        return float(stats.pearsonr(g["dielectric_excess"], g["viscosity_excess"])[0])
    return float(stats.spearmanr(g["dielectric_excess"], g["viscosity_excess"])[0])


def boot_corr(g: pd.DataFrame, stat_fn, n_boot=N_BOOT, label=""):
    clusters = sorted(g["doi"].unique())
    if len(clusters) < 2:
        return [np.nan, np.nan]
    rng = np.random.default_rng(child_seed(label))
    vals = []
    for _ in range(n_boot):
        pick = rng.choice(clusters, size=len(clusters), replace=True)
        gg = pd.concat([g[g["doi"] == c] for c in pick], ignore_index=True)
        try:
            vals.append(stat_fn(gg))
        except Exception:
            vals.append(np.nan)
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 10:
        return [np.nan, np.nan]
    return [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))]


def p_value_for(g: pd.DataFrame, method: str, adjust: str):
    if len(g) < 4:
        return np.nan
    if adjust == "partial_stratum":
        # partial correlation t-test, df = n - 2 - (#strata - 1)
        r = corr_stat(g, method, adjust)
        if not np.isfinite(r):
            return np.nan
        k = max(g["stratum"].nunique() - 1, 0)
        df = len(g) - 2 - k
        if df <= 0:
            return np.nan
        if abs(r) >= 1:
            return 0.0
        t = r * np.sqrt(df / (1 - r * r))
        return float(2 * stats.t.sf(abs(t), df))
    if method == "pearson":
        return float(stats.pearsonr(g["dielectric_excess"], g["viscosity_excess"])[1])
    return float(stats.spearmanr(g["dielectric_excess"], g["viscosity_excess"])[1])


# --------------------------------------------------------------------------
# epsilon rules and joint design
# --------------------------------------------------------------------------
def mix_rules(x, phi, e1, e2):
    x = np.asarray(x, float)
    phi = np.asarray(phi, float)
    e1 = np.asarray(e1, float)
    e2 = np.asarray(e2, float)
    out = {}
    out["mole_linear"] = x * e1 + (1 - x) * e2
    out["vol_linear"] = phi * e1 + (1 - phi) * e2
    out["lichtenecker"] = np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
    out["looyenga"] = (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
    cm1 = (e1 - 1) / (e1 + 2)
    cm2 = (e2 - 1) / (e2 + 2)
    cm = phi * cm1 + (1 - phi) * cm2
    out["cm"] = (1 + 2 * cm) / (1 - cm)
    out["jouyban"] = np.exp(x * np.log(e1) + (1 - x) * np.log(e2))
    return out


def select_dev_epsilon_rule():
    d = pd.read_csv(DEV)
    em = d["epsilon_meas"].to_numpy(float)
    r = mix_rules(d["x1"], d["phi1"], d["epsilon_1_pure"], d["epsilon_2_pure"])
    mask = (d["x1"] > 0.05) & (d["x1"] < 0.95)
    rmse = {}
    for k, v in r.items():
        rmse[k] = float(np.sqrt(np.mean((v[mask] - em[mask]) ** 2)))
    best = min(rmse, key=rmse.get)
    return best, rmse


def _task_grid_predictions(system, tsub, curve_v, desc, dens, test_meta,
                           eps_rule, physics_params, ml_models):
    key = system["system_key"]
    doi = system["doi"]
    pair = system["pair_key"]
    T = float(system["T"])
    xg = np.linspace(ALLOWED_X[0], ALLOWED_X[1], 401)
    # dielectric measured curve and pure endpoints
    tsub = tsub.sort_values("x_a")
    eps_pchip = PchipInterpolator(tsub["x_a"].to_numpy(float),
                                  tsub["epsilon_meas"].to_numpy(float))
    eps_a = float(tsub["eps_a"].iloc[0])
    eps_b = float(tsub["eps_b"].iloc[0])
    # test-set pure molar volumes for the epsilon phi grid
    Vma = float(test_meta["Vm_a_test"]); Vmb = float(test_meta["Vm_b_test"])
    phi_g = xg * Vma / (xg * Vma + (1 - xg) * Vmb)
    eps_pred = mix_rules(xg, phi_g, eps_a, eps_b)[eps_rule]
    # viscosity curve from same DOI (A/B tiers)
    eta_a = float(curve_v.loc[np.isclose(curve_v["x_a"], 1.0, atol=1e-6), "viscosity_Pa_s"].median())
    eta_b = float(curve_v.loc[np.isclose(curve_v["x_a"], 0.0, atol=1e-6), "viscosity_Pa_s"].median())
    vx = curve_v["x_a"].to_numpy(float)
    vy = np.log(curve_v["viscosity_Pa_s"].to_numpy(float))
    eta_pchip = lambda x: float(np.exp(PchipInterpolator(vx, vy)(x)))
    # features on grid
    ik_a, ik_b = pair.split("|")
    base = pd.DataFrame({"x_a": xg, "T": T, "eta_a": eta_a, "eta_b": eta_b,
                         "ik_a": ik_a, "ik_b": ik_b, "system_key": key})
    base = add_descriptors(base, desc)
    Va = dens.molar_volume(ik_a, T, float(desc.loc[ik_a, "molwt"]))
    Vb = dens.molar_volume(ik_b, T, float(desc.loc[ik_b, "molwt"]))
    base["V_a"] = Va
    base["V_b"] = Vb
    base = add_pair_features(base)
    pred = {}
    pred.update(predict_physics(physics_params, base))
    pred.update(predict_ml(ml_models, base))
    return {"xg": xg, "eps_pred": eps_pred, "eps_pchip": eps_pchip,
            "eta_pchip": eta_pchip, "eta_pred": pred, "T": T, "doi": doi,
            "pair": pair, "eps_a": eps_a, "eps_b": eps_b}


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    test = pd.read_csv(TEST).copy()
    test["T"] = test["T"].astype(float)
    test["x_a"] = test["x_a"].astype(float)
    jd = pd.read_csv(JD)
    matched = pd.read_csv(MATCHED)
    dyn, audit, kin = load_dynamic_viscosity()
    dyn["T"] = dyn["T"].astype(float)

    # ---------------- pure viscosity audit ----------------
    pure = pd.read_csv(PURE, low_memory=False)
    union = pd.read_csv(UNION)
    union_iks = set(union["inchikey"].astype(str))
    pure_iks = set(pure["inchikey"].astype(str))
    pure_liq = pure[pure["phase"].isin(LIQUID_PHASES)]
    pure_audit = {
        "rows": int(len(pure)), "molecules": int(pure["inchikey"].nunique()),
        "union_molecules": int(len(union_iks)),
        "union_molecules_with_any_pure_row": int(len(pure_iks & union_iks)),
        "union_molecules_with_liquid_row": int(len(set(pure_liq["inchikey"]) & union_iks)),
        "property_name_counts": {str(k): int(v) for k, v in pure["property_name"].value_counts().items()},
        "value_origin_counts": {str(k): int(v) for k, v in pure["value_origin"].value_counts().items()},
        "property_unit_raw_counts": {str(k): int(v) for k, v in pure["property_unit_raw"].value_counts().items()},
        "phase_counts": {str(k): int(v) for k, v in pure["phase"].value_counts().items()},
        "T_min_K": float(pure["T_K"].min()), "T_max_K": float(pure["T_K"].max()),
        "liquid_rows": int(len(pure_liq)),
        "kinematic_converted_rows": int((pure["value_origin"] == "kinematic_converted").sum()),
        "kinematic_converted_density_provenance_complete": int(
            (pure.loc[pure["value_origin"] == "kinematic_converted",
                      ["density_kg_m3_used", "density_T_K_used", "density_source_doi"]].notna().all(axis=1)).sum()
        ),
    }
    union_sub = pure[pure["inchikey"].isin(union_iks)]
    pure_audit["union_T_min_K"] = float(union_sub["T_K"].min())
    pure_audit["union_T_max_K"] = float(union_sub["T_K"].max())
    pure_audit["union_T_median_K"] = float(union_sub["T_K"].median())

    # ---------------- descriptors/training/eval ----------------
    smiles_map = load_smiles_map(test)
    all_iks = set(dyn["ik_a"]) | set(dyn["ik_b"]) | set(test["ik_a"]) | set(test["ik_b"])
    desc = compute_descriptors(all_iks, smiles_map)
    dens_idx = build_density_index()
    dens = DensityLookup(dens_idx)
    train, ep = build_training_frame(dyn, test, desc, dens)
    ev = build_eval_frame(test, jd, desc, dens, ep)
    folds = _cv_folds(train)

    # ---------------- fit physics/global and broad CV OOF ----------------
    physics_params = fit_physics(train)
    # final predictions on eval
    ev_phys = predict_physics(physics_params, ev)
    # grouped CV OOF for physics/global models
    cv_oof = {m: np.zeros(len(train)) for m in TRAIN_MODELS}
    for tr_i, te_i in folds:
        fp = fit_physics(train.iloc[tr_i])
        pr = predict_physics(fp, train.iloc[te_i])
        for m in TRAIN_MODELS:
            cv_oof[m][te_i] = np.log(pr[m])
    # ---------------- ML fits ----------------
    ml_models = {}
    ml_cv = {}
    for name, fn in [("ridge", fit_ridge_cv), ("random_forest", fit_rf_cv),
                     ("gradient_boosting", fit_gbr_cv)]:
        model, best = fn(train, folds)
        ml_models[name] = model
        ml_cv[name] = {"params": best["params"], "cv_interior_log_mae": best["score"],
                       "oof_log": best["oof"]}
        cv_oof[name] = best["oof"]
    ev_ml = predict_ml(ml_models, ev)
    ev_pred = {**ev_phys, **ev_ml}

    # ---------------- held-out predictions table ----------------
    pred_rows = []
    for model in MODELS:
        p = ev_pred[model]
        true = ev["eta"].to_numpy(float)
        for i in range(len(ev)):
            tier = ev["tier"].iloc[i]
            eval_set = "heldout_matched_AB" if tier in ("A", "B") else "heldout_matched_C_supplementary"
            pred_rows.append({
                "eval_set": eval_set, "tier": tier, "doi": ev["doi"].iloc[i],
                "pair_key": ev["pair_key"].iloc[i], "system_key": ev["system_key"].iloc[i],
                "T": float(ev["T"].iloc[i]), "x_a": float(ev["x_a"].iloc[i]),
                "stratum": ev["stratum"].iloc[i], "model": model,
                "viscosity_true_Pa_s": float(true[i]),
                "viscosity_pred_Pa_s": float(p[i]),
                "log_error": float(np.log(p[i]) - np.log(true[i])),
                "abs_log_error": float(abs(np.log(p[i]) - np.log(true[i]))),
                "rel_abs_error": float(abs(p[i] - true[i]) / true[i]),
            })
    pred_df = pd.DataFrame(pred_rows)
    pred_df.to_csv(OUT / "viscosity_test_predictions.csv", index=False)

    # ---------------- benchmark table ----------------
    bench_rows = []
    notes = {
        ("A", "all"): "Tier A: 48/49 points are pure endpoints; endpoint-based models are exact there",
        ("A", "interior"): "Tier A interior: only 1 point; do not over-interpret",
        ("B", "all"): "Tier B: PCHIP interpolation of same-DOI viscosity curve at dielectric x",
    }
    bench_rows += metric_rows(pred_df[pred_df["eval_set"] == "heldout_matched_AB"],
                              "heldout_matched_AB", ["A", "B", "A+B"], MODELS, notes)
    bench_rows += metric_rows(pred_df[pred_df["eval_set"] == "heldout_matched_C_supplementary"],
                              "heldout_matched_C_supplementary", ["C"], MODELS,
                              {("C", "all"): "Tier C supplementary; different viscosity source DOI; only points with available pure endpoints"})
    # broad training CV
    cv_df = train[["doi", "pair_key", "system_key", "x_a", "stratum", "log_eta"]].copy()
    cv_df["viscosity_true_Pa_s"] = np.exp(cv_df["log_eta"].to_numpy(float))
    cv_rows = []
    for model in MODELS:
        # build a prediction DataFrame for this model
        p = np.exp(cv_oof[model])
        d = cv_df.copy()
        d["model"] = model
        d["viscosity_pred_Pa_s"] = p
        d["log_error"] = np.log(p) - cv_df["log_eta"].to_numpy(float)
        d["abs_log_error"] = np.abs(d["log_error"])
        d["rel_abs_error"] = np.abs(p - d["viscosity_true_Pa_s"]) / d["viscosity_true_Pa_s"]
        d["tier"] = "all"
        cv_rows.append(d)
    cv_pred = pd.concat(cv_rows, ignore_index=True)
    bench_rows += metric_rows(cv_pred, "train_pair_group_cv", ["all"], MODELS,
                              {("all", "interior"): "out-of-fold predictions from 3-fold GroupKFold by pair on training systems only"})
    bench = pd.DataFrame(bench_rows)
    bench.to_csv(OUT / "viscosity_model_benchmark.csv", index=False)

    # ---------------- model selection on training CV only ----------------
    cv_best = {}
    for m in TRAIN_MODELS:
        d = cv_pred[cv_pred["model"] == m]
        cv_best[m] = float(d.loc[(d["x_a"] > 0.05) & (d["x_a"] < 0.95), "abs_log_error"].mean())
    for m in ("ridge", "random_forest", "gradient_boosting"):
        cv_best[m] = ml_cv[m]["cv_interior_log_mae"]
    primary_model = min(cv_best, key=cv_best.get)

    # heldout summary for primary and best heldout
    held_ab = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "interior") &
                    (bench["stratum"] == "all") & (bench["tier"] == "A+B")]
    held_by_model = held_ab.set_index("model")["log_mae"].to_dict()
    best_heldout = min(held_by_model, key=held_by_model.get)
    held_all = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "all") &
                     (bench["stratum"] == "all") & (bench["tier"] == "A+B")].set_index("model")["log_mae"].to_dict()

    # ---------------- H403 ----------------
    h403_rows = []
    h403_subsets = [
        ("tier_A_interior", jd[(jd["tier"] == "A") & (jd["x_a"] > 0.05) & (jd["x_a"] < 0.95)]),
        ("tier_B_interior", jd[(jd["tier"] == "B") & (jd["x_a"] > 0.05) & (jd["x_a"] < 0.95)]),
        ("tier_AB_interior", jd[(jd["tier"].isin(["A", "B"])) & (jd["x_a"] > 0.05) & (jd["x_a"] < 0.95)]),
        ("tier_AB_all", jd[jd["tier"].isin(["A", "B"])]),
        ("tier_C_interior_endpoints_available", jd[(jd["tier"] == "C") & (jd["x_a"] > 0.05) &
                                                   (jd["x_a"] < 0.95) & jd["viscosity_excess"].notna()]),
    ]
    for label, g in h403_subsets:
        g = g[g["dielectric_excess"].notna() & g["viscosity_excess"].notna()].copy()
        if len(g) == 0:
            continue
        # overall, unadjusted
        for method in ("pearson", "spearman"):
            stat_fn = (lambda gg, m=method: corr_stat(gg, m, "none"))
            est = corr_stat(g, method, "none")
            ci = boot_corr(g, stat_fn, label=f"h403|{label}|{method}|none")
            h403_rows.append({
                "subset": label, "stratum_subset": "all", "adjustment": "none",
                "method": method, "n_points": int(len(g)),
                "n_systems": int(g["system_key"].nunique()),
                "n_dois": int(g["doi"].nunique()), "n_bootstrap": N_BOOT,
                "cluster_unit": "doi", "estimate": est,
                "ci95_low": ci[0], "ci95_high": ci[1],
                "p_value": p_value_for(g, method, "none"),
                "note": "matched point-level excess correlation; doi-cluster bootstrap",
            })
        # stratum-specific, unadjusted
        for st in ("protic", "aprotic", "water"):
            gs = g[g["stratum"] == st]
            if len(gs) < 4:
                continue
            for method in ("pearson", "spearman"):
                stat_fn = (lambda gg, m=method: corr_stat(gg, m, "none"))
                est = corr_stat(gs, method, "none")
                ci = boot_corr(gs, stat_fn, label=f"h403|{label}|{st}|{method}")
                h403_rows.append({
                    "subset": label, "stratum_subset": st, "adjustment": "none",
                    "method": method, "n_points": int(len(gs)),
                    "n_systems": int(gs["system_key"].nunique()),
                    "n_dois": int(gs["doi"].nunique()), "n_bootstrap": N_BOOT,
                    "cluster_unit": "doi", "estimate": est,
                    "ci95_low": ci[0], "ci95_high": ci[1],
                    "p_value": p_value_for(gs, method, "none"),
                    "note": "within-stratum correlation",
                })
        # stratum-adjusted partial correlation
        if g["stratum"].nunique() > 1:
            for method in ("pearson", "spearman"):
                stat_fn = (lambda gg, m=method: corr_stat(gg, m, "partial_stratum"))
                est = corr_stat(g, method, "partial_stratum")
                ci = boot_corr(g, stat_fn, label=f"h403|{label}|{method}|partial")
                h403_rows.append({
                    "subset": label, "stratum_subset": "all", "adjustment": "partial_stratum",
                    "method": method, "n_points": int(len(g)),
                    "n_systems": int(g["system_key"].nunique()),
                    "n_dois": int(g["doi"].nunique()), "n_bootstrap": N_BOOT,
                    "cluster_unit": "doi", "estimate": est,
                    "ci95_low": ci[0], "ci95_high": ci[1],
                    "p_value": p_value_for(g, method, "partial_stratum"),
                    "note": "both excesses residualised on stratum dummies",
                })
    h403 = pd.DataFrame(h403_rows)
    h403.to_csv(OUT / "h403_correlation.csv", index=False)
    # primary H403 readout: tier_AB_interior, partial_stratum, Pearson
    hp = h403[(h403["subset"] == "tier_AB_interior") &
              (h403["adjustment"] == "partial_stratum") &
              (h403["method"] == "pearson")]
    if len(hp):
        r = float(hp.iloc[0]["estimate"]); lo = float(hp.iloc[0]["ci95_low"]); hi = float(hp.iloc[0]["ci95_high"])
        h403_supported = bool(np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0))
    else:
        r = lo = hi = np.nan; h403_supported = False
    h403_verdict = "SUPPORTED" if h403_supported else ("NOT_IDENTIFIABLE" if len(hp) == 0 else "NOT_SUPPORTED")

    # ---------------- joint design ----------------
    eps_rule, dev_rule_rmse = select_dev_epsilon_rule()
    # curves for A/B systems
    curves = {k: g.sort_values("x_a").reset_index(drop=True) for k, g in dyn.groupby(["doi", "pair_key", "T"])}
    ab_systems = jd[jd["tier"].isin(["A", "B"])][["system_key", "doi", "pair_key", "T"]].drop_duplicates()
    # test metadata per system (pure density volumes, pure eps endpoints)
    tm = test.copy()
    Vm1 = tm["mw1"] * 1000.0 / tm["rho1"]
    Vm2 = tm["mw2"] * 1000.0 / tm["rho2"]
    swap = tm["ik1"].to_numpy() > tm["ik2"].to_numpy()
    tm["Vm_a_test"] = np.where(swap, Vm2, Vm1)
    tm["Vm_b_test"] = np.where(swap, Vm1, Vm2)
    system_meta = tm.groupby(["doi", "pair_key", "T"]).agg(
        Vm_a_test=("Vm_a_test", "first"), Vm_b_test=("Vm_b_test", "first"),
        eps_a=("eps_a", "first"), eps_b=("eps_b", "first"),
    ).reset_index()
    system_meta["system_key"] = system_meta["doi"] + "|" + system_meta["pair_key"] + "|" + system_meta["T"].astype(str)
    sysmeta = dict(zip(system_meta["system_key"], system_meta.to_dict("records")))

    task_rows = []
    grid_cache = {}
    for _, sysrow in ab_systems.iterrows():
        skey = sysrow["system_key"]
        doi, pair, T = sysrow["doi"], sysrow["pair_key"], float(sysrow["T"])
        tsub = test[(test["doi"] == doi) & (test["pair_key"] == pair) & (np.isclose(test["T"], T))].sort_values("x_a")
        if len(tsub) < 3:
            continue
        curve_v = curves.get((doi, pair, T))
        if curve_v is None:
            continue
        gp = _task_grid_predictions(sysrow, tsub, curve_v, desc, dens, sysmeta[skey],
                                    eps_rule, physics_params, ml_models)
        grid_cache[skey] = gp
        interior = tsub[(tsub["x_a"] >= 0.05) & (tsub["x_a"] <= 0.95)].reset_index(drop=True)
        if len(interior) == 0:
            continue
        seen = set()
        for xstar in TARGET_XS:
            i = int(np.argmin(np.abs(interior["x_a"].to_numpy(float) - xstar)))
            r0 = interior.iloc[i]
            tkey = (round(float(r0["x_a"]), 4), round(float(r0["epsilon_meas"]), 4))
            if tkey in seen:
                continue
            seen.add(tkey)
            xt = float(r0["x_a"]); center = float(r0["epsilon_meas"]); half_base = 0.05 * center
            eta_target = gp["eta_pchip"](xt)
            # tier of the target point (A exact x, else B)
            tj = jd[(jd["doi"] == doi) & (jd["pair_key"] == pair) &
                    (np.isclose(jd["T"], T)) & (np.isclose(jd["x_a"], xt))]
            target_tier = str(tj["tier"].iloc[0]) if len(tj) else "B"
            for hw in HALF_WIDTHS:
                half = max(hw, half_base)
                task_rows.append({
                    "task_id": f"{skey}|x*={xt:.4f}|tier={hw:.1f}",
                    "system_key": skey, "doi": doi, "pair_key": pair, "T": T,
                    "stratum": str(tsub["stratum"].iloc[0]),
                    "x_star_req": xstar, "x_target": xt,
                    "target_tier": target_tier,
                    "eps_target_center": center, "half_width": half,
                    "half_width_tier": hw,
                    "allowed_x_min": ALLOWED_X[0], "allowed_x_max": ALLOWED_X[1],
                    "eta_target_Pa_s": eta_target,
                    "eta_cap_Pa_s": 1.25 * eta_target,
                    "budget_measurements": 0,
                })
    tasks = pd.DataFrame(task_rows)
    # predictions / hits per task and viscosity model
    jrows = []
    for _, tr in tasks.iterrows():
        gp = grid_cache[tr["system_key"]]
        xg = gp["xg"]; eps_pred = gp["eps_pred"]
        eps_true = gp["eps_pchip"](xg)
        # true viscosity curve per system
        T = float(tr["T"]); doi = tr["doi"]; pair = tr["pair_key"]
        cv = curves[(doi, pair, T)]
        eta_true = np.exp(PchipInterpolator(cv["x_a"].to_numpy(float),
                                            np.log(cv["viscosity_Pa_s"].to_numpy(float)))(xg))
        eps_true_t = gp["eps_pchip"](xg)
        eps_feas = np.abs(eps_pred - tr["eps_target_center"]) <= tr["half_width"]
        center = float(tr["eps_target_center"]); half = float(tr["half_width"])
        for model in MODELS:
            eta_pred = gp["eta_pred"][model]
            eta_feas = eta_pred <= tr["eta_cap_Pa_s"]
            joint = eps_feas & eta_feas
            if joint.any():
                cand = np.where(joint)[0]
                j = cand[int(np.argmin(np.abs(eps_pred[cand] - center)))]
                status = "JOINT"
            elif eps_feas.any():
                cand = np.where(eps_feas)[0]
                j = cand[int(np.argmin(np.abs(eps_pred[cand] - center)))]
                status = "EPS_ONLY"
            else:
                j = int(np.argmin(np.abs(eps_pred - center)))
                status = "NONE"
            xrec = float(xg[j])
            e_true = float(eps_true_t[j])
            eta_t = float(eta_true[j])
            hit_eps = bool(abs(e_true - center) <= half)
            hit_eta = bool(eta_t <= tr["eta_cap_Pa_s"])
            jrows.append({
                "task_id": tr["task_id"], "system_key": tr["system_key"],
                "doi": tr["doi"], "pair_key": tr["pair_key"], "T": tr["T"],
                "stratum": tr["stratum"], "target_tier": tr["target_tier"],
                "x_star_req": tr["x_star_req"], "x_target": tr["x_target"],
                "eps_target_center": center, "half_width": half,
                "half_width_tier": tr["half_width_tier"],
                "eta_target_Pa_s": tr["eta_target_Pa_s"],
                "eta_cap_Pa_s": tr["eta_cap_Pa_s"],
                "budget_measurements": int(tr["budget_measurements"]),
                "epsilon_model": eps_rule, "viscosity_model": model,
                "x_rec": xrec,
                "eps_pred_at_xrec": float(eps_pred[j]),
                "eps_true_at_xrec": e_true,
                "eta_pred_at_xrec": float(eta_pred[j]),
                "eta_true_at_xrec": eta_t,
                "hit_eps": hit_eps, "hit_eta": hit_eta, "hit_both": bool(hit_eps and hit_eta),
                "feasible_fraction_eps": float(eps_feas.mean()),
                "feasible_fraction_eta": float(eta_feas.mean()),
                "feasible_fraction_both": float(joint.mean()),
                "feasible_width_x_both": float((ALLOWED_X[1] - ALLOWED_X[0]) * joint.mean()),
                "recommendation_status": status,
            })
    jres = pd.DataFrame(jrows)
    jres.to_csv(OUT / "joint_design_results.csv", index=False)

    # joint summary: primary model and all-model comparison
    def joint_summary(df, label=""):
        out = {}
        for tier in ("A", "B", "A+B"):
            g = df if tier == "A+B" else df[df["target_tier"] == tier]
            if len(g) == 0:
                out[tier] = {"n_tasks": 0, "n_systems": 0, "n_dois": 0}
                continue
            row = {"n_tasks": int(len(g)), "n_systems": int(g["system_key"].nunique()),
                   "n_dois": int(g["doi"].nunique()), "n_pairs": int(g["pair_key"].nunique())}
            for col in ("hit_eps", "hit_eta", "hit_both", "feasible_fraction_eps",
                        "feasible_fraction_eta", "feasible_fraction_both",
                        "feasible_width_x_both"):
                row[col] = float(g[col].mean())
                if col.startswith("hit") or col.startswith("feasible"):
                    b = bootstrap_mean_ci(g.assign(_v=g[col].astype(float)), "_v", "doi",
                                          label=f"joint|{label}|{tier}|{col}")
                    row[col + "_ci95_low"] = b["ci95"][0]
                    row[col + "_ci95_high"] = b["ci95"][1]
            out[tier] = row
        return out

    joint_by_model = {}
    for model in MODELS:
        joint_by_model[model] = joint_summary(jres[jres["viscosity_model"] == model],
                                              f"{model}:{eps_rule}")
    primary_joint = joint_by_model[primary_model]
    # sensitivity of joint hit_both to other epsilon rules (primary viscosity model)
    eps_sensitivity = {}
    # recompute feasibility/hit using alternate rules quickly from stored eps predictions not stored;
    # approximate by re-running the task loop is avoided; report only dev RMSE and chosen rule.
    eps_sensitivity = {"dev_rule_rmse": dev_rule_rmse, "selected_rule": eps_rule,
                       "selected_by": "minimum interior dev RMSE (test used only for evaluation)"}

    # ---------------- verdicts ----------------
    # Tier counts
    tier_summary = {}
    for tier in ("A", "B", "C", "D", "A_or_B_union", "A_B_C_D_union"):
        row = matched[(matched["record_type"] == "tier_summary") & (matched["tier"] == tier)]
        if len(row):
            r0 = row.iloc[0]
            tier_summary[tier] = {k: finite_or_none(r0[k]) for k in
                                  ("n_systems", "n_pairs", "n_dois", "n_points",
                                   "n_interior_points", "n_endpoint_points")}
    # target assessment
    target_ab = int(tier_summary.get("A_or_B_union", {}).get("n_systems") or 0)
    target_reached = target_ab >= 30
    # held-out log-MAE primary/best on A+B
    prim_mae_all = float(held_all.get(primary_model, np.nan))
    prim_mae_int = float(held_by_model.get(primary_model, np.nan))
    best_mae_int = float(held_by_model.get(best_heldout, np.nan))
    # best CI
    best_row = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "interior") &
                     (bench["stratum"] == "all") & (bench["tier"] == "A+B") &
                     (bench["model"] == best_heldout)]
    best_ci = [float(best_row.iloc[0]["log_mae_ci95_low"]),
               float(best_row.iloc[0]["log_mae_ci95_high"])] if len(best_row) else [np.nan, np.nan]
    prim_row = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "interior") &
                     (bench["stratum"] == "all") & (bench["tier"] == "A+B") &
                     (bench["model"] == primary_model)]
    prim_ci = [float(prim_row.iloc[0]["log_mae_ci95_low"]),
               float(prim_row.iloc[0]["log_mae_ci95_high"])] if len(prim_row) else [np.nan, np.nan]
    prim_all_row = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "all") &
                         (bench["stratum"] == "all") & (bench["tier"] == "A+B") &
                         (bench["model"] == primary_model)]
    prim_ci_all = [float(prim_all_row.iloc[0]["log_mae_ci95_low"]),
                   float(prim_all_row.iloc[0]["log_mae_ci95_high"])] if len(prim_all_row) else [np.nan, np.nan]
    mae_ok = bool(prim_mae_all <= 0.20 and prim_mae_int <= 0.20)
    # joint hit primary over A+B tasks
    pj = primary_joint.get("A+B", {})
    joint_hit = float(pj.get("hit_both", np.nan))
    joint_ok = bool(np.isfinite(joint_hit) and joint_hit >= 0.60)
    if (not target_reached) and mae_ok and joint_ok:
        gate = "FAIL"  # cannot PASS without >=30 systems
    elif target_ab >= 10 and (mae_ok or joint_ok):
        gate = "PARTIAL"
    else:
        gate = "FAIL"
    if target_reached and mae_ok and joint_ok:
        gate = "PASS"
    # explicit target-based rule per MASTER_PLAN wording
    if target_reached and mae_ok and joint_ok:
        gate = "PASS"
    elif target_ab >= 10 and (mae_ok or joint_ok):
        gate = "PARTIAL"
    else:
        gate = "FAIL"
    h404_verdict = "SUPPORTED" if (target_reached and mae_ok and joint_ok) else "FAIL"
    # H404 title uses >=30; report gate separately

    # ---------------- summary JSON ----------------
    summary = {
        "schema": "design04.viscosity_wp04d/v1",
        "seed": SEED,
        "inputs": {
            "binary_viscosity_candidates": str(Path("outputs/design02/binary_viscosity_candidates.csv")),
            "pure_viscosity": str(Path("data/viscosity_v02.csv")),
            "density": str(Path("data/density_v01.csv")),
            "dielectric_test": str(Path("outputs/design04/common/test_mixture.csv")),
            "dielectric_dev": str(Path("outputs/b750_completion/mixtures/mixture_cm_corrected.csv")),
        },
        "data_audit": audit,
        "tier_counts": tier_summary,
        "target_ge30": {
            "rule": "D4-G4 requires >=30 distinct Tier A/B systems (DOI,pair,T) with same DOI/pair/T",
            "tier_A_B_systems": target_ab,
            "target_reached": bool(target_reached),
            "tier_A_systems": tier_summary.get("A", {}).get("n_systems"),
            "tier_B_systems": tier_summary.get("B", {}).get("n_systems"),
            "tier_C_systems": tier_summary.get("C", {}).get("n_systems"),
            "tier_D_systems": tier_summary.get("D", {}).get("n_systems"),
            "note": "Strict x equality (|dx|<=1e-6); kinematic viscosity excluded. Tier C (different DOI) is not admissible for the D4-G4 target.",
        },
        "x_tolerance_sensitivity": {
            "tier_A_strict_points": int((jd["tier"] == "A").sum()),
            "tier_A_within_1e_3_points_same_DOI_pair_T": int(
                (jd[jd["tier"].isin(["A", "B"])]["viscosity_nearest_measured_dx"] <= 1e-3).sum()
            ),
            "tier_A_within_1e_3_systems": int(
                jd[jd["tier"].isin(["A", "B"]) & (jd["viscosity_nearest_measured_dx"] <= 1e-3)]["system_key"].nunique()
            ),
            "note": "Relaxing x to 1e-3 would reclassify points but does not increase the 24 same-DOI/pair/T systems.",
        },
        "pure_viscosity_audit": pure_audit,
        "kinematic_exclusion": {
            "kinematic_rows": audit["kinematic_rows"],
            "kinematic_pairs": audit["kinematic_pairs"],
            "kinematic_dois": audit["kinematic_dois"],
            "reason": "Mixture kinematic viscosity requires same-temperature mixture density. Only pure same-T density conversions exist in viscosity_v02 (86 rows flagged kinematic_converted); mixture density at the dielectric composition is not available with provenance.",
            "impact_test_pairT_contacts_if_included": 25,
            "impact_test_systems_if_included": 25,
            "excluded_from_all_tiers_and_models": True,
        },
        "training": {
            "excluded_dois": 22, "excluded_pairs": 83,
            "systems_with_endpoints_after_exclusion": int(train["system_key"].nunique()),
            "rows_feature_complete": int(len(train)),
            "dois": int(train["doi"].nunique()), "pairs": int(train["pair_key"].nunique()),
            "rows_all_endpoint_systems_before_feature_filter": int(len(tr_all := dyn[~dyn["doi"].isin(set(test["doi"])) & ~dyn["pair_key"].isin(set(test["pair_key"]))])),
            "pure_eta_source": "same-DOI, same-T measured pure endpoints x=0 and x=1 (dynamic Pa*s); no pure-property imputation model used for mixture prediction",
            "cross_validation": "3-fold GroupKFold by pair_key on training systems only",
            "ml_hyperparameters": {k: ml_cv[k]["params"] for k in ml_cv},
            "ml_cv_interior_log_mae": {k: ml_cv[k]["cv_interior_log_mae"] for k in ml_cv},
        },
        "physics_parameters": {
            "grunberg_nissan_G_global": physics_params["G_global"],
            "grunberg_nissan_GT_coef_g0_g1_per_100K": physics_params["GN_GT_coef"],
            "eyring_gE_global": physics_params["eyring_gE"],
            "physics_theta": physics_params["physics_theta"],
            "physics_theta_names": physics_params["physics_theta_names"],
            "pair_G_identifiability": {
                "n_training_pairs_with_G": int(len(physics_params["pair_G"])),
                "pairs_with_ge5_points": int((physics_params["pair_G"]["n_points"] >= 5).sum()),
                "median_G": float(physics_params["pair_G"]["G_pair"].median()) if len(physics_params["pair_G"]) else None,
                "iqr_G": [float(physics_params["pair_G"]["G_pair"].quantile(0.25)),
                          float(physics_params["pair_G"]["G_pair"].quantile(0.75))] if len(physics_params["pair_G"]) else None,
                "fraction_positive": float((physics_params["pair_G"]["G_pair"] > 0).mean()) if len(physics_params["pair_G"]) else None,
                "note": "Per-pair G is not identifiable for the held-out dielectric pairs (pair absent from training); held-out evaluation uses global G or G(T).",
            },
        },
        "heldout_benchmark": {
            "primary_model_selected_by_training_cv": primary_model,
            "cv_interior_log_mae_by_model": cv_best,
            "primary_model_heldout_AB_interior_log_mae": prim_mae_int,
            "primary_model_heldout_AB_interior_ci95": prim_ci,
            "primary_model_heldout_AB_all_log_mae": prim_mae_all,
            "primary_model_heldout_AB_all_ci95": prim_ci_all,
            "best_heldout_model_AB_interior": best_heldout,
            "best_heldout_model_AB_interior_log_mae": best_mae_int,
            "best_heldout_model_AB_interior_ci95": best_ci,
            "all_models_AB_interior_log_mae": held_by_model,
        },
        "h403": {
            "reference": "epsilon_ref = Lichtenecker with measured phi_a; viscosity excess = ln eta - (x ln eta_a + (1-x) ln eta_b)",
            "primary_subset": "tier_AB_interior (0.05<x<0.95), partial correlation controlling stratum, DOI-cluster bootstrap",
            "primary_pearson_partial": r,
            "primary_ci95": [lo, hi],
            "verdict": h403_verdict,
            "supported": bool(h403_supported),
            "note": "Tier A has only 1 interior point (48/48 endpoints have identically zero viscosity excess); Tier A endpoint correlations are not interpretable. Only 3 DOI clusters in Tier A/B, so DOI-cluster CI is wide; point-level within-stratum association should not be read as a common mechanism. Tier C supplementary result is in h403_correlation.csv.",
        },
        "joint_design": {
            "epsilon_rule": eps_rule,
            "epsilon_rule_selection": eps_sensitivity,
            "viscosity_constraint_rule": "eta(x_rec) <= 1.25 * eta_measured_or_interpolated(x_target); target x* nearest measured interior dielectric point to {0.3,0.5,0.7}; half-width max(tier, 5% of epsilon target); x in [0.10,0.90]",
            "budget": 0,
            "primary_model": primary_model,
            "primary_model_joint_summary": primary_joint,
            "n_tasks_total": int(len(tasks)),
            "n_systems": int(tasks["system_key"].nunique()),
            "n_dois": int(tasks["doi"].nunique()),
            "target_tier_counts": {k: int(v) for k, v in tasks["target_tier"].value_counts().items()},
            "all_models_hit_both_AB": {m: joint_by_model[m].get("A+B", {}).get("hit_both") for m in MODELS},
            "note": "Retrospective held-out-by-DOI/pair evaluation, not prospective experimental validation. Tier A target tasks = 0: targets are interior dielectric points; the only interior exact-x Tier A point (x=0.9005) is not the nearest target for x* in {0.3,0.5,0.7}. All 207 tasks target Tier B. The declared viscosity cap eta(x*)x1.25 was non-binding at every recommended composition/model (hit_eta=1.000), so hit_both equals hit_eps and the viscosity model did not change the recommendation; feasible eta-region widths do differ by model (see feasible_fraction_eta).",
        },
        "verdicts": {
            "D4_G4": {
                "verdict": gate,
                "n_systems_AB": target_ab,
                "target_ge30": bool(target_reached),
                "heldout_log_mae_primary": prim_mae_int,
                "heldout_log_mae_primary_all": prim_mae_all,
                "heldout_log_mae_best": best_mae_int,
                "mae_criterion_met": bool(mae_ok),
                "joint_hit_primary": joint_hit,
                "joint_criterion_met": bool(joint_ok),
                "reason": f"n_systems_AB={target_ab}<30" if not target_reached else "system count met",
            },
            "H404": {
                "verdict": h404_verdict,
                "note": "Pre-registered H404 requires >=30 systems AND held-out log-MAE <=0.20 AND joint hit >=0.60.",
            },
            "H403": {"verdict": h403_verdict},
        },
        "limitations": [
            "Only 24 distinct same-DOI/pair/T systems (7 pairs, 3 DOIs) match; the 30-system target is not reached.",
            "Tier A contains only 1 interior (non-endpoint) measured-viscosity point; nearly all Tier A points are pure endpoints where endpoint models are exact.",
            "Kinematic mixture viscosity rows were excluded; cross-DOI Tier C counts would be inflated if kinematic rows were silently treated as dynamic.",
            "Only 3 DOI clusters for the primary A/B analysis; DOI-cluster bootstrap CIs are wide and stratum-specific aprotic CI is degenerate (one DOI).",
            "Dielectric mixture test DOIs have no same-DOI viscosity except 3; joint design is retrospective, not prospective validation.",
            "Pure-component molar volumes for training come from data/density_v01.csv (liquid phases, T interpolation within 20 K or nearest within 2 K); no new experiments.",
            "Joint-design Tier A target tasks = 0 and the declared viscosity cap was non-binding at all recommended points (hit_eta=1.000); the joint hit rate is therefore driven by the epsilon rule and does not discriminate viscosity models in this dataset.",
        ],
    }
    # write summary
    with (OUT / "viscosity_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False, default=jdump)

    # ---------------- report ----------------
    write_report(summary, bench, jres, h403, tasks, pred_df)
    print(json.dumps({
        "tier_counts": tier_summary,
        "target_reached": bool(target_reached),
        "primary_model": primary_model,
        "heldout_AB_interior_log_mae": prim_mae_int,
        "heldout_AB_interior_ci95": prim_ci,
        "best_heldout": [best_heldout, best_mae_int, best_ci],
        "joint_hit_primary_AB": joint_hit,
        "joint_tasks": int(len(tasks)),
        "h403": [r, lo, hi, h403_verdict],
        "D4_G4": gate,
        "H404": h404_verdict,
    }, indent=1, default=jdump))


def write_report(summary, bench, jres, h403, tasks, pred_df):
    """Write the WP04D markdown report from computed objects."""
    out = []
    A = out.append
    A("# DESIGN-04 WP04D — Viscosity Data Recovery, Models and Joint ε–Viscosity Evaluation\n")
    A("- Date: 2026-12-17; seed: 20261217; repository B (`LittleAlety/electrolyte-solvent-dielectric-ml`).")
    A("- Role: retrospective, provenance-tiered data recovery and model/design evaluation; **no new experiments**.")
    A("- Reproduction: `.venv/Scripts/python.exe scripts/design04/viscosity_data.py` then "
      "`.venv/Scripts/python.exe scripts/design04/viscosity_models.py`.\n")

    A("## 1. Inputs, provenance and units\n")
    A("| input | role | rows / keys | notes |")
    A("|---|---|---|---|")
    A("| `outputs/design02/binary_viscosity_candidates.csv` | binary mixture viscosity | 111,664 rows / 2,114 pairs / 786 DOI | scanned ThermoML XML; `prop_name` separates dynamic `Viscosity, Pa*s` (108,569) from `Kinematic viscosity, m2/s` (3,095); x is mole fraction of component 1; component order is tracked via `ik1/ik2` and canonicalised to `ik_a<ik_b` |")
    A("| `data/viscosity_v02.csv` | pure-component viscosity | 42,941 rows / 1,228 molecules | units/provenance audited; 193/360 union molecules represented |")
    A("| `data/density_v01.csv` | pure liquid densities for molar volumes | 182,154 rows / 2,178 molecules | liquid phases only for molar-volume lookup; T interpolation within 20 K or nearest within 2 K |")
    A("| `outputs/design01/independent_mixture_testset.csv` (via `outputs/design04/common/test_mixture.csv`) | dielectric independent test | 2,788 points / 22 DOI / 83 pairs / 205 (DOI,pair,T) groups | frozen; not modified; used as the evaluation dielectric frame |")
    A("| `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | dielectric dev | 2,278 points / 13 DOI / 36 pairs | used only to select the ε rule (and not to fit viscosity models) |")
    A("")
    A("**Kinematic exclusion.** Mixture kinematic viscosity (m²/s) was excluded from every tier and model. "
      "There are 3,095 kinematic rows across 85 pairs/22 DOI; 25 test pair–T combinations have only kinematic "
      "viscosity contact. Converting these requires a same-temperature **mixture** density at the measured "
      "composition, which is not available with provenance; ideal-mixture density conversion was deliberately "
      "not used. If kinematic rows were silently included, the cross-DOI Tier C system count would inflate. "
      "The 86 pure-component kinematic rows in `viscosity_v02.csv` are separately flagged as "
      "`value_origin=kinematic_converted` and carry same-temperature density provenance (`density_kg_m3_used`, "
      "`density_T_K_used`, `density_source_doi`); they are reported but not mixed into dynamic mixture endpoints.\n")
    pa = summary["pure_viscosity_audit"]
    A("**Pure viscosity audit.** Rows: {rows}; molecules: {molecules}; union-360 coverage: {cov}/360 with any pure row, "
      "{covliq}/360 with a liquid-phase row. Property names: {pn}. Value origins: {vo}. Raw units: {pu}. "
      "Phase counts: {ph}. T range overall {tmin:.2f}–{tmax:.2f} K; liquid rows {liq}; "
      "kinematic-converted rows with complete density provenance: {kprov}/{k}. "
      "Union molecules' pure T range {utmin:.2f}–{utmax:.2f} K (median {utmed:.2f} K).\n".format(
          rows=pa["rows"], molecules=pa["molecules"], cov=pa["union_molecules_with_any_pure_row"],
          covliq=pa["union_molecules_with_liquid_row"],
          pn=pa["property_name_counts"], vo=pa["value_origin_counts"], pu=pa["property_unit_raw_counts"],
          ph=pa["phase_counts"], tmin=pa["T_min_K"], tmax=pa["T_max_K"], liq=pa["liquid_rows"],
          k=pa["kinematic_converted_rows"], kprov=pa["kinematic_converted_density_provenance_completed"]
          if "kinematic_converted_density_provenance_completed" in pa else pa["kinematic_converted_density_provenance_complete"],
          utmin=pa["union_T_min_K"], utmax=pa["union_T_max_K"], utmed=pa["union_T_median_K"]))

    A("## 2. Matched tiers (strict)\n")
    A("Tier definitions: **A** same DOI/pair/T/x with measured dynamic viscosity (|Δx|≤1e-6); "
      "**B** same DOI/pair/T, viscosity at other x, PCHIP interpolation in ln η within the measured x range; "
      "**C** same pair/T but a different DOI supplies the viscosity curve (interpolated; cross-DOI); "
      "**D** pair-level match only (viscosity exists at another T). Same-DOI endpoints are the pure-component "
      "viscosity inputs for models; they are measured pure properties, not mixture target leakage.\n")
    A("| tier | systems (DOI,pair,T) | pairs | DOI | points | interior points | endpoints |")
    A("|---|---:|---:|---:|---:|---:|---:|")
    for tier in ("A", "B", "C", "D", "A_or_B_union", "A_B_C_D_union"):
        r = summary["tier_counts"].get(tier)
        if not r:
            continue
        A(f"| {tier} | {int(r['n_systems'])} | {int(r['n_pairs'])} | {int(r['n_dois'])} | "
          f"{int(r['n_points'])} | {int(r['n_interior_points'])} | {int(r['n_endpoint_points'])} |")
    A("")
    A("**Target of ≥30 matched systems.** The D4-G4 target is ≥30 distinct Tier A/B systems with the same "
      "DOI/pair/T. **Not reached:** the union of Tier A and B contains **24** distinct systems (7 pairs, 3 DOI). "
      "Tier A has 24 systems but only 49 points, of which 48 are pure endpoints and **only 1 is interior**; "
      "Tier B has the same 24 systems with 191 interpolated points. No tier reaches 30 (Tier C has 13 systems, "
      "Tier D 4). Relaxing x matching to |Δx|≤1e-3 would reclassify more points as measured-like but would not "
      "increase the 24 same-DOI/pair/T systems. We did not lower the DOI/T matching requirement.\n")

    A("## 3. Viscosity models\n")
    A("Training: all dynamic binary viscosity systems excluding all 22 dielectric test DOIs and all 83 test pairs; "
      "a system enters model fitting only when both pure endpoints x=0 and x=1 are measured at the same T "
      "({nsys} systems, {nrow} rows after descriptors/density availability). Pure η values are same-DOI, same-T "
      "measured endpoints (dynamic Pa·s); no pure-property imputation model was used. ML features: x, T, 1/T, "
      "pure log-viscosities and their contrast/baseline, HBD/HBA cross and both indicators, TPSA, molar volumes, "
      "molecular weight, rotatable bonds, rings and fraction sp³ (RDKit from canonical SMILES). "
      "Hyperparameters use 3-fold GroupKFold by pair on training only.\n".format(
          nsys=summary["training"]["systems_with_endpoints_after_exclusion"],
          nrow=summary["training"]["rows_feature_complete"]))
    A("Physics/global fitted parameters (training only): GN G={g:.4f}; GN G(T) g0={g0:.4f}, g1={g1:.4f} per 100 K; "
      "Eyring excess gE={gE:.4f}; physics θ={th} for {tn}.\n".format(
          g=summary["physics_parameters"]["grunberg_nissan_G_global"],
          g0=summary["physics_parameters"]["grunberg_nissan_GT_coef_g0_g1_per_100K"][0],
          g1=summary["physics_parameters"]["grunberg_nissan_GT_coef_g0_g1_per_100K"][1],
          gE=summary["physics_parameters"]["eyring_gE_global"],
          th=[round(v, 4) for v in summary["physics_parameters"]["physics_theta"]],
          tn=summary["physics_parameters"]["physics_theta_names"]))
    pgi = summary["physics_parameters"]["pair_G_identifiability"]
    A("Per-pair GN G identifiability: {n} training pairs with an estimate, {n5} with ≥5 points; median G={mg}, "
      "IQR={iqr}, fraction positive={fp}. Per-pair G is not identifiable for held-out dielectric pairs (the pair "
      "is absent from training); held-out evaluation therefore uses global G or G(T), not per-pair G.\n".format(
          n=pgi["n_training_pairs_with_G"], n5=pgi["pairs_with_ge5_points"],
          mg=pgi["median_G"], iqr=pgi["iqr_G"], fp=pgi["fraction_positive"]))

    A("### Held-out matched systems (Tier A/B, DOI/pair-disjoint from training)\n")
    A("Primary model selected by training-CV interior log-MAE: **{}**; best held-out model (diagnostic, not used for "
      "selection): **{}**.\n".format(summary["heldout_benchmark"]["primary_model_selected_by_training_cv"],
                                    summary["heldout_benchmark"]["best_heldout_model_AB_interior"]))
    A("| model | Tier A+B interior log-MAE | 95% DOI CI | Tier A+B all log-MAE | training-CV interior log-MAE |")
    A("|---|---:|---|---:|---:|")
    hb = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "interior") &
               (bench["stratum"] == "all") & (bench["tier"] == "A+B")].set_index("model")
    hall = bench[(bench["eval_set"] == "heldout_matched_AB") & (bench["subset"] == "all") &
                 (bench["stratum"] == "all") & (bench["tier"] == "A+B")].set_index("model")
    for model in MODELS:
        if model not in hb.index:
            continue
        r = hb.loc[model]
        ra = hall.loc[model] if model in hall.index else None
        cv = summary["heldout_benchmark"]["cv_interior_log_mae_by_model"].get(model)
        A(f"| {model} | {r['log_mae']:.4f} | [{r['log_mae_ci95_low']:.4f}, {r['log_mae_ci95_high']:.4f}] | "
          f"{(ra['log_mae'] if ra is not None else float('nan')):.4f} | {cv if cv is None else f'{cv:.4f}'} |")
    A("")
    A("Tier A is dominated by endpoints (48/49), where endpoint-based models are exact; the interior Tier A "
      "estimate (n=1) is not informative. Tier B interior is the meaningful held-out viscosity test. "
      "Tier A+B all-point MAE is reported for completeness but is optimistic for the endpoint-based models. "
      "Stratum- and tier-specific results (protic/aprotic, Tier A/B/C, broad training CV) are in "
      "`viscosity_model_benchmark.csv`; brief: see the table above and the CV column. The primary model's "
      "Tier A+B interior log-MAE is {:.4f} (95% DOI-cluster CI [{:.4f}, {:.4f}]), all-point log-MAE {:.4f}. "
      "Best held-out Tier A+B interior log-MAE is {:.4f} (95% CI [{:.4f}, {:.4f}]) for {}.\n".format(
          summary["heldout_benchmark"]["primary_model_heldout_AB_interior_log_mae"],
          summary["heldout_benchmark"]["primary_model_heldout_AB_interior_ci95"][0],
          summary["heldout_benchmark"]["primary_model_heldout_AB_interior_ci95"][1],
          summary["heldout_benchmark"]["primary_model_heldout_AB_all_log_mae"],
          summary["heldout_benchmark"]["best_heldout_model_AB_interior_log_mae"],
          summary["heldout_benchmark"]["best_heldout_model_AB_interior_ci95"][0],
          summary["heldout_benchmark"]["best_heldout_model_AB_interior_ci95"][1],
          summary["heldout_benchmark"]["best_heldout_model_AB_interior"]))
    A("Caveat: with only 3 DOI clusters the DOI-cluster bootstrap CI is wide; Tier A/B results are retrospective "
      "and are not independent prospective validation.\n")

    A("## 4. H403 — dielectric vs viscosity non-ideality\n")
    A("Declared references: dielectric excess = ε_meas − Lichtenecker(φ_meas; ε_a, ε_b); viscosity excess = "
      "ln η_meas − [x ln η_a + (1−x) ln η_b] with same-DOI/source pure endpoints. Primary analysis uses "
      "interior matched points (endpoints have viscosity excess identically zero by construction) and controls "
      "for stratum by residualising both excesses on stratum dummies; uncertainty is DOI-cluster bootstrap "
      "(2,000 resamples).\n")
    A("| subset | n points | n systems | n DOI | Pearson partial (95% CI) | Spearman partial (95% CI) |")
    A("|---|---:|---:|---:|---|---|")
    for label in ["tier_A_interior", "tier_B_interior", "tier_AB_interior", "tier_AB_all",
                  "tier_C_interior_endpoints_available"]:
        g = h403[(h403["subset"] == label) & (h403["adjustment"] == "partial_stratum")]
        if len(g) == 0:
            continue
        pe = g[g["method"] == "pearson"].iloc[0]
        sp = g[g["method"] == "spearman"].iloc[0]
        A(f"| {label} | {int(pe['n_points'])} | {int(pe['n_systems'])} | {int(pe['n_dois'])} | "
          f"{pe['estimate']:.3f} [{pe['ci95_low']:.3f}, {pe['ci95_high']:.3f}] | "
          f"{sp['estimate']:.3f} [{sp['ci95_low']:.3f}, {sp['ci95_high']:.3f}] |")
    A("")
    A("Tier A interior has n=1; Tier A all is 48/49 pure endpoints with zero viscosity excess and its apparent "
      "correlation is not interpretable. The primary Tier A+B interior partial Pearson estimate is {:.3f} with "
      "DOI-cluster 95% CI [{:.3f}, {:.3f}], which includes 0, while only 3 DOI clusters are available; the "
      "within-stratum association is negative in the protic subset and essentially absent in the aprotic subset, "
      "and the supplementary Tier C (cross-DOI) analysis has the opposite sign and a CI including 0. **H403 "
      "verdict: {}** (not supported; the pre-registered criterion of a stratum-controlled, cluster-robust "
      "significant shared-mechanism correlation is not met).\n".format(
          summary["h403"]["primary_pearson_partial"], summary["h403"]["primary_ci95"][0],
          summary["h403"]["primary_ci95"][1], summary["h403"]["verdict"]))
    hc = h403[(h403["subset"] == "tier_C_interior_endpoints_available") &
              (h403["adjustment"] == "none") & (h403["method"] == "pearson")]
    if len(hc):
        r0 = hc.iloc[0]
        A("Supplementary Tier C (cross-DOI, n={}, systems={}, DOI={}): Pearson={:.3f}, DOI-cluster 95% CI "
          "[{:.3f}, {:.3f}]. This is exploratory and does not enter the primary H403 verdict.\n".format(
              int(r0["n_points"]), int(r0["n_systems"]), int(r0["n_dois"]),
              r0["estimate"], r0["ci95_low"], r0["ci95_high"]))

    A("## 5. Joint design test (retrospective)\n")
    A("Tasks follow DESIGN-01 rules on matched Tier A/B systems: target x* in {{0.3,0.5,0.7}} nearest measured "
      "interior dielectric point (deduplicated), ε target=measured ε at x*, half-width max(tier,5%) with tiers "
      "{{0.5,1.0,2.0}}, allowed x∈[0.10,0.90], viscosity constraint η(x*)×1.25 (must be ≤; declared rule), budget 0. "
      "ε rule selected on dev interior RMSE only: **{}** (dev RMSE table in summary; test not used for selection). "
      "Viscosity model is the training-CV-selected primary model ({}), but all 10 models' joint results are in "
      "`joint_design_results.csv`.\n".format(summary["joint_design"]["epsilon_rule"],
                                            summary["joint_design"]["primary_model"]))
    A("| target tier | n_tasks | n_systems | n_DOI | hit ε | hit η | hit both | feasible width x (both) |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|")
    for tier in ("A", "B", "A+B"):
        r = summary["joint_design"]["primary_model_joint_summary"].get(tier)
        if not r or not r.get("n_tasks"):
            continue
        A(f"| {tier} | {r['n_tasks']} | {r['n_systems']} | {r['n_dois']} | "
          f"{r['hit_eps']:.3f} [{r['hit_eps_ci95_low']:.3f}, {r['hit_eps_ci95_high']:.3f}] | "
          f"{r['hit_eta']:.3f} [{r['hit_eta_ci95_low']:.3f}, {r['hit_eta_ci95_high']:.3f}] | "
          f"{r['hit_both']:.3f} [{r['hit_both_ci95_low']:.3f}, {r['hit_both_ci95_high']:.3f}] | "
          f"{r['feasible_width_x_both']:.3f} |")
    A("")
    A("n_tasks={}, n_systems={}, n_DOI={}; target-tier task counts: {}.\n".format(
        summary["joint_design"]["n_tasks_total"], summary["joint_design"]["n_systems"],
        summary["joint_design"]["n_dois"], summary["joint_design"]["target_tier_counts"]))
    A("**Tier A joint tasks = 0**: targets are interior dielectric points and the only interior exact-x Tier A "
      "point (x=0.9005) is not the nearest target for x* in {{0.3,0.5,0.7}}; all 207 tasks target Tier B. The "
      "declared viscosity cap η(x*)×1.25 was non-binding at every recommended composition and for every model "
      "(hit_eta = 1.000), so hit_both equals hit_eps and the viscosity model did not change the recommendation; "
      "the feasible η-region widths do differ by model. The primary-model joint hit rate on all A+B tasks is "
      "{:.3f} (95% CI [{:.3f}, {:.3f}]). Budget 1 midpoint calibration was not run (optional in the WP); all "
      "reported design results are budget 0. These are retrospective, held-out-by-DOI/pair results, not "
      "prospective experiments.\n".format(
          summary["joint_design"]["primary_model_joint_summary"].get("A+B", {}).get("hit_both", float("nan")),
          summary["joint_design"]["primary_model_joint_summary"].get("A+B", {}).get("hit_both_ci95_low", float("nan")),
          summary["joint_design"]["primary_model_joint_summary"].get("A+B", {}).get("hit_both_ci95_high", float("nan"))))

    A("## 6. Verdicts\n")
    v = summary["verdicts"]
    A("- **D4-G4: {}**. Criteria: ≥30 Tier A/B systems → {} (n={}); held-out log-MAE ≤0.20 → {} "
      "(primary interior={:.4f}, all={:.4f}); joint hit ≥0.60 → {} (primary A+B={:.3f}).".format(
          v["D4_G4"]["verdict"], v["D4_G4"]["target_ge30"], v["D4_G4"]["n_systems_AB"],
          v["D4_G4"]["mae_criterion_met"], v["D4_G4"]["heldout_log_mae_primary"],
          v["D4_G4"]["heldout_log_mae_primary_all"], v["D4_G4"]["joint_criterion_met"],
          v["D4_G4"]["joint_hit_primary"]))
    A("- **H404: {}**. The pre-registered hypothesis requires ≥30 systems plus the MAE and joint-hit thresholds; "
      "the system-count condition fails, so H404 is not supported even if the numerical MAE/joint criteria are met."
      "".format(v["H404"]["verdict"]))
    A("- **H403: {}**. The criterion of a stratum-controlled, DOI-cluster-robust significant shared-mechanism "
      "correlation is not met; with only 3 DOI clusters the result is low-information/NOT_IDENTIFIABLE rather than "
      "evidence for a common mechanism.".format(v["H403"]["verdict"]))
    A("- Gate rule applied: PASS only if ≥30 systems AND MAE≤0.20 AND joint hit≥0.60; PARTIAL if ≥10 systems and "
      "one criterion; else FAIL. No post-hoc relaxation was applied.\n")
    A("## 7. Honest limitations\n")
    for lim in summary["limitations"]:
        A(f"- {lim}")
    A("")
    A("## 8. Files written\n")
    A("- `outputs/design04/viscosity/matched_systems.csv`")
    A("- `outputs/design04/viscosity/joint_property_dataset.csv`")
    A("- `outputs/design04/viscosity/viscosity_model_benchmark.csv`")
    A("- `outputs/design04/viscosity/viscosity_test_predictions.csv`")
    A("- `outputs/design04/viscosity/joint_design_results.csv`")
    A("- `outputs/design04/viscosity/h403_correlation.csv`")
    A("- `outputs/design04/viscosity/viscosity_summary.json`")
    A("- `docs/design04/VISCOSITY_DATA_AND_MODEL_REPORT.md`")
    A("- `scripts/design04/viscosity_data.py`, `scripts/design04/viscosity_models.py`")
    A("")
    A("No files in `outputs/design01-03`, `docs/design01-03`, or `outputs/design04/common` were modified. "
      "No git commit/push was performed. No fabricated data or new experiments.")
    (ROOT / "docs/design04/VISCOSITY_DATA_AND_MODEL_REPORT.md").write_text("\n".join(out), encoding="utf-8")


if __name__ == "__main__":
    main()
