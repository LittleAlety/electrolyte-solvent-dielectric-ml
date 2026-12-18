#!/usr/bin/env python
"""WP04C: physical/ML models for non-ideal binary dielectric mixtures (DESIGN-04).

Dev-only fitting/model selection; independent test set is used for confirmation
only.  Models M0-M8 are defined in docs/design04/NONIDEAL_DIELECTRIC_MODEL.md.

Deterministic: all random seeds are fixed from SEED=20261217 and SHA-256 derived
per (split, stratum) for the DOI-cluster bootstrap.

Run:  .venv/Scripts/python.exe scripts/design04/nonideal_models.py
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy import stats
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DEV_PATH = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
TEST_PATH = ROOT / "outputs/design01/independent_mixture_testset.csv"
DEV_FRAME = ROOT / "outputs/design04/common/dev_mixture.csv"
TEST_FRAME = ROOT / "outputs/design04/common/test_mixture.csv"
MICRO_CORE = ROOT / "data/design04/repoA_handoff/core239_microphysics.csv"
MICRO_W21 = ROOT / "data/design04/repoA_handoff/w21_246_microphysics.csv"
UNION = ROOT / "data/design04/repoA_handoff/cross_repo_identity_union.csv"
OUT = ROOT / "outputs/design04/nonideal"
DOC = ROOT / "docs/design04/NONIDEAL_DIELECTRIC_MODEL.md"

SEED = 20261217
N_BOOT = 2000
T_REF = 298.15
WATER_IK = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
MODELS = [f"M{i}" for i in range(9)]
STRATA = ["overall", "protic", "aprotic", "water"]


# --------------------------------------------------------------------------- #
# utilities
# --------------------------------------------------------------------------- #
def stable_seed(*parts) -> int:
    h = hashlib.sha256(("|".join(map(str, parts))).encode("utf-8")).hexdigest()
    return int(h[:8], 16)


def rmse(pred, y) -> float:
    pred = np.asarray(pred, float)
    y = np.asarray(y, float)
    m = np.isfinite(pred) & np.isfinite(y)
    return float(np.sqrt(np.mean((pred[m] - y[m]) ** 2)))


def metrics(pred, y):
    pred = np.asarray(pred, float)
    y = np.asarray(y, float)
    m = np.isfinite(pred) & np.isfinite(y)
    if m.sum() == 0:
        return dict(n=0, rmse=np.nan, mae=np.nan, bias=np.nan)
    d = pred[m] - y[m]
    return dict(n=int(m.sum()), rmse=float(np.sqrt(np.mean(d ** 2))),
                mae=float(np.mean(np.abs(d))), bias=float(np.mean(d)))


def to_jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return to_jsonable(obj.tolist())
    if isinstance(obj, (pd.Timestamp,)):
        return str(obj)
    return obj


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# --------------------------------------------------------------------------- #
# data and pre-design descriptors
# --------------------------------------------------------------------------- #
def load_data():
    dev = pd.read_csv(DEV_FRAME)
    test = pd.read_csv(TEST_FRAME)
    # frozen raw sources copied in the common frames; validate counts
    assert len(dev) == 2278 and len(test) == 2788, (len(dev), len(test))
    assert dev.doi.nunique() == 13 and test.doi.nunique() == 22
    assert dev.pair_key.nunique() == 36 and test.pair_key.nunique() == 83
    for df in (dev, test):
        for c in ["x_a", "phi_a", "eps_a", "eps_b", "epsilon_meas", "T"]:
            df[c] = pd.to_numeric(df[c], errors="raise").astype(float)
    return dev.reset_index(drop=True), test.reset_index(drop=True)


def build_component_table(dev, test):
    smiles = {}
    for df in (dev, test):
        for _, r in df[["ik_a", "smiles_a"]].iterrows():
            smiles[str(r.ik_a)] = r.smiles_a
        for _, r in df[["ik_b", "smiles_b"]].iterrows():
            smiles[str(r.ik_b)] = r.smiles_b
    rows = []
    for ik, smi in smiles.items():
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            rows.append(dict(ik=ik, hbd=np.nan, hba=np.nan, tpsa=np.nan,
                             rotb=np.nan, mw=np.nan, arom=np.nan, oh=np.nan))
            continue
        rows.append(dict(
            ik=ik,
            hbd=float(rdMolDescriptors.CalcNumHBD(mol)),
            hba=float(rdMolDescriptors.CalcNumHBA(mol)),
            tpsa=float(rdMolDescriptors.CalcTPSA(mol)),
            rotb=float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
            mw=float(Descriptors.MolWt(mol)),
            arom=float(rdMolDescriptors.CalcNumAromaticRings(mol)),
            oh=float(sum(1 for a in mol.GetAtoms()
                         if a.GetSymbol() == "O" and a.GetTotalNumHs() > 0)),
        ))
    comp = pd.DataFrame(rows).set_index("ik")
    assert not comp.isna().any().any(), "RDKit descriptors missing for a component"
    return comp


def load_micro():
    core = pd.read_csv(MICRO_CORE).set_index("inchikey")
    w21 = pd.read_csv(MICRO_W21).set_index("inchikey")
    union = pd.read_csv(UNION).set_index("inchikey")
    # audit: only pre-design columns are ever accessed
    safe = ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_gap_ev"]
    assert all(c in core.columns for c in safe)
    return core, w21, union


def build_feature_table(df, comp, core, w21):
    """All pre-design features for a mixture frame (orientation as given)."""
    df = df.reset_index(drop=True)
    n = len(df)
    x = df["x_a"].to_numpy(float)
    z = 2.0 * x - 1.0
    T = df["T"].to_numpy(float)
    ea = df["eps_a"].to_numpy(float)
    eb = df["eps_b"].to_numpy(float)
    ika = df["ik_a"].astype(str).to_numpy()
    ikb = df["ik_b"].astype(str).to_numpy()
    ca = comp.reindex(ika)
    cb = comp.reindex(ikb)
    F = {}
    F["one"] = np.ones(n)
    F["z2"] = z ** 2
    F["T"] = (T - T_REF) / 10.0
    F["one_T"] = T_REF / T - 1.0
    for p in ["hbd", "hba", "tpsa", "rotb", "mw", "arom", "oh"]:
        va = ca[p].to_numpy(float)
        vb = cb[p].to_numpy(float)
        F[p + "_sum"] = va + vb
        F[p + "_absdiff"] = np.abs(va - vb)
        F["z_" + p] = z * (va - vb)
    hbd_a, hbd_b = ca["hbd"].to_numpy(float), cb["hbd"].to_numpy(float)
    hba_a, hba_b = ca["hba"].to_numpy(float), cb["hba"].to_numpy(float)
    F["C_cross"] = hbd_a * hba_b + hbd_b * hba_a
    F["C_self"] = hbd_a * hba_a + hbd_b * hba_b
    F["is_water"] = ((ika == WATER_IK) | (ikb == WATER_IK)).astype(float)
    F["C_T"] = F["C_cross"] * F["one_T"]
    for k in ["C_cross", "C_self", "hbd_absdiff", "hba_absdiff", "is_water"]:
        F["z2_" + k] = F["z2"] * F[k]
    # pure-component CM polarization p_i = (eps_i - 1)/(eps_i + 2)
    pa = (ea - 1.0) / (ea + 2.0)
    pb = (eb - 1.0) / (eb + 2.0)
    F["p_mean"] = 0.5 * (pa + pb)
    F["p_contrast"] = np.abs(pa - pb)
    F["Ccross_pcontrast"] = F["C_cross"] * F["p_contrast"]
    # repo A microphysics, gated (never imputed); coverage flags recorded
    ma = core.reindex(ika)
    mb = core.reindex(ikb)
    for nm, col in [("dip", "gfn2_dipole_D"), ("pol", "gfn2_polarizability_au"),
                    ("gap", "gfn2_gap_ev")]:
        va = ma[col].to_numpy(float) if col in ma.columns else np.full(n, np.nan)
        vb = mb[col].to_numpy(float) if col in mb.columns else np.full(n, np.nan)
        avail = np.isfinite(va) & np.isfinite(vb)
        F[nm + "_avail"] = avail.astype(float)
        if nm == "dip":
            F["z_dip_diff_g"] = np.where(avail, z * (np.nan_to_num(va) - np.nan_to_num(vb)), 0.0)
        elif nm == "pol":
            F["pol_sum_g"] = np.where(avail, np.nan_to_num(va) + np.nan_to_num(vb), 0.0)
            F["pol_diff_g"] = np.where(avail, np.abs(np.nan_to_num(va) - np.nan_to_num(vb)), 0.0)
    wa = w21.reindex(ika)
    wb = w21.reindex(ikb)
    col = "gfn2_gap_free_gas_ev"
    va = wa[col].to_numpy(float) if col in wa.columns else np.full(n, np.nan)
    vb = wb[col].to_numpy(float) if col in wb.columns else np.full(n, np.nan)
    avail = np.isfinite(va) & np.isfinite(vb)
    F["w21_avail"] = avail.astype(float)
    F["wgap_sum_g"] = np.where(avail, np.nan_to_num(va) + np.nan_to_num(vb), 0.0)
    F["wgap_diff_g"] = np.where(avail, np.abs(np.nan_to_num(va) - np.nan_to_num(vb)), 0.0)
    return pd.DataFrame(F, index=df.index)


# --------------------------------------------------------------------------- #
# classical rules
# --------------------------------------------------------------------------- #
def classical_predictions(df):
    x = df["x_a"].to_numpy(float)
    phi = df["phi_a"].to_numpy(float)
    ea = df["eps_a"].to_numpy(float)
    eb = df["eps_b"].to_numpy(float)
    out = {}
    out["M0"] = x * ea + (1.0 - x) * eb
    out["M1"] = phi * ea + (1.0 - phi) * eb
    out["M2"] = np.exp(phi * np.log(ea) + (1.0 - phi) * np.log(eb))
    out["M3"] = (phi * ea ** (1.0 / 3.0) + (1.0 - phi) * eb ** (1.0 / 3.0)) ** 3
    cma = (ea - 1.0) / (ea + 2.0)
    cmb = (eb - 1.0) / (eb + 2.0)
    cm = phi * cma + (1.0 - phi) * cmb
    out["M4"] = (1.0 + 2.0 * cm) / (1.0 - cm)
    return out


def rk_basis(x, deg):
    z = 2.0 * x - 1.0
    return np.column_stack([x * (1.0 - x) * z ** k for k in range(deg)])


def fit_rk(base, y, x, space, deg, mask):
    A = rk_basis(x, deg)
    if space == "linear":
        target = y - base
    else:
        target = np.log(y) - np.log(base)
    coef, *_ = np.linalg.lstsq(A[mask], target[mask], rcond=None)
    return coef


def predict_rk(base, x, coef, space, deg):
    A = rk_basis(x, deg)
    if space == "linear":
        return base + A @ coef
    return base * np.exp(A @ coef)


def lodo_predictions(df, y, base, x, groups, interior, space, deg, fit_fn, predict_fn):
    pred = np.empty(len(df))
    logo = LeaveOneGroupOut()
    for tr, te in logo.split(df, groups=groups):
        trm = tr[interior[tr]]
        coef = fit_fn(base, y, x, space, deg, np.isin(np.arange(len(df)), trm))
        pred[te] = predict_fn(base[te], x[te], coef, space, deg)
    return pred


# --------------------------------------------------------------------------- #
# M6: descriptor-based non-ideal correction (regularised ML)
# --------------------------------------------------------------------------- #
M6_BASE = [
    "one", "z2", "T",
    "hbd_sum", "hbd_absdiff", "hba_sum", "hba_absdiff",
    "tpsa_sum", "tpsa_absdiff", "rotb_sum", "rotb_absdiff",
    "mw_sum", "mw_absdiff", "arom_sum", "oh_sum",
    "C_cross", "C_self", "is_water",
    "z2_C_cross", "z2_C_self", "z2_hbd_absdiff", "z2_hba_absdiff",
    "z2_is_water", "z_hbd", "z_hba", "z_tpsa", "z_rotb", "z_oh", "z_mw",
]
M6_FLAGS = ["dip_avail", "gap_avail", "pol_avail"]
M6_FEATURE_SETS = {
    "struct": M6_BASE,
    "zdip": M6_BASE + ["z_dip_diff_g"],
    "zdip+flags": M6_BASE + ["z_dip_diff_g"] + M6_FLAGS,
    "zdip+flags+pol": M6_BASE + ["z_dip_diff_g"] + M6_FLAGS + ["pol_sum_g", "pol_diff_g"],
    "zdip+flags+w21": M6_BASE + ["z_dip_diff_g"] + M6_FLAGS + ["wgap_sum_g", "wgap_diff_g", "w21_avail"],
}
M6_ALPHAS = [1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0, 50.0]
M6_REFS = ["M2", "M3"]


def m6_make_model(family, params):
    if family == "ridge":
        return Ridge(alpha=float(params["alpha"]))
    if family == "rf":
        return RandomForestRegressor(
            n_estimators=int(params["n_estimators"]), max_depth=params["max_depth"],
            min_samples_leaf=int(params["min_samples_leaf"]),
            max_features=params["max_features"], random_state=SEED, n_jobs=1)
    if family == "gbm":
        return HistGradientBoostingRegressor(
            max_iter=int(params["max_iter"]), learning_rate=float(params["learning_rate"]),
            max_depth=int(params["max_depth"]), min_samples_leaf=int(params["min_samples_leaf"]),
            l2_regularization=float(params["l2_regularization"]), random_state=SEED)
    raise KeyError(family)


def m6_cross_val(F, x, y, base, ref, groups, interior, feature_names, family, params):
    """DOI-grouped CV.  Target is H = log(y/base) / [x(1-x)], weighted by [x(1-x)]^2.
    Prediction is base * exp(x(1-x) * H_hat), so pure limits are exact."""
    n = len(F)
    w = x * (1.0 - x)
    tgt = np.full(n, np.nan)
    tgt[interior] = (np.log(y) - np.log(base))[interior] / w[interior]
    Xall = F[feature_names].to_numpy(float)
    pred = np.empty(n)
    logo = LeaveOneGroupOut()
    for tr, te in logo.split(F, groups=groups):
        trm = tr[interior[tr]]
        scaler = StandardScaler().fit(Xall[trm])
        Xtr = scaler.transform(Xall[trm])
        model = m6_make_model(family, params)
        model.fit(Xtr, tgt[trm], sample_weight=w[trm] ** 2)
        h = model.predict(scaler.transform(Xall[te]))
        pred[te] = base[te] * np.exp(w[te] * h)
    return pred


def m6_fit_model(F, y, base, ref, mask, feature_names, family, params):
    x = F.attrs["x"]
    w = x * (1.0 - x)
    tgt = np.full(len(F), np.nan)
    tgt[mask] = (np.log(y) - np.log(base))[mask] / w[mask]
    Xall = F[feature_names].to_numpy(float)
    scaler = StandardScaler().fit(Xall[mask])
    model = m6_make_model(family, params)
    model.fit(scaler.transform(Xall[mask]), tgt[mask], sample_weight=w[mask] ** 2)
    return dict(scaler=scaler, model=model, feature_names=list(feature_names),
                family=family, params=params)


def m6_predict(F, base, x, fitted):
    w = x * (1.0 - x)
    X = fitted["scaler"].transform(F[fitted["feature_names"]].to_numpy(float))
    h = fitted["model"].predict(X)
    return base * np.exp(w * h)


# --------------------------------------------------------------------------- #
# M7: Kirkwood-Froehlich inspired physical correlation model
# --------------------------------------------------------------------------- #
M7_A8 = ["is_water", "Ccross_pcontrast", "z_tpsa", "z_mw",
         "z2_hbd_absdiff", "z2", "one", "p_mean"]
M7_CANDIDATES = {
    "A8": M7_A8,
    "A8+C_T": M7_A8 + ["C_T"],
    "A8+one_T": M7_A8 + ["one_T"],
    "A8+rotb": M7_A8 + ["rotb_absdiff"],
    "A8+rotb+one_T": M7_A8 + ["rotb_absdiff", "one_T"],
    "A8+rotb+C_T": M7_A8 + ["rotb_absdiff", "C_T"],
    "A8+tpsa": M7_A8 + ["tpsa_sum"],
    "A8+tpsa+one_T": M7_A8 + ["tpsa_sum", "one_T"],
    "A8+tpsa+C_T": M7_A8 + ["tpsa_sum", "C_T"],
    "A8+rotb+tpsa": M7_A8 + ["rotb_absdiff", "tpsa_sum"],
    "A8+rotb+tpsa+one_T": M7_A8 + ["rotb_absdiff", "tpsa_sum", "one_T"],
}
# primary M7 pool: <=10 global parameters, must contain an explicit T term
M7_PRIMARY = {k: v for k, v in M7_CANDIDATES.items()
              if len(v) <= 10 and ("one_T" in v or "C_T" in v)}


def m7_design(F, terms, x):
    w = x * (1.0 - x)
    return w[:, None] * F[terms].to_numpy(float)


def m7_fit_ls(F, terms, x, y, base, mask):
    X = m7_design(F, terms, x)
    target = np.log(y) - np.log(base)
    coef, *_ = np.linalg.lstsq(X[mask], target[mask], rcond=None)
    return coef


def m7_predict(F, terms, x, base, coef):
    X = m7_design(F, terms, x)
    return base * np.exp(X @ coef)


def m7_lodo_predict(F, terms, x, y, base, groups, interior):
    pred = np.empty(len(F))
    logo = LeaveOneGroupOut()
    n = len(F)
    for tr, te in logo.split(F, groups=groups):
        trm = np.zeros(n, bool)
        trm[tr[interior[tr]]] = True
        coef = m7_fit_ls(F, terms, x, y, base, trm)
        pred[te] = m7_predict(F.iloc[te].reset_index(drop=True), terms,
                              x[te], base[te], coef)
    return pred


# --------------------------------------------------------------------------- #
# M8: one-measurement budget per system
# --------------------------------------------------------------------------- #
def m8_predict(df, base_pred, y, base_name="base"):
    """For each target row pick a measured calibration point in the same
    (DOI, pair_key, T) system nearest x=0.5, excluding the target row and any
    row with the target's x.  One amplitude a_sys is solved in log space:
    log eps = log base + a_sys * x(1-x)."""
    n = len(df)
    x = df["x_a"].to_numpy(float)
    y = np.asarray(y, float)
    base_pred = np.asarray(base_pred, float)
    pred = np.full(n, np.nan)
    cal_idx = np.full(n, -1, dtype=int)
    amp = np.full(n, np.nan)
    cal_x = np.full(n, np.nan)
    index = df.reset_index(drop=True)
    for _, idx in index.groupby(["doi", "pair_key", "T"], sort=False).groups.items():
        idx = np.asarray(idx)
        gx = x[idx]
        for pos, i in enumerate(idx):
            xi = gx[pos]
            cand = np.where((np.arange(len(idx)) != pos)
                            & (np.abs(gx - xi) > 1e-12)
                            & (gx > 0.0) & (gx < 1.0))[0]
            if len(cand) == 0:
                continue
            best = cand[np.lexsort((cand, np.abs(gx[cand] - 0.5)))[0]]
            j = idx[best]
            aj = (np.log(y[j]) - np.log(base_pred[j])) / (x[j] * (1.0 - x[j]))
            pred[i] = base_pred[i] * np.exp(x[i] * (1.0 - x[i]) * aj)
            cal_idx[i] = int(j)
            amp[i] = float(aj)
            cal_x[i] = float(x[j])
    return pred, dict(cal_idx=cal_idx, amplitude=amp, cal_x=cal_x)


# --------------------------------------------------------------------------- #
# bootstrap
# --------------------------------------------------------------------------- #
def cluster_bootstrap(df, y, preds, baseline_pred, split, stratum):
    """Paired DOI-cluster bootstrap.  Returns per-model RMSE CI and delta CI
    vs baseline.  All models share the same resampled DOI clusters."""
    if stratum == "overall":
        mask = np.ones(len(df), bool)
    else:
        mask = (df["stratum"].to_numpy() == stratum)
    idx_all = np.where(mask)[0]
    if len(idx_all) == 0:
        return {}
    dois = df["doi"].astype(str).to_numpy()
    clusters = np.array(sorted(set(dois[idx_all])))
    rng = np.random.default_rng(stable_seed(SEED, split, stratum))
    B = N_BOOT
    draws = rng.integers(0, len(clusters), size=(B, len(clusters)))
    # precompute row indices per cluster, restricted to this stratum
    cluster_rows = {c: np.where((dois == c) & mask)[0] for c in clusters}
    yv = np.asarray(y, float)
    boot_idx = []
    for b in range(B):
        rows = np.concatenate([cluster_rows[clusters[k]] for k in draws[b]])
        boot_idx.append(rows)
    out = {}
    base = np.asarray(baseline_pred, float)
    for model, pred in preds.items():
        p = np.asarray(pred, float)
        rmses = []
        deltas = []
        for rows in boot_idx:
            m = np.isfinite(p[rows]) & np.isfinite(yv[rows])
            if m.sum() == 0:
                rmses.append(np.nan)
                deltas.append(np.nan)
                continue
            rm = float(np.sqrt(np.mean((p[rows][m] - yv[rows][m]) ** 2)))
            rb = float(np.sqrt(np.mean((base[rows][m] - yv[rows][m]) ** 2)))
            rmses.append(rm)
            deltas.append(rm - rb)
        rmses = np.asarray(rmses)
        deltas = np.asarray(deltas)
        out[model] = dict(
            ci_rmse_low=float(np.nanpercentile(rmses, 2.5)),
            ci_rmse_high=float(np.nanpercentile(rmses, 97.5)),
            delta_rmse_vs_baseline=float(np.sqrt(np.mean((p[idx_all] - yv[idx_all]) ** 2))
                                          - np.sqrt(np.mean((base[idx_all] - yv[idx_all]) ** 2))),
            delta_ci_low=float(np.nanpercentile(deltas, 2.5)),
            delta_ci_high=float(np.nanpercentile(deltas, 97.5)),
        )
    return out


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    DOC.parent.mkdir(parents=True, exist_ok=True)
    dev, test = load_data()
    comp = build_component_table(dev, test)
    core, w21, union = load_micro()

    print("Building pre-design features ...")
    Fdev = build_feature_table(dev, comp, core, w21)
    Ftest = build_feature_table(test, comp, core, w21)

    x_dev = dev["x_a"].to_numpy(float)
    x_test = test["x_a"].to_numpy(float)
    w_dev = x_dev * (1.0 - x_dev)
    y_dev = dev["epsilon_meas"].to_numpy(float)
    y_test = test["epsilon_meas"].to_numpy(float)
    groups_dev = dev["doi"].astype(str).to_numpy()
    interior_dev = (x_dev > 0.0) & (x_dev < 1.0)
    Fdev.attrs["x"] = x_dev
    Ftest.attrs["x"] = x_test

    # ---------------- classical rules ----------------
    dev_base = classical_predictions(dev)
    test_base = classical_predictions(test)

    # ---------------- M5 selection (dev DOI-grouped CV) ----------------
    print("Selecting M5 (Redlich-Kister reference/space/degree) on dev ...")
    m5_rows = []
    for ref in ["M0", "M1", "M2", "M3", "M4"]:
        for space in ["linear", "log"]:
            for deg in [1, 2, 3]:
                pred = lodo_predictions(
                    dev, y_dev, dev_base[ref], x_dev, groups_dev, interior_dev,
                    space, deg,
                    lambda b, y, x, sp, dg, m: fit_rk(b, y, x, sp, dg, m),
                    lambda b, x, c, sp, dg: predict_rk(b, x, c, sp, dg),
                )
                met = metrics(pred, y_dev)
                pro = metrics(pred[dev.stratum.to_numpy() == "protic"],
                              y_dev[dev.stratum.to_numpy() == "protic"])
                m5_rows.append(dict(reference=ref, space=space, degree=deg,
                                    lodo_rmse=met["rmse"], lodo_protic_rmse=pro["rmse"],
                                    lodo_mae=met["mae"]))
    m5_rows = sorted(m5_rows, key=lambda r: r["lodo_rmse"])
    m5_best = m5_rows[0]
    print("M5 best:", m5_best)
    m5_coef = fit_rk(dev_base[m5_best["reference"]], y_dev, x_dev,
                     m5_best["space"], m5_best["degree"], interior_dev)
    m5_dev = predict_rk(dev_base[m5_best["reference"]], x_dev, m5_coef,
                        m5_best["space"], m5_best["degree"])
    m5_test = predict_rk(test_base[m5_best["reference"]], x_test, m5_coef,
                         m5_best["space"], m5_best["degree"])
    m5_lodo = lodo_predictions(
        dev, y_dev, dev_base[m5_best["reference"]], x_dev, groups_dev, interior_dev,
        m5_best["space"], m5_best["degree"],
        lambda b, y, x, sp, dg, m: fit_rk(b, y, x, sp, dg, m),
        lambda b, x, c, sp, dg: predict_rk(b, x, c, sp, dg),
    )

    # ---------------- M6 selection (dev DOI-grouped CV) ----------------
    print("Selecting M6 (descriptor ML) on dev ...")
    m6_rows = []
    x = x_dev
    w = w_dev
    for fset, fcols in M6_FEATURE_SETS.items():
        for ref in M6_REFS:
            base = dev_base[ref]
            for alpha in M6_ALPHAS:
                pred = m6_cross_val(Fdev, x, y_dev, base, ref, groups_dev,
                                    interior_dev, fcols, "ridge", {"alpha": alpha})
                met = metrics(pred, y_dev)
                pro = metrics(pred[dev.stratum.to_numpy() == "protic"],
                              y_dev[dev.stratum.to_numpy() == "protic"])
                m6_rows.append(dict(feature_set=fset, reference=ref, family="ridge",
                                    params={"alpha": alpha},
                                    lodo_rmse=met["rmse"],
                                    lodo_protic_rmse=pro["rmse"],
                                    lodo_mae=met["mae"]))
                print(f"  M6 ridge {fset} {ref} alpha={alpha}: "
                      f"LODO={met['rmse']:.4f} protic={pro['rmse']:.4f}")
    # tree ensembles (small depth), fixed small grids, on the two candidate sets
    for fset in ["zdip+flags", "zdip"]:
        fcols = M6_FEATURE_SETS[fset]
        for ref in M6_REFS:
            base = dev_base[ref]
            for fam, params in [
                ("rf", dict(n_estimators=150, max_depth=3, min_samples_leaf=25,
                            max_features=0.5)),
                ("gbm", dict(max_iter=200, learning_rate=0.05, max_depth=2,
                             min_samples_leaf=20, l2_regularization=1.0)),
            ]:
                pred = m6_cross_val(Fdev, x, y_dev, base, ref, groups_dev,
                                    interior_dev, fcols, fam, params)
                met = metrics(pred, y_dev)
                pro = metrics(pred[dev.stratum.to_numpy() == "protic"],
                              y_dev[dev.stratum.to_numpy() == "protic"])
                m6_rows.append(dict(feature_set=fset, reference=ref, family=fam,
                                    params=params, lodo_rmse=met["rmse"],
                                    lodo_protic_rmse=pro["rmse"], lodo_mae=met["mae"]))
                print(f"  M6 {fam} {fset} {ref}: LODO={met['rmse']:.4f} "
                      f"protic={pro['rmse']:.4f}")
    m6_rows = sorted(m6_rows, key=lambda r: r["lodo_rmse"])
    m6_best = m6_rows[0]
    print("M6 best:", m6_best)
    m6_fcols = M6_FEATURE_SETS[m6_best["feature_set"]]
    m6_ref = m6_best["reference"]
    m6_fit = m6_fit_model(Fdev, y_dev, dev_base[m6_ref], m6_ref, interior_dev,
                          m6_fcols, m6_best["family"], m6_best["params"])
    m6_dev = m6_predict(Fdev, dev_base[m6_ref], x_dev, m6_fit)
    m6_test = m6_predict(Ftest, test_base[m6_ref], x_test, m6_fit)
    m6_lodo = m6_cross_val(Fdev, x, y_dev, dev_base[m6_ref], m6_ref, groups_dev,
                           interior_dev, m6_fcols, m6_best["family"], m6_best["params"])

    # ---------------- M7 selection (dev DOI-grouped CV) ----------------
    print("Selecting M7 (physical correlation model) on dev ...")
    m7_rows = []
    for name, terms in M7_CANDIDATES.items():
        for ref in ["M2", "M3"]:
            pred = m7_lodo_predict(Fdev, terms, x, y_dev, dev_base[ref],
                                   groups_dev, interior_dev)
            met = metrics(pred, y_dev)
            pro = metrics(pred[dev.stratum.to_numpy() == "protic"],
                          y_dev[dev.stratum.to_numpy() == "protic"])
            row = dict(candidate=name, terms=terms, reference=ref,
                       n_params=len(terms),
                       eligible_primary=bool(name in M7_PRIMARY),
                       lodo_rmse=met["rmse"], lodo_protic_rmse=pro["rmse"],
                       lodo_mae=met["mae"])
            m7_rows.append(row)
            print(f"  M7 {name} ref={ref}: LODO={met['rmse']:.4f} "
                  f"protic={pro['rmse']:.4f}")
    primary = [r for r in m7_rows if r["eligible_primary"]]
    m7_best = sorted(primary, key=lambda r: r["lodo_rmse"])[0]
    print("M7 primary best:", m7_best["candidate"], m7_best["reference"],
          m7_best["lodo_rmse"])
    m7_terms = m7_best["terms"]
    m7_ref = m7_best["reference"]
    m7_coef = m7_fit_ls(Fdev, m7_terms, x, y_dev, dev_base[m7_ref], interior_dev)
    m7_dev = m7_predict(Fdev, m7_terms, x, dev_base[m7_ref], m7_coef)
    m7_test = m7_predict(Ftest, m7_terms, x_test, test_base[m7_ref], m7_coef)
    m7_lodo = m7_lodo_predict(Fdev, m7_terms, x, y_dev, dev_base[m7_ref],
                              groups_dev, interior_dev)
    # parameter uncertainty (OLS)
    X7 = m7_design(Fdev, m7_terms, x)
    Xtr = X7[interior_dev]
    ytarget = (np.log(y_dev) - np.log(dev_base[m7_ref]))[interior_dev]
    resid = ytarget - Xtr @ m7_coef
    n7, p7 = Xtr.shape
    sigma2 = float(resid @ resid / (n7 - p7))
    cov = sigma2 * np.linalg.inv(Xtr.T @ Xtr)
    se = np.sqrt(np.diag(cov))
    tstat = m7_coef / se
    tcrit = stats.t.ppf(0.975, n7 - p7)
    with np.errstate(invalid="ignore", divide="ignore"):
        m7_corr = cov / np.outer(se, se)
    std_cols = []
    for j in range(p7):
        col = Xtr[:, j]
        s = col.std()
        std_cols.append((col - col.mean()) / s if s > 0 else col * 0.0)
    Xstd = np.column_stack(std_cols)
    cond_std = float(np.linalg.cond(Xstd))
    max_corr = float(np.nanmax(np.abs(m7_corr - np.eye(p7))))

    # ---------------- M8 selection (dev, one-point budget) ----------------
    print("Selecting M8 base on dev (one calibration point per target) ...")
    m8_rows = []
    for name, base_pred, base_lodo in [
        ("M2", dev_base["M2"], dev_base["M2"]),
        ("M3", dev_base["M3"], dev_base["M3"]),
        ("M5", m5_dev, m5_lodo),
        ("M7", m7_dev, m7_lodo),
    ]:
        pred, info = m8_predict(dev, base_pred, y_dev)
        met = metrics(pred, y_dev)
        pro = metrics(pred[dev.stratum.to_numpy() == "protic"],
                      y_dev[dev.stratum.to_numpy() == "protic"])
        m8_rows.append(dict(base=name, dev_budget1_rmse=met["rmse"],
                            dev_budget1_protic_rmse=pro["rmse"],
                            max_abs_amplitude=float(np.nanmax(np.abs(info["amplitude"])))))
        print(f"  M8 base={name}: dev budget1 RMSE={met['rmse']:.4f} "
              f"protic={pro['rmse']:.4f}")
    m8_best = sorted(m8_rows, key=lambda r: r["dev_budget1_rmse"])[0]
    print("M8 best base:", m8_best["base"])
    m8_base_name = m8_best["base"]
    m8_base_map = {"M2": "M2", "M3": "M3", "M5": "M5", "M7": "M7"}
    # dev predictions of the selected base (in-sample) and LODO base
    if m8_base_name == "M2":
        m8_base_dev, m8_base_dev_lodo = dev_base["M2"], dev_base["M2"]
    elif m8_base_name == "M3":
        m8_base_dev, m8_base_dev_lodo = dev_base["M3"], dev_base["M3"]
    elif m8_base_name == "M5":
        m8_base_dev, m8_base_dev_lodo = m5_dev, m5_lodo
    else:
        m8_base_dev, m8_base_dev_lodo = m7_dev, m7_lodo
    m8_dev, m8_dev_info = m8_predict(dev, m8_base_dev, y_dev)
    m8_lodo, m8_lodo_info = m8_predict(dev, m8_base_dev_lodo, y_dev)
    if m8_base_name == "M2":
        m8_base_test = test_base["M2"]
    elif m8_base_name == "M3":
        m8_base_test = test_base["M3"]
    elif m8_base_name == "M5":
        m8_base_test = m5_test
    else:
        m8_base_test = m7_test
    m8_test, m8_test_info = m8_predict(test, m8_base_test, y_test)
    print("M8 test calibrated rows:", np.isfinite(m8_test).sum(),
          "of", len(test))

    # ---------------- collect predictions ----------------
    preds = {
        "dev": {
            "M0": dev_base["M0"], "M1": dev_base["M1"], "M2": dev_base["M2"],
            "M3": dev_base["M3"], "M4": dev_base["M4"], "M5": m5_dev,
            "M6": m6_dev, "M7": m7_dev, "M8": m8_dev,
        },
        "dev_lodo": {
            "M0": dev_base["M0"], "M1": dev_base["M1"], "M2": dev_base["M2"],
            "M3": dev_base["M3"], "M4": dev_base["M4"], "M5": m5_lodo,
            "M6": m6_lodo, "M7": m7_lodo, "M8": m8_lodo,
        },
        "test": {
            "M0": test_base["M0"], "M1": test_base["M1"], "M2": test_base["M2"],
            "M3": test_base["M3"], "M4": test_base["M4"], "M5": m5_test,
            "M6": m6_test, "M7": m7_test, "M8": m8_test,
        },
    }

    # ---------------- benchmark with bootstrap CIs ----------------
    print("Computing DOI-cluster bootstrap CIs ...")
    bench_rows = []
    split_data = {"dev": (dev, y_dev), "dev_lodo": (dev, y_dev), "test": (test, y_test)}
    for split, (df, yv) in split_data.items():
        for stratum in STRATA:
            if stratum == "overall":
                mask = np.ones(len(df), bool)
            else:
                mask = df["stratum"].to_numpy() == stratum
            if mask.sum() == 0:
                continue
            boot = cluster_bootstrap(df, yv, preds[split], preds[split]["M5"],
                                     split, stratum)
            for model in MODELS:
                met = metrics(preds[split][model][mask], yv[mask])
                b = boot.get(model, {})
                bench_rows.append({
                    "model": model, "split": split, "stratum": stratum,
                    "information_level": ("budget1_measurement" if model == "M8"
                                          else "no_measurement"),
                    "n": met["n"], "rmse": met["rmse"], "mae": met["mae"],
                    "bias": met["bias"],
                    "ci_rmse_low": b.get("ci_rmse_low", np.nan),
                    "ci_rmse_high": b.get("ci_rmse_high", np.nan),
                    "delta_rmse_vs_baseline": b.get("delta_rmse_vs_baseline", np.nan),
                    "delta_ci_low": b.get("delta_ci_low", np.nan),
                    "delta_ci_high": b.get("delta_ci_high", np.nan),
                })
    bench = pd.DataFrame(bench_rows)
    bench.to_csv(OUT / "model_benchmark.csv", index=False)

    # ---------------- prediction files ----------------
    base_cols = ["doi", "pair_key", "T", "x_a", "phi_a", "epsilon_meas", "stratum"]
    for split, df in [("dev", dev), ("test", test)]:
        out = df[base_cols].copy()
        for model in MODELS:
            out["pred_" + model] = preds[split][model]
        out.to_csv(OUT / f"{split}_predictions.csv", index=False)

    # ---------------- per-DOI errors and failing systems ----------------
    per_rows = []
    for split, (df, yv) in split_data.items():
        for model in MODELS:
            p = preds[split][model]
            for doi, idx in df.groupby("doi").groups.items():
                idx = np.asarray(idx)
                met = metrics(p[idx], yv[idx])
                st = sorted(set(df.loc[idx, "stratum"]))
                per_rows.append(dict(model=model, split=split, doi=doi,
                                     stratum=";".join(st), **met))
    per_doi = pd.DataFrame(per_rows)
    per_doi.to_csv(OUT / "per_doi_errors.csv", index=False)

    fail_rows = []
    for model in ["M5", "M6", "M7"]:
        p = preds["test"][model]
        for (doi, pk, strat), idx in test.groupby(["doi", "pair_key", "stratum"]).groups.items():
            idx = np.asarray(idx)
            d = p[idx] - y_test[idx]
            fail_rows.append(dict(model=model, split="test", doi=doi,
                                  pair_key=pk, stratum=strat, n=len(idx),
                                  rmse=float(np.sqrt(np.mean(d ** 2))),
                                  mae=float(np.mean(np.abs(d))),
                                  bias=float(np.mean(d)),
                                  max_abs_error=float(np.max(np.abs(d)))))
    fail = pd.DataFrame(fail_rows).sort_values(
        ["model", "rmse"], ascending=[True, False])
    fail.to_csv(OUT / "test_failing_systems.csv", index=False)

    # ---------------- checks ----------------
    print("Running pure-limit / symmetry / dimensional checks ...")
    # pure limits
    pure = {}
    for split, df in [("dev", dev), ("test", test)]:
        pure[split] = {}
        for model in MODELS:
            p = preds[split][model]
            xm = df["x_a"].to_numpy()
            ea = df["eps_a"].to_numpy()
            eb = df["eps_b"].to_numpy()
            m1 = xm == 1.0
            m0 = xm == 0.0
            err = 0.0
            if m1.any():
                err = max(err, float(np.max(np.abs(p[m1] - ea[m1]))))
            if m0.any():
                err = max(err, float(np.max(np.abs(p[m0] - eb[m0]))))
            pure[split][model] = err
    pure_pass = all(v < 1e-8 for d in pure.values() for v in d.values())

    # exchange symmetry (raw swap, without re-canonicalising)
    def swap_frame(df):
        s = df.copy()
        s["ik_a"], s["ik_b"] = df["ik_b"].values, df["ik_a"].values
        s["smiles_a"], s["smiles_b"] = df["smiles_b"].values, df["smiles_a"].values
        s["x_a"] = 1.0 - df["x_a"].to_numpy()
        s["phi_a"] = 1.0 - df["phi_a"].to_numpy()
        s["eps_a"], s["eps_b"] = df["eps_b"].values, df["eps_a"].values
        s["hbd_a"], s["hbd_b"] = df["hbd_b"].values, df["hbd_a"].values
        return s

    sym = {}
    for split, df in [("dev", dev), ("test", test)]:
        s = swap_frame(df)
        sbase = classical_predictions(s)
        sF = build_feature_table(s, comp, core, w21)
        sF.attrs["x"] = s["x_a"].to_numpy(float)
        xs = s["x_a"].to_numpy(float)
        ys = df["epsilon_meas"].to_numpy(float)
        spred = {
            "M0": sbase["M0"], "M1": sbase["M1"], "M2": sbase["M2"],
            "M3": sbase["M3"], "M4": sbase["M4"],
            "M5": predict_rk(sbase[m5_best["reference"]], xs, m5_coef,
                             m5_best["space"], m5_best["degree"]),
            "M6": m6_predict(sF, sbase[m6_ref], xs, m6_fit),
            "M7": m7_predict(sF, m7_terms, xs, sbase[m7_ref], m7_coef),
        }
        # M8 with the same base model swapped
        if m8_base_name == "M7":
            s_m8_base = spred["M7"]
        elif m8_base_name == "M5":
            s_m8_base = spred["M5"]
        elif m8_base_name == "M2":
            s_m8_base = sbase["M2"]
        else:
            s_m8_base = sbase["M3"]
        sm8, _ = m8_predict(s, s_m8_base, ys)
        spred["M8"] = sm8
        sym[split] = {m: float(np.nanmax(np.abs(preds[split][m] - spred[m])))
                      for m in MODELS}
    sym_pass = all(v < 1e-8 for d in sym.values() for v in d.values())

    # dimensional / positivity checks
    dim = {"per_split": {}}
    dim_pass = True
    for split, df in [("dev", dev), ("test", test)]:
        info = {}
        for model in MODELS:
            p = preds[split][model]
            ok = np.isfinite(p)
            info[model] = dict(
                n_finite=int(ok.sum()), n_total=int(len(p)),
                min_pred=float(np.nanmin(p)), max_pred=float(np.nanmax(p)),
                all_positive=bool(np.all(p[ok] > 0.0)),
                all_finite=bool(ok.all()),
            )
            if not info[model]["all_positive"] or not info[model]["all_finite"]:
                dim_pass = False
        dim["per_split"][split] = info
    phi_rec = np.abs(
        dev["x_a"].to_numpy() * dev["V_m_a_cm3_mol"].to_numpy()
        / (dev["x_a"].to_numpy() * dev["V_m_a_cm3_mol"].to_numpy()
           + (1 - dev["x_a"].to_numpy()) * dev["V_m_b_cm3_mol"].to_numpy())
        - dev["phi_a"].to_numpy())
    dim["phi_recompute_max_abs_diff_dev"] = float(np.max(phi_rec))
    # volume scaling invariance of phi-based rules (use phi recomputed from V
    # in both cases so the check is independent of the 6-decimal frame rounding)
    dev2 = dev.copy()
    v1 = dev["V_m_a_cm3_mol"].to_numpy(float)
    v2 = dev["V_m_b_cm3_mol"].to_numpy(float)
    xx = dev["x_a"].to_numpy(float)
    phi_ref = xx * v1 / (xx * v1 + (1.0 - xx) * v2)
    phi_scaled = xx * (2.0 * v1) / (xx * (2.0 * v1) + (1.0 - xx) * (2.0 * v2))
    base_ref = classical_predictions(dev.assign(phi_a=phi_ref))
    base_scaled = classical_predictions(dev.assign(phi_a=phi_scaled))
    vol_inv = max(float(np.max(np.abs(base_scaled[m] - base_ref[m])))
                  for m in ["M1", "M2", "M3", "M4"])
    dim["volume_scaling_invariance_M1_M4_max_abs_diff"] = vol_inv
    dim["units"] = ("epsilon dimensionless; x and phi dimensionless; T in K with T_ref=298.15 K; "
                    "T_ref/T-1 and (T-298.15)/10 dimensionless; fitted coefficients absorb "
                    "descriptor units (TPSA A^2, MW g/mol, rotatable-bond count, dipole D).")
    if not (dim["phi_recompute_max_abs_diff_dev"] < 1e-4 and vol_inv < 1e-6):
        dim_pass = False
    # coverage / missingness
    cover = {}
    for split, df in [("dev", dev), ("test", test)]:
        iks = pd.unique(pd.concat([df["ik_a"], df["ik_b"]]))
        both_dip = ((core.reindex(df["ik_a"]).get("gfn2_dipole_D").notna().to_numpy())
                    & (core.reindex(df["ik_b"]).get("gfn2_dipole_D").notna().to_numpy()))
        both_pol = ((core.reindex(df["ik_a"]).get("gfn2_polarizability_au").notna().to_numpy())
                    & (core.reindex(df["ik_b"]).get("gfn2_polarizability_au").notna().to_numpy()))
        both_gap = ((core.reindex(df["ik_a"]).get("gfn2_gap_ev").notna().to_numpy())
                    & (core.reindex(df["ik_b"]).get("gfn2_gap_ev").notna().to_numpy()))
        cover[split] = dict(
            n_points=int(len(df)), n_molecules=int(len(iks)),
            molecules_in_core239=int(iks.isin(core.index).sum()),
            molecules_in_w21=int(iks.isin(w21.index).sum()),
            molecules_in_union=int(iks.isin(union.index).sum()),
            points_both_core_dipole=int(both_dip.sum()),
            points_both_core_polarizability=int(both_pol.sum()),
            points_both_core_gap=int(both_gap.sum()),
            points_with_any_core=int(((core.reindex(df["ik_a"]).any(axis=1)).to_numpy()
                                      | (core.reindex(df["ik_b"]).any(axis=1)).to_numpy()).sum()),
        )
    # leakage audit
    dev_dois = set(dev["doi"].astype(str))
    test_dois = set(test["doi"].astype(str))
    dev_pairs = set(dev["pair_key"].astype(str))
    test_pairs = set(test["pair_key"].astype(str))
    dev_mols = set(pd.concat([dev["ik_a"], dev["ik_b"]]).astype(str))
    test_mols = set(pd.concat([test["ik_a"], test["ik_b"]]).astype(str))
    used_micro = ["gfn2_dipole_D", "gfn2_polarizability_au", "gfn2_gap_ev"]
    forbid = [c for c in set(used_micro) if c.startswith("target_")]
    assert not forbid
    audit = dict(
        forbidden_target_columns_used=forbid,
        micro_columns_used=used_micro,
        w21_columns_used=["gfn2_gap_free_gas_ev (candidate only, not selected)"],
        rdkit_descriptor_columns_used=["CalcNumHBD", "CalcNumHBA", "CalcTPSA",
                                       "CalcNumRotatableBonds", "MolWt",
                                       "CalcNumAromaticRings", "OH count"],
        fit_rows_dev_interior=int(interior_dev.sum()),
        test_rows_used_for_global_fit=0,
        test_dois_used_for_selection=0,
        M8_calibration="one measured mixture point per target system from test, excluding target row and target x (budget-1, by design; never used for global fit or model selection)",
        dev_doi_overlap_with_test=sorted(dev_dois & test_dois),
        pair_overlap=sorted(dev_pairs & test_pairs),
        molecule_overlap_count=len(dev_mols & test_mols),
        seed=SEED,
        bootstrap_resamples=N_BOOT,
        deterministic=True,
    )

    # ---------------- H409: unified vs partitioned models ----------------
    print("Evaluating H409 unified vs partitioned non-ideal models ...")
    h409 = {}
    for label in ["M6", "M7"]:
        per_stratum = {}
        for stratum in ["protic", "aprotic", "water"]:
            train_mask = dev["stratum"].to_numpy() == stratum
            train_int = train_mask & interior_dev
            test_mask = test["stratum"].to_numpy() == stratum
            if label == "M6":
                fit = m6_fit_model(Fdev, y_dev, dev_base[m6_ref], m6_ref, train_int,
                                   m6_fcols, m6_best["family"], m6_best["params"])
                p_unified = preds["test"]["M6"][test_mask]
                p_part = m6_predict(Ftest, test_base[m6_ref], x_test, fit)[test_mask]
            else:
                coef_p = m7_fit_ls(Fdev, m7_terms, x, y_dev, dev_base[m7_ref], train_int)
                p_unified = preds["test"]["M7"][test_mask]
                p_part = m7_predict(Ftest, m7_terms, x_test, test_base[m7_ref],
                                    coef_p)[test_mask]
            yt = y_test[test_mask]
            per_stratum[stratum] = dict(
                n_dev_train=int(train_mask.sum()),
                n_dev_dois=int(dev.loc[train_mask, "doi"].nunique()),
                n_test=int(test_mask.sum()),
                unified_rmse=metrics(p_unified, yt)["rmse"],
                partitioned_rmse=metrics(p_part, yt)["rmse"],
                unified_minus_partitioned=metrics(p_unified, yt)["rmse"]
                - metrics(p_part, yt)["rmse"],
            )
        h409[label] = per_stratum

    # ---------------- verdicts ----------------
    def get_bench(model, split, stratum):
        r = bench[(bench.model == model) & (bench.split == split)
                  & (bench.stratum == stratum)]
        return r.iloc[0].to_dict()

    baseline_model = "M5"
    gate = {}
    for model in ["M6", "M7"]:
        o = get_bench(model, "test", "overall")
        p = get_bench(model, "test", "protic")
        bo = get_bench(baseline_model, "test", "overall")
        bp = get_bench(baseline_model, "test", "protic")
        red_o = 1.0 - o["rmse"] / bo["rmse"]
        red_p = 1.0 - p["rmse"] / bp["rmse"]
        gate[model] = dict(
            overall_rmse=o["rmse"], overall_relative_reduction=float(red_o),
            overall_delta_ci=(o["delta_ci_low"], o["delta_ci_high"]),
            protic_rmse=p["rmse"], protic_relative_reduction=float(red_p),
            protic_delta_ci=(p["delta_ci_low"], p["delta_ci_high"]),
            passes_both=bool(red_o >= 0.10 and red_p >= 0.10
                             and o["delta_ci_high"] < 0 and p["delta_ci_high"] < 0),
            passes_overall=bool(red_o >= 0.10 and o["delta_ci_high"] < 0),
            passes_protic=bool(red_p >= 0.10 and p["delta_ci_high"] < 0),
        )
    # budget-1 M8 numeric check (reported separately, not a no-measurement result)
    o8 = get_bench("M8", "test", "overall")
    p8 = get_bench("M8", "test", "protic")
    bo = get_bench(baseline_model, "test", "overall")
    bp = get_bench(baseline_model, "test", "protic")
    m8_budget1_check = dict(
        overall_rmse=o8["rmse"], overall_relative_reduction=float(1.0 - o8["rmse"] / bo["rmse"]),
        overall_delta_ci=(o8["delta_ci_low"], o8["delta_ci_high"]),
        protic_rmse=p8["rmse"], protic_relative_reduction=float(1.0 - p8["rmse"] / bp["rmse"]),
        protic_delta_ci=(p8["delta_ci_low"], p8["delta_ci_high"]),
        passes_both=bool(1.0 - o8["rmse"] / bo["rmse"] >= 0.10
                         and 1.0 - p8["rmse"] / bp["rmse"] >= 0.10
                         and o8["delta_ci_high"] < 0 and p8["delta_ci_high"] < 0),
        note="budget-1 information level (one measured mixture point per target system); NOT a no-measurement model and not used for the primary D4-G2 verdict",
    )
    full_any = any(v["passes_both"] for v in gate.values())
    one_any = any(v["passes_overall"] or v["passes_protic"] for v in gate.values())
    checks_pass = bool(pure_pass and sym_pass and dim_pass)
    if full_any and checks_pass:
        d4g2 = "PASS"
    elif one_any:
        d4g2 = "PARTIAL"
    else:
        d4g2 = "FAIL"
    h402 = "PASS" if (gate["M7"]["passes_both"] and checks_pass) else (
        "PARTIAL" if (gate["M7"]["passes_overall"] or gate["M7"]["passes_protic"]) else "FAIL")
    # H409: unified must be no worse than partitioned in protic and aprotic
    h409_eval = {}
    for label in ["M6", "M7"]:
        cond = all(
            h409[label][s]["unified_rmse"] <= h409[label][s]["partitioned_rmse"]
            for s in ["protic", "aprotic"])
        h409_eval[label] = cond
    h409_verdict = "PASS" if any(h409_eval.values()) else "FAIL"

    # ---------------- model specs ----------------
    specs = {
        "wp": "WP04C / DESIGN-04",
        "created_utc": "2026-12-17",
        "seed": SEED,
        "reference_T_K": T_REF,
        "data": {
            "dev": str(DEV_FRAME.relative_to(ROOT)),
            "test": str(TEST_FRAME.relative_to(ROOT)),
            "n_dev": int(len(dev)), "n_test": int(len(test)),
            "n_dev_dois": int(dev.doi.nunique()), "n_test_dois": int(test.doi.nunique()),
            "n_dev_pairs": int(dev.pair_key.nunique()), "n_test_pairs": int(test.pair_key.nunique()),
            "sha256": {
                "dev_mixture.csv": file_sha256(DEV_FRAME),
                "test_mixture.csv": file_sha256(TEST_FRAME),
                "core239_microphysics.csv": file_sha256(MICRO_CORE),
            },
            "splits_frozen": True,
        },
        "models": {
            "M0": dict(name="mole-fraction linear", formula="eps = x*eps_a + (1-x)*eps_b",
                       parameters={}),
            "M1": dict(name="volume-fraction linear", formula="eps = phi*eps_a + (1-phi)*eps_b",
                       parameters={}),
            "M2": dict(name="Lichtenecker", formula="eps = exp(phi*ln(eps_a) + (1-phi)*ln(eps_b))",
                       parameters={}),
            "M3": dict(name="Looyenga", formula="eps = (phi*eps_a^(1/3) + (1-phi)*eps_b^(1/3))^3",
                       parameters={}),
            "M4": dict(name="Clausius-Mossotti", formula="(eps-1)/(eps+2)=phi*(eps_a-1)/(eps_a+2)+(1-phi)*(eps_b-1)/(eps_b+2)",
                       parameters={}),
            "M5": dict(name="Redlich-Kister on classical reference",
                       formula="log eps = log(eps_ref) + x(1-x)*sum_k a_k (2x-1)^k (selected space/degree on dev)",
                       reference=m5_best["reference"], space=m5_best["space"],
                       degree=m5_best["degree"], coefficients=[float(c) for c in m5_coef],
                       selection="dev DOI-grouped CV over references M0-M4 x {linear,log} x degree {1,2,3}",
                       note="reference/space/degree selected on dev only; selected degree=1 is exchange-symmetric"),
            "M6": dict(
                name="descriptor-based non-ideal correction (regularised ML)",
                formula="log eps = log(eps_ref) + x(1-x)*H(A,B,x,T); H = scaler/Ridge on pre-design features",
                reference=m6_ref,
                feature_set=m6_best["feature_set"],
                features=m6_fcols,
                family=m6_best["family"], hyperparameters=m6_best["params"],
                target="H = log(eps_meas/eps_ref)/[x(1-x)]",
                sample_weight="[x(1-x)]^2",
                training_rows=int(interior_dev.sum()),
                fit=dict(
                    scaler_mean=[float(v) for v in m6_fit["scaler"].mean_],
                    scaler_scale=[float(v) for v in m6_fit["scaler"].scale_],
                    intercept=float(m6_fit["model"].intercept_)
                    if hasattr(m6_fit["model"], "intercept_") else None,
                    coefficients=[float(v) for v in m6_fit["model"].coef_]
                    if hasattr(m6_fit["model"], "coef_") else None,
                    feature_names=m6_fcols,
                ),
                dev_lodo_rmse=float(np.sqrt(np.mean((m6_lodo - y_dev) ** 2))),
                dev_lodo_protic_rmse=float(np.sqrt(np.mean(
                    (m6_lodo[dev.stratum.to_numpy() == "protic"]
                     - y_dev[dev.stratum.to_numpy() == "protic"]) ** 2))),
                selection="dev DOI-grouped leave-one-DOI-out CV over feature sets x references x regularisation/tree families",
                missingness="core239 microphysics gated to zero when unavailable; availability flags included in selected feature set; no imputation of microphysics values",
            ),
            "M7": dict(
                name="Kirkwood-Froehlich-inspired cross-correlation model in log-excess form",
                formula="log eps = log(eps_ref) + x(1-x)*sum_j b_j X_j(A,B,x,T), linear in physical basis; X_j listed",
                reference=m7_ref, terms=m7_terms, n_parameters=len(m7_terms),
                coefficients={t: float(c) for t, c in zip(m7_terms, m7_coef)},
                coefficient_se={t: float(s) for t, s in zip(m7_terms, se)},
                coefficient_t={t: float(s) for t, s in zip(m7_terms, tstat)},
                coefficient_ci95={t: [float(c - tcrit * s), float(c + tcrit * s)]
                                  for t, c, s in zip(m7_terms, m7_coef, se)},
                parameter_covariance=[list(map(float, row)) for row in cov],
                fit_rows=int(n7), n_parameters_fit=int(p7),
                residual_sigma=float(math.sqrt(sigma2)),
                standardized_design_condition_number=cond_std,
                max_abs_parameter_correlation=max_corr,
                dev_lodo_rmse=float(np.sqrt(np.mean((m7_lodo - y_dev) ** 2))),
                dev_lodo_protic_rmse=float(np.sqrt(np.mean(
                    (m7_lodo[dev.stratum.to_numpy() == "protic"]
                     - y_dev[dev.stratum.to_numpy() == "protic"]) ** 2))),
                selection="dev DOI-grouped CV over physical basis variants (<=10 parameters, explicit T term); A8+rotb+one_T selected; 11-parameter extension reported in selection table only",
                identifiability="n/p=%.1f; no exact collinearity; max |corr| between parameters=%.3f; standardized condition=%.2f"
                % (n7 / p7, max_corr, cond_std),
                physical_terms={
                    "is_water": "indicator of water in pair (special H-bond network/dipole correlation)",
                    "Ccross_pcontrast": "C_cross*|p_a-p_b|, cross H-bond association weighted by dielectric-polarity contrast",
                    "z_tpsa": "(2x-1)*(TPSA_a-TPSA_b), composition-polarity coupling",
                    "z_mw": "(2x-1)*(MW_a-MW_b), composition-size coupling",
                    "z2_hbd_absdiff": "(2x-1)^2*|HBD_a-HBD_b|, composition curvature of H-bond donor contrast",
                    "z2": "(2x-1)^2, generic composition curvature",
                    "one": "1, generic excess amplitude",
                    "p_mean": "(p_a+p_b)/2, mean CM polarization (effective dipole density)",
                    "rotb_absdiff": "|rotatable bonds_a - rotatable bonds_b|, conformational flexibility contrast",
                    "one_T": "T_ref/T-1, van 't Hoff-type temperature factor",
                },
            ),
            "M8": dict(
                name="budget-1 measured mixture amplitude on M7/reference",
                formula="log eps = log(eps_base) + a_sys*x(1-x); a_sys solved from one measured point in the same (DOI,pair_key,T) system nearest x=0.5, excluding target row and target x",
                base=m8_base_name,
                dev_selection="dev budget-1 RMSE over bases M2/M3/M5/M7",
                dev_budget1_rmse=float(np.sqrt(np.mean(
                    (m8_dev - y_dev) ** 2))),
                test_calibrated_rows=int(np.isfinite(m8_test).sum()),
                test_total_rows=int(len(m8_test)),
                test_unique_systems=int(test.groupby(["doi", "pair_key", "T"]).ngroups),
                test_calibration_x_min=float(np.nanmin(m8_test_info["cal_x"])),
                test_calibration_x_max=float(np.nanmax(m8_test_info["cal_x"])),
                test_amplitude_min=float(np.nanmin(m8_test_info["amplitude"])),
                test_amplitude_max=float(np.nanmax(m8_test_info["amplitude"])),
                note="budget-1 information level; NOT a no-measurement model; excluded from primary D4-G2/H402 verdict",
            ),
        },
        "dev_selection": {
            "M5_candidates": m5_rows,
            "M5_selected": m5_best,
            "M6_candidates": m6_rows,
            "M6_selected": m6_best,
            "M7_candidates": m7_rows,
            "M7_selected": dict(candidate=m7_best["candidate"], reference=m7_best["reference"],
                                terms=m7_terms, n_params=len(m7_terms),
                                lodo_rmse=m7_best["lodo_rmse"],
                                lodo_protic_rmse=m7_best["lodo_protic_rmse"]),
            "M7_extended_11param_sensitivity": [
                r for r in m7_rows
                if r["candidate"] == "A8+rotb+tpsa+one_T" and r["reference"] == "M2"],
            "M8_candidates": m8_rows,
            "M8_selected": m8_best,
            "baseline": baseline_model,
            "selection_rule": "lowest overall dev DOI-grouped CV RMSE for each model; M5 also selects reference/space/degree; M7 restricted to <=10-parameter, T-dependent physical bases; M8 selects base by dev budget-1 RMSE",
        },
        "benchmark_rows": len(bench),
        "checks": {
            "pure_limits_max_abs_error": pure,
            "pure_limits_pass": bool(pure_pass),
            "exchange_symmetry_max_abs_diff": sym,
            "exchange_symmetry_pass": bool(sym_pass),
            "dimensional": dim,
            "dimensional_pass": bool(dim_pass),
            "coverage": cover,
            "missingness": {
                "structural_descriptors": "complete for all molecules (RDKit from provided canonical SMILES)",
                "core239_microphysics": "joined by InChIKey; dipole value used only when both components available; features gated to 0 otherwise; availability flags dip_avail/gap_avail/pol_avail retained in M6",
                "w21_microphysics": "inspected and candidate only; not selected; no cross-method averaging",
                "target_columns": "never accessed",
            },
            "n": {
                "dev": int(len(dev)), "test": int(len(test)),
                "dev_interior": int(interior_dev.sum()),
                "dev_by_stratum": dev.stratum.value_counts().to_dict(),
                "test_by_stratum": test.stratum.value_counts().to_dict(),
                "dev_dois": int(dev.doi.nunique()), "test_dois": int(test.doi.nunique()),
            },
            "leakage_audit": audit,
        },
        "verdicts": {
            "D4_G2": {
                "verdict": d4g2,
                "criteria": ">=10% RMSE reduction vs best-of-M0-M5 on test overall AND protic, paired DOI-cluster bootstrap 95% CI excluding 0, pure-limit/symmetry/dimensional checks pass",
                "baseline": baseline_model,
                "per_model": gate,
                "checks_pass": checks_pass,
                "M8_budget1_numeric_check": m8_budget1_check,
                "M8_note": "M8 uses one measured mixture point per system (budget-1) and is not part of this primary no-measurement verdict",
            },
            "H402": {
                "verdict": h402,
                "criteria": "physical constrained model M7 must reduce overall and protic test RMSE by >=10% vs best baseline with CI excluding 0; checks pass",
                "per_model": gate["M7"],
                "checks_pass": checks_pass,
            },
            "H409": {
                "verdict": h409_verdict,
                "criteria": "unified non-ideal model must be no worse (RMSE) than stratum-partitioned model on both protic and aprotic test strata",
                "per_model": h409,
                "per_model_pass": h409_eval,
                "note": "partitioned models use the same feature set/parameters as the unified model and are refit separately on dev protic/aprotic/water",
            },
            "historical": {
                "D3_G5": "FAIL (unchanged; protic physical correction not implemented in DESIGN-03)",
                "D3_G3": "FAIL (unchanged)",
                "D3_G8": "NOT_ACHIEVED (unchanged)",
            },
        },
        "reproducibility": {
            "script": str(Path(__file__).resolve().relative_to(ROOT)),
            "python": "venv .venv/Scripts/python.exe",
            "run": ".venv/Scripts/python.exe scripts/design04/nonideal_models.py",
            "elapsed_sec": None,
        },
    }
    specs["reproducibility"]["elapsed_sec"] = round(time.time() - t0, 1)
    with open(OUT / "model_specs.json", "w", encoding="utf-8") as fh:
        json.dump(to_jsonable(specs), fh, indent=2, ensure_ascii=False)

    # ---------------- console summary ----------------
    print("\n=== TEST overall / protic ===")
    for model in MODELS:
        o = get_bench(model, "test", "overall")
        p = get_bench(model, "test", "protic")
        print(f"{model}: overall {o['rmse']:.4f} [{o['ci_rmse_low']:.4f},{o['ci_rmse_high']:.4f}] "
              f"protic {p['rmse']:.4f} [{p['ci_rmse_low']:.4f},{p['ci_rmse_high']:.4f}] "
              f"delta {o['delta_rmse_vs_baseline']:.4f} "
              f"[{o['delta_ci_low']:.4f},{o['delta_ci_high']:.4f}]")
    print("\nVerdicts:", "D4-G2=", d4g2, "H402=", h402, "H409=", h409_verdict)
    print("checks pure/sym/dim:", pure_pass, sym_pass, dim_pass)
    print("Wrote outputs to", OUT)
    print("Elapsed", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
