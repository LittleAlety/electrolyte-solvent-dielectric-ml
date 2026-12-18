#!/usr/bin/env python
"""DESIGN-06 regression models M31-M40 and thermodynamic/auxiliary M25-M30 helpers."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression
from sklearn.ensemble import (ExtraTreesRegressor, GradientBoostingRegressor, HistGradientBoostingRegressor,
                              RandomForestRegressor)
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, WhiteKernel, ConstantKernel
from sklearn.impute import SimpleImputer
from sklearn.kernel_ridge import KernelRidge
from sklearn.linear_model import ElasticNet, Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06"))
try:
    import data as D
except Exception:
    D = None


def ml_feature_cols(level, df):
    base = D.feature_columns(level, None) if D is not None else []
    cols = [c for c in base if c in df.columns]
    cols += [c for c in ["x", "T", "is_water"] if c in df.columns and c not in cols]
    cal = ["cal1_x", "cal1_eps", "cal1_delta", "cal2_x", "cal2_eps", "cal2_delta",
           "cal3_x", "cal3_eps", "cal3_delta", "n_cal"]
    cols += [c for c in cal if c in df.columns]
    return list(dict.fromkeys(cols))


def _prep(Xtr, Xte, scale=True):
    Xtr = Xtr.apply(pd.to_numeric, errors="coerce"); Xte = Xte.apply(pd.to_numeric, errors="coerce")
    med = Xtr.median().fillna(0.0)
    miss_tr = Xtr.isna()
    miss_te = Xte.isna()
    Xtr = Xtr.fillna(med); Xte = Xte.fillna(med)
    # add missing-count feature for informative coverage
    a = np.c_[Xtr.to_numpy(float), miss_tr.sum(axis=1).to_numpy(float)]
    b = np.c_[Xte.to_numpy(float), miss_te.sum(axis=1).to_numpy(float)]
    if scale:
        sc = StandardScaler().fit(a)
        a = sc.transform(a); b = sc.transform(b)
    return a, b


def fit_predict_ml(model_id, Xtr_df, ytr, Xte_df, seed=20261218, max_train=None):
    """Fit one registered ML model and predict test; returns pred, train_resid_sd, status."""
    y = np.asarray(ytr, float)
    n = len(y)
    if n < 8:
        return np.full(len(Xte_df), np.nan), np.nan, "INSUFFICIENT_TRAIN"
    idx = np.arange(n)
    if max_train is not None and n > max_train:
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(n, size=max_train, replace=False))
    Xtr = Xtr_df.iloc[idx].reset_index(drop=True); ysub = y[idx]
    Xte = Xte_df.reset_index(drop=True)
    # Linear/kernel models scale; tree models raw imputed
    try:
        if model_id == "M31":
            a, b = _prep(Xtr, Xte, True)
            mdl = Ridge(alpha=3.0)
        elif model_id == "M32":
            a, b = _prep(Xtr, Xte, True)
            mdl = ElasticNet(alpha=0.02, l1_ratio=0.5, max_iter=5000)
        elif model_id == "M33":
            a, b = _prep(Xtr, Xte, True)
            mdl = PLSRegression(n_components=2)
        elif model_id == "M34":
            a, b = _prep(Xtr, Xte, True)
            mdl = KernelRidge(kernel="rbf", alpha=1.0, gamma=1.0 / max(a.shape[1], 1))
        elif model_id == "M35":
            a, b = _prep(Xtr, Xte, True)
            mdl = SVR(C=10.0, epsilon=0.1, kernel="rbf", gamma="scale")
        elif model_id in ("M36", "M37", "M38", "M39"):
            a, b = _prep(Xtr, Xte, False)
            if model_id == "M36":
                mdl = RandomForestRegressor(n_estimators=150, min_samples_leaf=2, random_state=seed, n_jobs=1)
            elif model_id == "M37":
                mdl = ExtraTreesRegressor(n_estimators=150, min_samples_leaf=2, random_state=seed, n_jobs=1)
            elif model_id == "M38":
                mdl = GradientBoostingRegressor(n_estimators=120, max_depth=2, learning_rate=0.05, random_state=seed)
            else:
                mdl = HistGradientBoostingRegressor(max_iter=120, max_depth=3, learning_rate=0.05, random_state=seed)
        elif model_id == "M40":
            a, b = _prep(Xtr, Xte, True)
            kernel = ConstantKernel(1.0, (1e-2, 1e3)) * Matern(length_scale=2.0, length_scale_bounds=(0.2, 50.0), nu=1.5) + WhiteKernel(noise_level=0.1)
            mdl = GaussianProcessRegressor(kernel=kernel, normalize_y=True, random_state=seed, n_restarts_optimizer=0)
        else:
            return np.full(len(Xte), np.nan), np.nan, "UNKNOWN_MODEL"
        mdl.fit(a, ysub)
        pred = np.asarray(mdl.predict(b), float).reshape(-1)
        ptr = np.asarray(mdl.predict(a), float).reshape(-1)
        resid_sd = float(np.std(ysub - ptr))
        return pred, max(resid_sd, 1e-3), "OK"
    except Exception as e:
        return np.full(len(Xte), np.nan), np.nan, f"FIT_FAILED:{str(e)[:120]}"


def aux_fit_predict(Xtr_df, ytr, avail_tr, Xte_df, avail_te, seed=20261218):
    """Ridge auxiliary feature model; fallback handled by caller where unavailable."""
    m = avail_tr.to_numpy(bool) if hasattr(avail_tr, "to_numpy") else np.asarray(avail_tr, bool)
    if m.sum() < 20:
        return np.full(len(Xte_df), np.nan), None, "INSUFFICIENT_AUX_ROWS"
    Xtr = Xtr_df.loc[m].reset_index(drop=True); y = np.asarray(ytr, float)[m]
    a, b = _prep(Xtr, Xte_df, True)
    try:
        mdl = Ridge(alpha=3.0).fit(a, y)
        pred = mdl.predict(b)
        resid = float(np.std(y - mdl.predict(a)))
        return np.asarray(pred, float), max(resid, 1e-3), "OK"
    except Exception as e:
        return np.full(len(Xte_df), np.nan), None, f"FIT_FAILED:{str(e)[:100]}"
