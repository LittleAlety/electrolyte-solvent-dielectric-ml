#!/usr/bin/env python
"""DESIGN-06 RK-coefficient models and Bayesian single/two-point updates."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06"))
try:
    import data as D
except Exception:
    D = None

STRUCT = (D.STRUCT_COLS if D is not None else [])
COMPUTED = (D.COMPUTED_COLS if D is not None else [])


def curve_feature_frame(curves):
    """Static features for curve-level coefficient priors (no mixture target)."""
    df = pd.DataFrame(index=curves.index)
    df["curve_id"] = curves.curve_id.to_numpy()
    for c in STRUCT + COMPUTED:
        df[c] = curves[c].to_numpy() if c in curves.columns else np.nan
    for c in ["eps_a", "eps_b", "T", "is_water"]:
        df[c] = curves[c].to_numpy() if c in curves.columns else 0.0
    ea = pd.to_numeric(curves.eps_a, errors="coerce").to_numpy(float)
    eb = pd.to_numeric(curves.eps_b, errors="coerce").to_numpy(float)
    df["log_contrast"] = np.log(np.maximum(ea, 1e-6) / np.maximum(eb, 1e-6))
    df["eps_sum"] = ea + eb
    df["eps_diff"] = ea - eb
    df["protic"] = (curves.stratum == "protic").astype(int).to_numpy() if "stratum" in curves else 0
    df["aprotic"] = (curves.stratum == "aprotic").astype(int).to_numpy() if "stratum" in curves else 0
    df["water"] = (curves.stratum == "water").astype(int).to_numpy() if "stratum" in curves else 0
    return df.drop(columns=["curve_id"])


def _prep_fit(Xtr, Xte):
    med = Xtr.median(numeric_only=True).fillna(0.0)
    Xtr = Xtr.fillna(med).to_numpy(float); Xte = Xte.fillna(med).to_numpy(float)
    sc = StandardScaler().fit(Xtr)
    return sc.transform(Xtr), sc.transform(Xte)


class CoeffPrior:
    def __init__(self, train_curves, train_coeffs, K=4, kind="ridge", seed=20261218):
        self.K = K; self.kind = kind
        self.features = curve_feature_frame(train_curves).reset_index(drop=True)
        Y = train_coeffs.set_index("curve_id").reindex(train_curves.curve_id).fillna(0.0)
        self.Y = Y[[f"A{j}" for j in range(K)]].to_numpy(float)
        self.train_curve_ids = train_curves.curve_id.to_numpy()
        self.mean_global = np.zeros(K)
        self.cov = np.eye(K) * 10.0
        self.stratum = train_curves.stratum.to_numpy()
        self.stratum_means = {}
        self.pair_means = {}
        self.pair_coeff = {}
        self.models = []
        self._feature_cols = list(self.features.columns)
        if kind == "stratum":
            for st in np.unique(self.stratum):
                m = self.stratum == st
                if m.sum() >= 2:
                    self.stratum_means[st] = self.Y[m].mean(axis=0)
            resid = self.Y - np.array([self.stratum_means.get(s, self.Y.mean(axis=0)) for s in self.stratum])
            self.cov = np.cov(resid, rowvar=False) if len(resid) > 2 else np.eye(K) * 10
        elif kind == "tree":
            self.models = [ExtraTreesRegressor(n_estimators=100, random_state=seed, n_jobs=1).fit(
                self.features.fillna(self.features.median()).to_numpy(float), self.Y[:, j]) for j in range(K)]
            pred = np.column_stack([m.predict(self.features.fillna(self.features.median()).to_numpy(float)) for m in self.models])
            resid = self.Y - pred
            self.cov = np.cov(resid, rowvar=False) + np.eye(K) * 0.1 if len(resid) > 2 else np.eye(K) * 10
        elif kind == "parity":
            sym_cols = [c for c in ["MW_mean", "TPSA_mean", "HBD_mean", "HBA_mean", "RotB_mean", "LogP_mean",
                                    "LogP_diff", "Heavy_mean", "T", "eps_sum", "protic", "aprotic", "water"]
                        if c in self.features.columns]
            anti_cols = [c for c in ["MW_diff", "TPSA_diff", "HBD_diff", "HBA_diff", "RotB_diff",
                                     "Fsp3_diff", "Heavy_diff", "log_contrast", "eps_diff"]
                         if c in self.features.columns]
            if len(sym_cols) == 0:
                sym_cols = list(self.features.columns)
            if len(anti_cols) == 0:
                anti_cols = list(self.features.columns)
            self.even_cols = sym_cols; self.odd_cols = anti_cols
            self.even_models = []; self.odd_models = []
            pred = np.zeros_like(self.Y)
            for j in range(K):
                cols = sym_cols if j % 2 == 0 else anti_cols
                X = self.features[cols]
                med = X.median().fillna(0.0)
                sc = StandardScaler().fit(X.fillna(med).to_numpy(float))
                m = Ridge(alpha=10.0).fit(sc.transform(X.fillna(med).to_numpy(float)), self.Y[:, j])
                pred[:, j] = m.predict(sc.transform(X.fillna(med).to_numpy(float)))
                if j % 2 == 0:
                    self.even_models.append((cols, med, sc, m))
                else:
                    self.odd_models.append((cols, med, sc, m))
            resid = self.Y - pred
            self.cov = np.cov(resid, rowvar=False) + np.eye(K) * 0.1 if len(resid) > 2 else np.eye(K) * 10
        elif kind == "simple":
            self._simple_cols = [c for c in ["log_contrast", "eps_sum", "eps_diff", "T", "protic", "aprotic", "water"]
                                 if c in self.features.columns]
            X = self.features[self._simple_cols]
            med = X.median().fillna(0.0)
            self.scaler = StandardScaler().fit(X.fillna(med).to_numpy(float))
            Xs = self.scaler.transform(X.fillna(med).to_numpy(float))
            self.models = [Ridge(alpha=10.0).fit(Xs, self.Y[:, j]) for j in range(K)]
            pred = np.column_stack([m.predict(Xs) for m in self.models])
            resid = self.Y - pred
            self.cov = np.cov(resid, rowvar=False) + np.eye(K) * 0.05 if len(resid) > 2 else np.eye(K) * 10
        else:
            # ridge prior mean (also used for M41 and I3 variants)
            self.scaler = StandardScaler().fit(self.features.fillna(self.features.median()).to_numpy(float))
            X = self.scaler.transform(self.features.fillna(self.features.median()).to_numpy(float))
            self.models = [Ridge(alpha=10.0).fit(X, self.Y[:, j]) for j in range(K)]
            pred = np.column_stack([m.predict(X) for m in self.models])
            resid = self.Y - pred
            self.cov = np.cov(resid, rowvar=False) + np.eye(K) * 0.05 if len(resid) > 2 else np.eye(K) * 10
        self.cov = np.atleast_2d(self.cov)
        # ensure PD and moderate scale
        self.cov = self.cov + np.eye(K) * max(1e-4, 1e-3 * float(np.mean(np.diag(self.cov))))
        if kind == "crossT":
            self.global_mean = self.Y.mean(axis=0)
            for pk, grp in train_coeffs.groupby(train_curves.set_index("curve_id").pair_key.reindex(train_coeffs.curve_id).to_numpy()):
                pass
            pair_map = train_curves.set_index("curve_id").pair_key.to_dict()
            tc = train_coeffs.copy(); tc["pair"] = tc.curve_id.map(pair_map)
            for pk, g in tc.groupby("pair"):
                if len(g) >= 1:
                    self.pair_means[pk] = g[[f"A{j}" for j in range(K)]].mean().to_numpy(float)
            resid = Y[[f"A{j}" for j in range(K)]].to_numpy(float) - np.array(
                [self.pair_means.get(pair_map.get(cid), self.Y.mean(axis=0)) for cid in train_curves.curve_id])
            self.cov = np.cov(resid, rowvar=False) + np.eye(K) * 0.1 if len(resid) > 2 else np.eye(K) * 10

    def prior_for(self, curve_row):
        kind = self.kind
        if kind == "simple":
            X = curve_feature_frame(pd.DataFrame([curve_row]))[self._simple_cols]
            X = X.fillna(self.features[self._simple_cols].median()).fillna(0.0)
            Xs = self.scaler.transform(X.to_numpy(float))
            mu = np.array([m.predict(Xs)[0] for m in self.models], float)
        elif kind == "ridge":
            X = curve_feature_frame(pd.DataFrame([curve_row]))
            X = X[self._feature_cols].fillna(self.features.median()).fillna(0.0)
            Xs = self.scaler.transform(X.to_numpy(float))
            mu = np.array([m.predict(Xs)[0] for m in self.models], float)
        elif kind == "stratum":
            mu = self.stratum_means.get(curve_row.get("stratum", ""), self.Y.mean(axis=0))
        elif kind == "tree":
            X = curve_feature_frame(pd.DataFrame([curve_row]))[self._feature_cols]
            X = X.fillna(self.features.median()).fillna(0.0).to_numpy(float)
            mu = np.array([m.predict(X)[0] for m in self.models], float)
        elif kind == "parity":
            X = curve_feature_frame(pd.DataFrame([curve_row]))
            mu = np.zeros(self.K)
            for j in range(self.K):
                cols = self.even_cols if j % 2 == 0 else self.odd_cols
                med = self.features[cols].median().fillna(0.0) if hasattr(self, "even_models") else None
                # find stored model
                lst = self.even_models if j % 2 == 0 else self.odd_models
                mm = [z for z in lst if z[0] == cols]
                if mm:
                    cols2, med2, sc2, m2 = mm[0]
                    mu[j] = m2.predict(sc2.transform(X[cols2].fillna(med2).to_numpy(float)))[0]
        elif kind == "crossT":
            mu = self.pair_means.get(curve_row.get("pair_key", ""), self.Y.mean(axis=0))
        else:
            mu = self.Y.mean(axis=0)
        return np.asarray(mu, float)[:self.K].copy(), self.cov[:self.K, :self.K].copy()


def prior_update(prior_mu, prior_cov, cal_x, cal_eps, ea, eb, Va, Vb, xq, K, sigma_meas, cal_fref):
    """Gaussian RK update; returns E mean, posterior sd, coefficients."""
    Bq = np.array([[xq * (1 - xq) * (2 * xq - 1) ** j for j in range(K)]], float)
    if len(cal_x) == 0:
        A = prior_mu[:K]
        cov = prior_cov[:K, :K]
    else:
        xcal = np.asarray(cal_x, float)
        B = np.column_stack([xcal * (1 - xcal) * (2 * xcal - 1) ** j for j in range(K)])
        y = np.asarray(cal_eps, float) - np.asarray(cal_fref, float)
        Sig = prior_cov[:K, :K]
        nv = max(sigma_meas, 1e-6) ** 2
        try:
            S_inv = np.linalg.inv(Sig)
        except np.linalg.LinAlgError:
            S_inv = np.linalg.pinv(Sig)
        S_post = np.linalg.inv(S_inv + B.T @ B / nv)
        A = S_post @ (S_inv @ prior_mu[:K] + B.T @ y / nv)
        cov = S_post
    mean_E = float(np.asarray(Bq @ A).reshape(-1)[0])
    var_E = float(np.asarray(Bq @ cov @ Bq.T).reshape(-1)[0])
    return mean_E, var_E, A


def predict_coeff_model(model_id, tasks, ctx, budget):
    """tasks must have cal_x1..3/cal_eps1..3 and curve static fields; returns pred, sd, info."""
    kind_map = {"M41": "ridge", "M42": "stratum", "M43": "tree", "M45": "parity",
                "M46": "crossT", "M47": "simple", "M48": "simple"}
    K = 3 if model_id in ("M41", "M42", "M43", "M45", "M46") else 4
    prior = ctx["coeff_priors"].get(kind_map[model_id])
    if prior is None:
        prior = ctx["coeff_priors"].get("ridge")
    sigma = ctx["sigma_meas"]
    n = len(tasks)
    pred = np.full(n, np.nan); sd = np.full(n, np.nan); info = np.full(n, "", dtype=object)
    curves = ctx["all_curves"].set_index("curve_id")
    # group tasks by curve for cache
    cache = {}
    for i, r in enumerate(tasks.itertuples(index=False)):
        cid = r.curve_id
        if cid not in cache:
            if cid in curves.index:
                cr = curves.loc[cid].to_dict(); cr["curve_id"] = cid
            else:
                cr = {"curve_id": cid, "stratum": getattr(r, "stratum", ""), "pair_key": getattr(r, "pair_key", "")}
            try:
                mu, cov = prior.prior_for(cr)
                # inflate prior if needed? fixed pre-registered
                cache[cid] = (cr, mu, cov)
            except Exception:
                cache[cid] = (cr, np.zeros(K), np.eye(K) * 10)
        cr, mu, cov = cache[cid]
        ea = float(r.eps_a); eb = float(r.eps_b); Va = float(r.V_a); Vb = float(r.V_b)
        xq = float(r.x_query)
        cal_x, cal_e = [], []
        maxcal = budget
        if model_id == "M47":
            maxcal = min(budget, 1)
        elif model_id == "M48":
            maxcal = min(budget, 2)
        for k in range(1, maxcal + 1):
            cx = getattr(r, f"cal_x{k}", np.nan); ce = getattr(r, f"cal_eps{k}", np.nan)
            if np.isfinite(cx) and np.isfinite(ce):
                cal_x.append(float(cx)); cal_e.append(float(ce))
        if model_id == "M48" and len(cal_x) < 2:
            info[i] = "INSUFFICIENT_2PT"; continue
        if len(cal_x) == 0 and model_id in ("M09",):
            pass
        fref_cal = []
        for xc in cal_x:
            ph = xc * Va / (xc * Va + (1 - xc) * Vb)
            fref_cal.append(ph * ea + (1 - ph) * eb)
        # M47/M48 use K=4 prior but M41-46 K=3; slice mu/cov
        meanE, varE, A = prior_update(mu, cov, cal_x, cal_e, ea, eb, Va, Vb, xq, K, sigma, fref_cal)
        ph = xq * Va / (xq * Va + (1 - xq) * Vb)
        fref = ph * ea + (1 - ph) * eb
        pred[i] = fref + meanE
        # endpoint error at query + measurement/model noise
        sd_ea = 0.02 * abs(ea); sd_eb = 0.02 * abs(eb)
        vend = (ph * sd_ea) ** 2 + ((1 - ph) * sd_eb) ** 2
        sd[i] = np.sqrt(max(varE, 0.0) + sigma ** 2 + vend)
        info[i] = f"K={K};ncal={len(cal_x)}"
    return pred, sd, info
