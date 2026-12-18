#!/usr/bin/env python
"""DESIGN-06 mixing rules, RK/Jouyban, KF and kernel/KF-style baselines."""
from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

NA = 6.02214076e23
EPS0 = 8.8541878128e-12
KB = 1.380649e-23
A0 = 5.29177210903e-11
AU_M3 = A0 ** 3
DEBYE = 3.33564e-30


def phi(x, Va, Vb):
    x = np.asarray(x, float); Va = np.asarray(Va, float); Vb = np.asarray(Vb, float)
    return x * Va / (x * Va + (1 - x) * Vb)


def fref_vol(x, Va, Vb, ea, eb):
    p = phi(x, Va, Vb)
    return p * ea + (1 - p) * eb


def rule_value(model, x, Va, Vb, ea, eb):
    x = np.asarray(x, float); p = phi(x, Va, Vb)
    if model == "M01":
        return x * ea + (1 - x) * eb
    if model == "M02":
        return p * ea + (1 - p) * eb
    if model == "M03":
        return np.exp(p * np.log(ea) + (1 - p) * np.log(eb))
    if model == "M04":
        return (p * ea ** (1 / 3) + (1 - p) * eb ** (1 / 3)) ** 3
    if model == "M05":
        ca = (ea - 1) / (ea + 2); cb = (eb - 1) / (eb + 2)
        c = p * ca + (1 - p) * cb
        return (1 + 2 * c) / (1 - c)
    if model == "M06":
        # symmetric Bruggeman: p*(ea-e)/(ea+2e)+(1-p)*(eb-e)/(eb+2e)=0
        # 2 e^2 - [ (1-p)(ea+2? ) ] solve directly with quadratic coefficients
        # expand: p(ea-e)(eb+2e)+(1-p)(eb-e)(ea+2e)=0
        # coefficients: e^2: -2p+ -2(1-p)=-2? Let's derive:
        # (ea-e)(eb+2e)=ea eb + e(2ea-eb) -2 e^2
        # (eb-e)(ea+2e)=ea eb + e(2eb-ea) -2 e^2
        # sum: ea eb + e[ p(2ea-eb)+(1-p)(2eb-ea)] -2e^2 =0
        A = -2.0
        B = p * (2 * ea - eb) + (1 - p) * (2 * eb - ea)
        C = ea * eb
        disc = B * B - 4 * A * C
        disc = np.maximum(disc, 0)
        r1 = (-B + np.sqrt(disc)) / (2 * A)
        r2 = (-B - np.sqrt(disc)) / (2 * A)
        # choose positive root >1
        out = np.where((r1 > 1) & np.isfinite(r1), r1, r2)
        return np.where(np.isfinite(out) & (out > 0), out, np.nan)
    if model == "M07":
        # MG a included in b (phi_a=p), and MG b included in a (phi_b=1-p)
        def mg(ei, em, fi):
            return em * (ei + 2 * em + 2 * fi * (ei - em)) / (ei + 2 * em - fi * (ei - em))
        d1 = mg(ea, eb, p)
        d2 = mg(eb, ea, 1 - p)
        return 0.5 * (d1 + d2)
    if model == "M08":
        return kf_invert(p * kf_k(ea) + (1 - p) * kf_k(eb))
    if model == "M18":
        return kf_invert(x * kf_k(ea) + (1 - x) * kf_k(eb))
    raise KeyError(model)


def kf_k(e):
    e = np.asarray(e, float)
    return (e - 1) * (2 * e + 1) / (9 * e)


def kf_invert(K):
    K = np.asarray(K, float)
    A = 1 + 9 * K
    out = (A + np.sqrt(A * A + 8)) / 4
    return np.where(np.isfinite(out) & (out > 0), out, np.nan)


def kf_independent(x, Va, Vb, ea, eb, mu_a, mu_b, T):
    """M17 KF independent dipoles; alpha_i inferred from pure K and mu_i."""
    x = np.asarray(x, float); T = np.asarray(T, float)
    Va = np.asarray(Va, float) * 1e-6; Vb = np.asarray(Vb, float) * 1e-6
    p = phi(x, Va, Vb)
    KVa = kf_k(ea); KVb = kf_k(eb)
    KV_A = 3 * EPS0 * Va * KVa / NA
    KV_B = 3 * EPS0 * Vb * KVb / NA
    mu_a = np.asarray(mu_a, float); mu_b = np.asarray(mu_b, float)
    # mu in D -> C m; mu^2/(3kT)
    mua2 = np.where(np.isfinite(mu_a), (mu_a * DEBYE) ** 2 / (3 * KB * T), np.nan)
    mub2 = np.where(np.isfinite(mu_b), (mu_b * DEBYE) ** 2 / (3 * KB * T), np.nan)
    alpha_a = KV_A - mua2; alpha_b = KV_B - mub2
    # fallback to M08 where dipoles missing or alpha negative
    alpha_a = np.where(np.isfinite(alpha_a) & (alpha_a >= 0), alpha_a, np.nan)
    alpha_b = np.where(np.isfinite(alpha_b) & (alpha_b >= 0), alpha_b, np.nan)
    fallback = ~(np.isfinite(alpha_a) & np.isfinite(alpha_b) & np.isfinite(mua2) & np.isfinite(mub2))
    alpha_a = np.where(fallback, KV_A, alpha_a); alpha_b = np.where(fallback, KV_B, alpha_b)
    mua2 = np.where(fallback, 0.0, mua2); mub2 = np.where(fallback, 0.0, mub2)
    KV_mix = x * alpha_a + (1 - x) * alpha_b + (x * mua2 + (1 - x) * mub2)
    Vm = x * Va + (1 - x) * Vb
    K_mix = NA * KV_mix / (3 * EPS0 * Vm)
    pred = kf_invert(K_mix)
    pred = np.where(fallback, rule_value("M08", x, Va * 1e6, Vb * 1e6, ea, eb), pred)
    return pred, fallback


def rk_basis(x, K):
    x = np.asarray(x, float)
    z = 2 * x - 1
    cols = [x * (1 - x) * z ** j for j in range(K)]
    return np.column_stack(cols)


def rk_fit_predict(xq, xcal, ycal, K, prior_mean=None, prior_cov=None, noise=1.0, ridge=1e-8):
    """Vectorized-independent helper for one task: Bayesian/ridge fit of K RK coeffs."""
    xq = np.asarray(xq, float); xcal = np.asarray(xcal, float); ycal = np.asarray(ycal, float)
    if K <= 0 or len(xcal) == 0:
        if prior_mean is not None:
            A = prior_mean[:K].copy()
            return float((rk_basis(xq, K) @ A).reshape(-1)[0]) if np.ndim(xq) == 0 else rk_basis(xq, K) @ A
        return np.zeros_like(xq)
    B = rk_basis(xcal, K); Bq = rk_basis(xq, K)
    if prior_mean is None:
        mu = np.zeros(K)
    else:
        mu = np.asarray(prior_mean, float)[:K]
    if prior_cov is None:
        # OLS/ridge
        lam = max(ridge, 1e-10)
        Ahat = np.linalg.solve(B.T @ B + lam * np.eye(K), B.T @ ycal)
    else:
        Sig = np.asarray(prior_cov, float)[:K, :K]
        nvar = max(noise, 1e-8) ** 2
        try:
            S_inv = np.linalg.inv(Sig)
        except np.linalg.LinAlgError:
            S_inv = np.linalg.pinv(Sig)
        Ahat = mu + Sig @ B.T @ np.linalg.solve(B @ Sig @ B.T + nvar * np.eye(len(xcal)), ycal - B @ mu)
    return float((Bq @ Ahat).reshape(-1)[0]) if np.ndim(xq) == 0 else Bq @ Ahat


def predict_selected(curve, task_x, cal_by_budget, model, K=1, prior=None, noise=1.0):
    """Predict epsilon at query x for a single curve/task using calibration points (x, eps)."""
    ea = float(curve["eps_a"]); eb = float(curve["eps_b"]); Va = float(curve["V_a"]); Vb = float(curve["V_b"])
    xq = np.asarray(task_x, float)
    order = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M18"]
    if model in order:
        return rule_value(model, xq, Va, Vb, ea, eb)
    if model in ("M09", "M10", "M11", "M12"):
        kk = {"M09": 1, "M10": 2, "M11": 3, "M12": 4}[model]
        base = fref_vol(xq, Va, Vb, ea, eb)
        xcal, ecal = cal_by_budget
        if len(xcal) == 0:
            if prior is not None and prior.get("mean") is not None:
                A = np.asarray(prior["mean"])[:kk]
            else:
                A = np.zeros(kk)
            return base + rk_basis(xq, kk) @ A
        y = np.asarray(ecal, float) - fref_vol(xcal, Va, Vb, ea, eb)
        Kuse = kk
        pm = None if prior is None else prior.get("mean")
        pc = None if prior is None else prior.get("cov")
        # if underdetermined use prior; otherwise OLS (small ridge)
        if len(xcal) < Kuse:
            pm = np.zeros(Kuse) if pm is None else np.asarray(pm)[:Kuse]
            if pc is None:
                pc = np.eye(Kuse) * 100.0
            pred = rk_fit_predict(xq, xcal, y, Kuse, pm, pc, noise)
        else:
            pred = rk_fit_predict(xq, xcal, y, Kuse, None, None, ridge=1e-8)
        return base + pred
    if model == "M13":
        base = np.exp(xq * np.log(ea) + (1 - xq) * np.log(eb))
        xcal, ecal = cal_by_budget
        if len(xcal) == 0:
            # use prior mean 2 coeffs on log excess
            A = np.zeros(2) if prior is None or prior.get("mean") is None else np.asarray(prior["mean"])[:2]
            Bq = np.column_stack([xq * (1 - xq), xq * (1 - xq) * (2 * xq - 1)])
            return base * np.exp(Bq @ A)
        y = np.log(np.maximum(ecal, 1e-9)) - (xcal * np.log(ea) + (1 - xcal) * np.log(eb))
        B = np.column_stack([xcal * (1 - xcal), xcal * (1 - xcal) * (2 * xcal - 1)])
        if len(xcal) < 2:
            A = np.zeros(2) if prior is None or prior.get("mean") is None else np.asarray(prior["mean"])[:2]
            pred = np.column_stack([xq * (1 - xq), xq * (1 - xq) * (2 * xq - 1)]) @ A
            return base * np.exp(pred)
        A = np.linalg.lstsq(B, y, rcond=None)[0]
        Bq = np.column_stack([xq * (1 - xq), xq * (1 - xq) * (2 * xq - 1)])
        return base * np.exp(Bq @ A)
    if model == "M14":
        xcal, ecal = cal_by_budget
        xs = np.sort(np.unique(np.concatenate([[0.0, 1.0], xcal])))
        ys = np.concatenate([[ea, eb], ecal]) if len(xcal) else np.array([ea, eb])
        # reorder correctly
        pts = sorted([(0.0, ea), (1.0, eb)] + list(zip(xcal, ecal)))
        xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
        if len(xs) == 2:
            return ea + (eb - ea) * xq
        return PchipInterpolator(xs, ys, extrapolate=True)(xq)
    raise KeyError(model)
