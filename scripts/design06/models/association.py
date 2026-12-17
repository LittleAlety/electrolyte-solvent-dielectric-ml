#!/usr/bin/env python
"""DESIGN-06 association / Kirkwood-Frohlich mechanism equations and identifiability diagnostics.

Equations are in terms of the Kirkwood-Frohlich transform K(e)=(e-1)(2e+1)/(9e).
Pure-component correlation is absorbed in the reference K0 (volume-fraction interpolation of pure K, M08).
Parameter identifiability is tested with numerical Jacobian rank/condition, profile loss and
synthetic recovery under measurement noise.  PSD is a constraint, not extra observations.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .mixing import kf_invert, kf_k, phi

NA = 6.02214076e23; EPS0 = 8.8541878128e-12; KB = 1.380649e-23; DEBYE = 3.33564e-30
SOURCES = {
    "M08": "Kirkwood, J. Chem. Phys. 7, 911 (1939), DOI 10.1063/1.1750403; Frohlich, Theory of Dielectrics (1949)",
    "M17": "Kirkwood-Frohlich independent-dipole form; Onsager, J. Am. Chem. Soc. 58, 1486 (1936), DOI 10.1021/ja01299a050",
    "M19": "single cross-correlation extension of KF; no unique literature parameterization, diagnostic only",
    "M20": "2x2 PSD correlation matrix; Kirkwood-Frohlich g-matrix idea; see e.g. binary-mixture excess permittivity/Kirkwood factor literature",
    "M21": "H-bond site saturation (Langmuir-type occupancy) coupled to KF; phenomenological",
    "M22": "A+B<->AB mass-action association coupled to KF; phenomenological",
    "M23": "competing self/AB association (3 constants); phenomenological",
    "M24": "local composition correction (asymmetric x(1-x)(2x-1) term); phenomenological",
}


def K0(x, Va, Vb, ea, eb):
    p = phi(x, Va, Vb)
    return p * kf_k(ea) + (1 - p) * kf_k(eb)


def delta_K(model, params, x, Va, Vb, ea, eb, T, mu_a=1.0, mu_b=1.0):
    x = np.asarray(x, float); Va = np.asarray(Va, float); Vb = np.asarray(Vb, float)
    Vm = (x * Va + (1 - x) * Vb) * 1e-6
    pref = NA / (3 * EPS0 * Vm)
    mua = np.full_like(x, mu_a) if np.ndim(mu_a) == 0 else np.asarray(mu_a, float)
    mub = np.full_like(x, mu_b) if np.ndim(mu_b) == 0 else np.asarray(mu_b, float)
    mu2 = (DEBYE ** 2) / (3 * KB * T)
    if model == "M19":
        c = params[0]
        return c * pref * (x * (1 - x) * mua * mub * mu2)
    if model == "M20":
        gAA, gAB, gBB = params
        return pref * mu2 * (x * x * mua * mua * gAA + 2 * x * (1 - x) * mua * mub * gAB
                             + (1 - x) ** 2 * mub * mub * gBB)
    if model == "M21":
        Kassoc, dK = params
        s = 4 * x * (1 - x)
        f = np.clip(Kassoc * s / (1 + Kassoc * s), 0, 1)
        return -dK * f
    if model == "M22":
        KAB, dK = params
        # mass action c = K*(x-c)*((1-x)-c); small root
        b = -(x + (1 - x) + 1.0 / np.maximum(KAB, 1e-9))
        c = (b + np.sqrt(np.maximum(b * b - 4 * x * (1 - x), 0))) / 2
        c = np.clip(c, 0, np.minimum(x, 1 - x))
        return -dK * c
    if model == "M23":
        KAA, KBB, KAB = params
        fA = KAA * x * x / (1 + KAA * x * x + 1e-12)
        fB = KBB * (1 - x) ** 2 / (1 + KBB * (1 - x) ** 2 + 1e-12)
        fAB = KAB * x * (1 - x) / (1 + KAB * x * (1 - x) + 1e-12)
        return -0.1 * (fA + fB + fAB) * pref * mu2
    if model == "M24":
        lam = params[0]
        return lam * x * (1 - x) * (2 * x - 1)
    raise KeyError(model)


def eps_model(model, params, x, Va, Vb, ea, eb, T, mu_a=1.0, mu_b=1.0):
    return kf_invert(K0(x, Va, Vb, ea, eb) + delta_K(model, params, x, Va, Vb, ea, eb, T, mu_a, mu_b))


def _jacobian(model, params, x, Va, Vb, ea, eb, T, mu_a, mu_b):
    J = []
    f0 = eps_model(model, params, x, Va, Vb, ea, eb, T, mu_a, mu_b)
    for j in range(len(params)):
        h = max(1e-5, abs(params[j]) * 1e-4)
        pp = np.array(params, float); pp[j] += h
        f1 = eps_model(model, pp, x, Va, Vb, ea, eb, T, mu_a, mu_b)
        J.append((f1 - f0) / h)
    return np.column_stack(J)


def diagnose_model(model, true_params, x, Va, Vb, ea, eb, T, mu_a, mu_b, n=9, noise_rel=0.002, seed=20261218):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    eps_true = eps_model(model, true_params, x, Va, Vb, ea, eb, T, mu_a, mu_b)
    J = _jacobian(model, true_params, x, Va, Vb, ea, eb, T, mu_a, mu_b)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int(np.sum(sv > max(sv[0], 1e-12) * 1e-8))
    cond = float(sv[0] / sv[-1]) if sv[-1] > 0 else np.inf
    eps_obs = eps_true + rng.normal(0, noise_rel * np.abs(eps_true))
    # fit from perturbed start (or 0 initial for parameters)
    p0 = np.array(true_params, float) * 0.6
    def resid(p):
        return eps_model(model, p, x, Va, Vb, ea, eb, T, mu_a, mu_b) - eps_obs
    try:
        res = least_squares(resid, p0, max_nfev=400, method="trf")
        phat = res.x
        eps_fit = eps_model(model, phat, x, Va, Vb, ea, eb, T, mu_a, mu_b)
        rmse_fit = float(np.sqrt(np.mean((eps_fit - eps_true) ** 2)))
        param_err = float(np.linalg.norm(phat - np.array(true_params)) /
                          max(np.linalg.norm(np.array(true_params)), 1e-9))
        # profile loss: fix first parameter +/-20% and refit remaining
        profile = []
        for frac in (0.8, 1.2):
            pfix = np.array(true_params, float); pfix[0] *= frac
            if len(true_params) > 1:
                free = np.arange(1, len(true_params))
                def res2(q):
                    pp = np.array(pfix, float); pp[free] = q
                    return resid(pp)
                try:
                    r2 = least_squares(res2, np.array(true_params, float)[free] * 0.9, max_nfev=300)
                    l2 = float(np.sum(r2.fun ** 2)); l0 = float(np.sum(res.fun ** 2))
                    profile.append((l2 - l0) / max(len(x), 1))
                except Exception:
                    profile.append(np.nan)
            else:
                profile.append(np.nan)
    except Exception as e:
        phat = np.array(true_params, float); rmse_fit = np.nan; param_err = np.nan; profile = [np.nan, np.nan]
    # status
    if rank < len(true_params):
        status = "NOT_IDENTIFIABLE_RANK_DEFICIENT"
    elif cond > 1e6 or not np.isfinite(rmse_fit):
        status = "NOT_IDENTIFIABLE_ILL_CONDITIONED"
    elif param_err > 0.50 or rmse_fit > 0.5:
        status = "NOT_IDENTIFIABLE_NOISY_RECOVERY"
    else:
        status = "IDENTIFIABLE_IN_SYNTHETIC_DIAGNOSTIC"
    return {"model": model, "n_params": len(true_params), "true_params": list(map(float, true_params)),
            "jacobian_rank": rank, "condition_number": cond, "synthetic_noise_rel": noise_rel,
            "synthetic_eps_rmse": rmse_fit, "synthetic_param_rel_error": param_err,
            "profile_loss_change_80_120pct": profile, "status": status,
            "sources": SOURCES.get(model, ""), "note": "synthetic diagnostic; not fitted to observed data"}


def run_diagnostics():
    import pandas as pd
    specs = {
        "M19": [0.2],
        "M20": [0.8, 0.1, 0.5],
        "M21": [2.0, 3.0],
        "M22": [5.0, 2.5],
        "M23": [2.0, 1.5, 3.0],
        "M24": [2.0],
    }
    Va, Vb, ea, eb, T = 70.0, 90.0, 30.0, 4.0, 303.15
    mu_a, mu_b = 2.5, 0.4
    rows = []
    for m, p in specs.items():
        for n in (1, 2, 3, 9):
            x = np.linspace(0.1, 0.9, n)
            if n == 1:
                x = np.array([0.5])
            r = diagnose_model(m, p, x, Va, Vb, ea, eb, T, mu_a, mu_b,
                               noise_rel=0.005, seed=20261218 + n)
            r["n_compositions"] = n
            rows.append(r)
    df = pd.DataFrame(rows)
    # overall identifiability at available budgets b<=3
    overall = []
    for m, g in df.groupby("model"):
        g3 = g[g.n_compositions <= 3]
        rank_def = (g3.jacobian_rank < g3.n_params).any()
        noisy = (g3.synthetic_eps_rmse > 0.5) | (g3.synthetic_param_rel_error > 0.5)
        if rank_def:
            st = "NOT_IDENTIFIABLE_AT_B<=3_RANK_DEFICIENT"
        elif noisy.any():
            st = "NOT_IDENTIFIABLE_AT_B<=3_NOISY_RECOVERY"
        else:
            st = "IDENTIFIABLE_AT_B>=1_SYNTHETIC"
        overall.append({"model": m, "status_at_available_budgets": st,
                        "rank_at_b1": int(g[g.n_compositions == 1].jacobian_rank.iloc[0]),
                        "rank_at_b2": int(g[g.n_compositions == 2].jacobian_rank.iloc[0]),
                        "rank_at_b3": int(g[g.n_compositions == 3].jacobian_rank.iloc[0]),
                        "rank_at_9": int(g[g.n_compositions == 9].jacobian_rank.iloc[0]),
                        "cond_at_9": float(g[g.n_compositions == 9].condition_number.iloc[0]),
                        "param_err_at_3": float(g[g.n_compositions == 3].synthetic_param_rel_error.iloc[0]),
                        "rmse_at_3": float(g[g.n_compositions == 3].synthetic_eps_rmse.iloc[0]),
                        "note": "PSD is a constraint, not extra observations; at b=1/2 rank deficiency means AA/AB/BB not uniquely invertible from total epsilon"})
    return df, pd.DataFrame(overall)
