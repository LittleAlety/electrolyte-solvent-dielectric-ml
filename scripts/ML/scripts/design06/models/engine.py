#!/usr/bin/env python
"""DESIGN-06 physical/statistical model engine.

Training-side context is built from outer-training curves only.  Test tasks never enter
prior fitting, feature selection, calibration or hyperparameter choice.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06"))
try:
    import data as D
except Exception:
    D = None
from . import mixing as MX
from . import coefficient as CO
from . import association as AS

GRID = np.round(np.arange(0.20, 0.801, 0.05), 6)


def _pieces(curves, pts):
    out = {}
    cp = pts[pts.interior == 1]
    meta = curves.set_index("curve_id")
    for cid, g in cp.groupby("curve_id"):
        if cid not in meta.index:
            continue
        r = meta.loc[cid]
        out[cid] = {"x": g.x.to_numpy(float), "eps": g.eps_meas.to_numpy(float),
                    "ea": float(r.eps_a), "eb": float(r.eps_b),
                    "Va": float(r.V_a), "Vb": float(r.V_b), "T": float(r["T"]),
                    "stratum": str(r.stratum), "pair_key": str(r.pair_key)}
    return out


def _fit_curve_coeffs(pieces, K=4, grid=GRID):
    rows = []; residual_sds = []
    for cid, d in pieces.items():
        x, eps, ea, eb, Va, Vb = d["x"], d["eps"], d["ea"], d["eb"], d["Va"], d["Vb"]
        if len(x) < 2:
            continue
        E = eps - MX.fref_vol(x, Va, Vb, ea, eb)
        if len(x) >= K:
            B = MX.rk_basis(x, K)
            A, *_ = np.linalg.lstsq(B, E, rcond=None)
            r = E - B @ A
            if len(x) > K:
                residual_sds.append(float(np.sqrt(np.sum(r ** 2) / (len(x) - K))))
        else:
            A = np.zeros(K); A[:len(x)] = np.linalg.lstsq(MX.rk_basis(x, len(x)), E, rcond=None)[0]
        row = {"curve_id": cid}
        for j in range(K):
            row[f"A{j}"] = float(A[j])
        rows.append(row)
    coeff = pd.DataFrame(rows)
    sigma = float(np.median(residual_sds)) if residual_sds else 0.5
    return coeff, max(sigma, 0.02)


def _svd_context(pieces, grid=GRID, Kmax=3):
    rows = []
    for cid, d in pieces.items():
        x, eps, ea, eb, Va, Vb = d["x"], d["eps"], d["ea"], d["eb"], d["Va"], d["Vb"]
        if len(x) < 4 or x.min() > grid.min() + 1e-8 or x.max() < grid.max() - 1e-8:
            continue
        E = eps - MX.fref_vol(x, Va, Vb, ea, eb)
        pts = sorted([(0.0, 0.0)] + list(zip(x, E)) + [(1.0, 0.0)])
        xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
        # dedupe x
        ux, inv = np.unique(np.round(xs, 10), return_inverse=True)
        uy = np.bincount(inv, weights=ys) / np.bincount(inv)
        try:
            Eg = PchipInterpolator(ux, uy, extrapolate=True)(grid)
            rows.append(Eg)
        except Exception:
            continue
    if len(rows) < 10:
        return None
    M = np.array(rows, float)
    _, s, Vt = np.linalg.svd(M, full_matrices=False)
    V = Vt[:Kmax]
    # shape functions on grid [0,0.2..0.8,1] with zero endpoints
    funcs = []
    for j in range(V.shape[0]):
        xx = np.concatenate([[0.0], grid, [1.0]])
        yy = np.concatenate([[0.0], V[j], [0.0]])
        funcs.append(PchipInterpolator(xx, yy, extrapolate=True))
    return {"funcs": funcs, "grid": grid, "sv": s}


def _gp_context(pieces):
    allE = []
    for d in pieces.values():
        E = d["eps"] - MX.fref_vol(d["x"], d["Va"], d["Vb"], d["ea"], d["eb"])
        allE.extend(E.tolist())
    amp = float(np.std(allE)) if len(allE) > 5 else 1.0
    return {"amp": max(amp, 0.05), "length": 0.25}


def _gp44_context(train_curves, train_pts, seed=20261218):
    """Sample of training tasks with residual E relative to M02 and static features."""
    import data as _d
    cs, tasks = _d.select_tasks(train_curves, train_pts, min_interior=4)
    if len(tasks) == 0:
        return None
    t = _d.add_calibration(tasks, train_pts)
    # features for GP: x, log contrast, T, hbd_sum, eps_a, eps_b
    c = train_curves.set_index("curve_id")
    meta = c.reindex(t.curve_id)
    X = np.column_stack([
        t.x_query.to_numpy(float),
        np.log(np.maximum(meta.eps_a.to_numpy(float), 1e-6) / np.maximum(meta.eps_b.to_numpy(float), 1e-6)),
        (meta["T"].to_numpy(float) - 298.15) / 30.0,
        meta.hbd_sum.to_numpy(float) if "hbd_sum" in meta.columns else np.zeros(len(t)),
    ])
    E = t.true_eps.to_numpy(float) - MX.fref_vol(t.x_query.to_numpy(float), meta.V_a.to_numpy(float),
                                               meta.V_b.to_numpy(float), meta.eps_a.to_numpy(float),
                                               meta.eps_b.to_numpy(float))
    rng = np.random.default_rng(seed)
    n = len(t)
    idx = np.arange(n)
    if n > 250:
        idx = np.sort(rng.choice(n, 250, replace=False))
    X = X[idx]; E = E[idx]
    # mats: normalize features by std
    mu = X.mean(axis=0); sd = X.std(axis=0); sd[sd == 0] = 1.0
    Xs = (X - mu) / sd
    return {"X": Xs, "E": E, "mu": mu, "sd": sd, "curve_ids": t.curve_id.to_numpy()[idx]}


def build_context(train_curves, train_pts, all_curves, seed=20261218):
    pieces = _pieces(train_curves, train_pts)
    coeff, sigma = _fit_curve_coeffs(pieces, K=4)
    rk_priors = {}
    for K in (1, 2, 3, 4):
        Y = coeff[[f"A{j}" for j in range(K)]].to_numpy(float)
        mean = Y.mean(axis=0)
        if len(Y) > K + 2:
            cov = np.cov(Y, rowvar=False)
        else:
            cov = np.eye(K) * 10
        cov = np.atleast_2d(cov)
        cov = cov + np.eye(K) * (0.05 + 0.02 * float(np.mean(np.diag(cov))))
        rk_priors[K] = {"mean": mean, "cov": cov}
    # Jouyban-Acree prior in log space
    ja_rows = []
    for cid, d in pieces.items():
        x, eps, ea, eb = d["x"], d["eps"], d["ea"], d["eb"]
        if len(x) < 3:
            continue
        y = np.log(np.maximum(eps, 1e-9)) - (x * np.log(ea) + (1 - x) * np.log(eb))
        B = np.column_stack([x * (1 - x), x * (1 - x) * (2 * x - 1)])
        if len(x) >= 3:
            try:
                A, *_ = np.linalg.lstsq(B, y, rcond=None)
                ja_rows.append(A)
            except Exception:
                pass
    ja_prior = np.mean(ja_rows, axis=0) if ja_rows else np.zeros(2)
    svd = _svd_context(pieces)
    gp = _gp_context(pieces)
    ctx = {"sigma_meas": sigma, "rk_priors": rk_priors, "ja_prior": ja_prior, "svd": svd,
           "gp": gp, "all_curves": all_curves, "train_curves": train_curves,
           "train_pts": train_pts, "seed": seed,
           "rule_sigma": {}, "gp44": _gp44_context(train_curves, train_pts, seed)}
    # coefficient priors
    priors = {}
    try:
        for kind in ("simple", "ridge", "stratum", "tree", "parity", "crossT"):
            priors[kind] = CO.CoeffPrior(train_curves, coeff, K=4, kind=kind, seed=seed)
    except Exception as e:
        ctx["coeff_prior_error"] = str(e)
    ctx["coeff_priors"] = priors
    ctx["train_coeffs"] = coeff
    # training residual sigma for closed-form rules
    for m in ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M18"]:
        sq = []
        for d in pieces.values():
            pred = MX.rule_value(m, d["x"], d["Va"], d["Vb"], d["ea"], d["eb"])
            sq.extend((d["eps"] - pred).tolist())
        ctx["rule_sigma"][m] = max(float(np.sqrt(np.mean(np.square(sq)))) if sq else 1.0, 0.05)
    return ctx


def _vend(ea, eb, Va, Vb, xq):
    p = xq * Va / (xq * Va + (1 - xq) * Vb)
    return (p * 0.02 * np.abs(ea)) ** 2 + ((1 - p) * 0.02 * np.abs(eb)) ** 2


def predict_physical(model_id, tasks, ctx, budget):
    """Return pred, sd, status arrays for physical models M01-M24."""
    n = len(tasks)
    xq = tasks.x_query.to_numpy(float)
    ea = tasks.eps_a.to_numpy(float); eb = tasks.eps_b.to_numpy(float)
    Va = tasks.V_a.to_numpy(float); Vb = tasks.V_b.to_numpy(float)
    mu_a = tasks.mu_a_D.to_numpy(float) if "mu_a_D" in tasks else np.full(n, np.nan)
    mu_b = tasks.mu_b_D.to_numpy(float) if "mu_b_D" in tasks else np.full(n, np.nan)
    T = tasks["T"].to_numpy(float)
    calx = tasks[[f"cal_x{k}" for k in (1, 2, 3)]].to_numpy(float) if "cal_x1" in tasks else np.full((n, 3), np.nan)
    cale = tasks[[f"cal_eps{k}" for k in (1, 2, 3)]].to_numpy(float) if "cal_eps1" in tasks else np.full((n, 3), np.nan)
    vend = _vend(ea, eb, Va, Vb, xq)
    status = np.full(n, "OK", dtype=object)
    simple = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M18"]
    if model_id in simple:
        pred = MX.rule_value(model_id, xq, Va, Vb, ea, eb)
        sig = ctx["rule_sigma"].get(model_id, 1.0)
        sd = np.sqrt(sig ** 2 + vend)
        return pred, sd, status
    if model_id == "M17":
        pred, fallback = MX.kf_independent(xq, Va, Vb, ea, eb, mu_a, mu_b, T)
        sd = np.sqrt(ctx["rule_sigma"].get("M08", 1.0) ** 2 + vend)
        status = np.where(fallback, "FALLBACK_M08_NO_DIPOLE", "OK")
        return pred, sd, status
    if model_id in ("M20", "M22", "M23"):
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        status[:] = "NOT_IDENTIFIABLE"
        return pred, sd, status
    if model_id in ("M09", "M10", "M11", "M12"):
        K = {"M09": 1, "M10": 2, "M11": 3, "M12": 4}[model_id]
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        prior = ctx["rk_priors"][K]
        base_all = MX.fref_vol(xq, Va, Vb, ea, eb)
        for i in range(n):
            b = min(budget, 3)
            cx = calx[i, :b]; ce = cale[i, :b]
            m = np.isfinite(cx) & np.isfinite(ce)
            cx = cx[m]; ce = ce[m]
            y = ce - MX.fref_vol(cx, Va[i], Vb[i], ea[i], eb[i])
            if len(cx) == 0:
                A = prior["mean"].copy() if model_id == "M12" else np.zeros(K)
                pred[i] = base_all[i] + float((MX.rk_basis(xq[i], K) @ A)[0])
                status[i] = "PRIOR"
            elif len(cx) >= K:
                B = MX.rk_basis(cx, K)
                A, *_ = np.linalg.lstsq(B, y, rcond=None)
                pred[i] = base_all[i] + float((MX.rk_basis(xq[i], K) @ A)[0])
            else:
                # underdetermined: frozen training prior
                B = MX.rk_basis(cx, K)
                try:
                    S_inv = np.linalg.inv(prior["cov"])
                except Exception:
                    S_inv = np.eye(K) * 0.1
                nv = max(ctx["sigma_meas"], 1e-4) ** 2
                Sp = np.linalg.inv(S_inv + B.T @ B / nv)
                A = Sp @ (S_inv @ prior["mean"] + B.T @ y / nv)
                pred[i] = base_all[i] + float((MX.rk_basis(xq[i], K) @ A)[0])
                status[i] = "UNDERDETERMINED_FROZEN_PRIOR"
            sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
        return pred, sd, status
    if model_id == "M13":
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        base = np.exp(xq * np.log(np.maximum(ea, 1e-9)) + (1 - xq) * np.log(np.maximum(eb, 1e-9)))
        for i in range(n):
            b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
            m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
            y = np.log(np.maximum(ce, 1e-9)) - (cx * np.log(ea[i]) + (1 - cx) * np.log(eb[i]))
            B = np.column_stack([cx * (1 - cx), cx * (1 - cx) * (2 * cx - 1)])
            Bq = np.column_stack([xq[i] * (1 - xq[i]), xq[i] * (1 - xq[i]) * (2 * xq[i] - 1)])
            if len(cx) >= 2:
                A, *_ = np.linalg.lstsq(B, y, rcond=None)
            elif len(cx) == 1:
                A = np.array([y[0] / max(cx[0] * (1 - cx[0]), 1e-9), 0.0])
            else:
                A = ctx["ja_prior"]
            pred[i] = base[i] * math.exp(float((Bq @ A)[0]))
            sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
        return pred, sd, status
    if model_id == "M14":
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        for i in range(n):
            b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
            m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
            pts = sorted([(0.0, ea[i]), (1.0, eb[i])] + list(zip(cx, ce)))
            xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
            if len(xs) == 2:
                pred[i] = ea[i] + (eb[i] - ea[i]) * xq[i]
            else:
                try:
                    pred[i] = float(PchipInterpolator(xs, ys, extrapolate=True)(xq[i]))
                except Exception:
                    pred[i] = np.nan
            sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
        return pred, sd, status
    if model_id == "M15":
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        sv = ctx.get("svd")
        base = MX.fref_vol(xq, Va, Vb, ea, eb)
        if sv is None:
            pred[:] = base; status[:] = "SVD_UNAVAILABLE_FALLBACK_FREF"
            sd[:] = np.sqrt(ctx["sigma_meas"] ** 2 + vend)
            return pred, sd, status
        for i in range(n):
            b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
            m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
            if len(cx) == 0:
                pred[i] = base[i]; continue
            k = min(len(cx), len(sv["funcs"]))
            y = ce - MX.fref_vol(cx, Va[i], Vb[i], ea[i], eb[i])
            B = np.column_stack([f(cx) for f in sv["funcs"][:k]])
            Bq = np.column_stack([f(xq[i]) for f in sv["funcs"][:k]])
            try:
                A, *_ = np.linalg.lstsq(B, y, rcond=None)
                pred[i] = base[i] + float((Bq @ A)[0])
            except Exception:
                pred[i] = base[i]
            sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
        return pred, sd, status
    if model_id == "M16":
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        amp2 = ctx["gp"]["amp"] ** 2; ell = ctx["gp"]["length"]
        base = MX.fref_vol(xq, Va, Vb, ea, eb)
        for i in range(n):
            b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
            m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
            if len(cx) == 0:
                pred[i] = base[i]; continue
            y = ce - MX.fref_vol(cx, Va[i], Vb[i], ea[i], eb[i])
            Kcc = amp2 * np.exp(-(cx[:, None] - cx[None, :]) ** 2 / (2 * ell ** 2)) + 1e-6 * np.eye(len(cx))
            kq = amp2 * np.exp(-(xq[i] - cx) ** 2 / (2 * ell ** 2))
            try:
                pred[i] = base[i] + float(kq @ np.linalg.solve(Kcc, y))
            except Exception:
                pred[i] = base[i]
            sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
        return pred, sd, status
    if model_id in ("M19", "M21", "M24"):
        pred = np.full(n, np.nan); sd = np.full(n, np.nan)
        K0 = MX.kf_k(ea) * MX.phi(xq, Va, Vb) + MX.kf_k(eb) * (1 - MX.phi(xq, Va, Vb))
        # For M19 need dipole; fallback to M08 when missing
        if model_id == "M19":
            for i in range(n):
                b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
                m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
                if not (np.isfinite(mu_a[i]) and np.isfinite(mu_b[i])):
                    pred[i] = MX.rule_value("M08", xq[i], Va[i], Vb[i], ea[i], eb[i]); status[i] = "FALLBACK_M08_NO_DIPOLE"; continue
                if len(cx) == 0:
                    pred[i] = MX.rule_value("M08", xq[i], Va[i], Vb[i], ea[i], eb[i]); status[i] = "NOT_IDENTIFIABLE_B0"; continue
                Vm_c = (cx * Va[i] + (1 - cx) * Vb[i]) * 1e-6
                pref_c = AS.NA / (3 * AS.EPS0 * Vm_c)
                mu2 = AS.DEBYE ** 2 / (3 * AS.KB * T[i])
                f = cx * (1 - cx) * mu_a[i] * mu_b[i] * mu2 * pref_c
                Kobs = MX.kf_k(ce)
                K0c = MX.kf_k(ea[i]) * (cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i])) + MX.kf_k(eb[i]) * (1 - cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i]))
                c = float(np.sum(f * (Kobs - K0c)) / max(np.sum(f * f), 1e-18))
                c = float(np.clip(c, -1, 1))
                Vm = (xq[i] * Va[i] + (1 - xq[i]) * Vb[i]) * 1e-6
                fq = xq[i] * (1 - xq[i]) * mu_a[i] * mu_b[i] * mu2 * AS.NA / (3 * AS.EPS0 * Vm)
                pred[i] = float(MX.kf_invert(K0[i] + c * fq))
                sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
            return pred, sd, status
        if model_id == "M24":
            for i in range(n):
                b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
                m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
                if len(cx) < 2:
                    pred[i] = np.nan; status[i] = "NOT_IDENTIFIABLE_B1_MIDPOINT"; continue
                Kobs = MX.kf_k(ce)
                K0c = MX.kf_k(ea[i]) * (cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i])) + MX.kf_k(eb[i]) * (1 - cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i]))
                g = cx * (1 - cx) * (2 * cx - 1)
                lam = float(np.sum(g * (Kobs - K0c)) / max(np.sum(g * g), 1e-18))
                gq = xq[i] * (1 - xq[i]) * (2 * xq[i] - 1)
                pred[i] = float(MX.kf_invert(K0[i] + lam * gq))
                sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
            return pred, sd, status
        if model_id == "M21":
            kgrid = np.array([0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50], float)
            for i in range(n):
                b = min(budget, 3); cx = calx[i, :b]; ce = cale[i, :b]
                m = np.isfinite(cx) & np.isfinite(ce); cx = cx[m]; ce = ce[m]
                if len(cx) < 2:
                    pred[i] = np.nan; status[i] = "NOT_IDENTIFIABLE_B1"; continue
                Kobs = MX.kf_k(ce)
                K0c = MX.kf_k(ea[i]) * (cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i])) + MX.kf_k(eb[i]) * (1 - cx * Va[i] / (cx * Va[i] + (1 - cx) * Vb[i]))
                s = 4 * cx * (1 - cx)
                best = (np.inf, None, None)
                for ka in kgrid:
                    f = np.clip(ka * s / (1 + ka * s), 0, 1)
                    dK = float(np.sum(f * (K0c - Kobs)) / max(np.sum(f * f), 1e-18))
                    if dK < 0:
                        dK = 0.0
                    res = float(np.sum((Kobs - K0c + dK * f) ** 2))
                    if res < best[0]:
                        best = (res, ka, dK)
                _, ka, dK = best
                sq = xq[i] * (1 - xq[i])
                fq = np.clip(ka * 4 * sq / (1 + ka * 4 * sq), 0, 1)
                pred[i] = float(MX.kf_invert(K0[i] - dK * fq))
                sd[i] = np.sqrt(ctx["sigma_meas"] ** 2 + vend[i])
            return pred, sd, status
    return np.full(n, np.nan), np.full(n, np.nan), np.full(n, "MODEL_NOT_IMPLEMENTED", dtype=object)


def build_context_light(train_curves, train_pts, all_curves, seed=20261218):
    """Light context for inverse/secondary runs: RK coefficients/priors, GP amplitude and simple coefficient prior."""
    pieces = _pieces(train_curves, train_pts)
    coeff, sigma = _fit_curve_coeffs(pieces, K=4)
    rk_priors = {}
    for K in (1, 2, 3, 4):
        Y = coeff[[f"A{j}" for j in range(K)]].to_numpy(float)
        mean = Y.mean(axis=0)
        cov = np.cov(Y, rowvar=False) if len(Y) > K + 2 else np.eye(K) * 10
        cov = np.atleast_2d(cov)
        cov = cov + np.eye(K) * (0.05 + 0.02 * float(np.mean(np.diag(cov))))
        rk_priors[K] = {"mean": mean, "cov": cov}
    ja_prior = np.zeros(2)
    try:
        rows = []
        for cid, d in pieces.items():
            x, eps, ea, eb = d["x"], d["eps"], d["ea"], d["eb"]
            if len(x) >= 3:
                y = np.log(np.maximum(eps, 1e-9)) - (x * np.log(ea) + (1 - x) * np.log(eb))
                B = np.column_stack([x * (1 - x), x * (1 - x) * (2 * x - 1)])
                rows.append(np.linalg.lstsq(B, y, rcond=None)[0])
        if rows:
            ja_prior = np.mean(rows, axis=0)
    except Exception:
        pass
    gp = _gp_context(pieces)
    priors = {}
    try:
        priors["simple"] = CO.CoeffPrior(train_curves, coeff, K=4, kind="simple", seed=seed)
        priors["ridge"] = CO.CoeffPrior(train_curves, coeff, K=4, kind="ridge", seed=seed)
    except Exception:
        pass
    rule_sigma = {}
    for m in ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M18"]:
        sq = []
        for d in pieces.values():
            pred = MX.rule_value(m, d["x"], d["Va"], d["Vb"], d["ea"], d["eb"])
            sq.extend((d["eps"] - pred).tolist())
        rule_sigma[m] = max(float(np.sqrt(np.mean(np.square(sq)))) if sq else 1.0, 0.05)
    return {"sigma_meas": sigma, "rk_priors": rk_priors, "ja_prior": ja_prior, "svd": None,
            "gp": gp, "all_curves": all_curves, "train_curves": train_curves, "train_pts": train_pts,
            "seed": seed, "rule_sigma": rule_sigma, "gp44": None, "coeff_priors": priors,
            "train_coeffs": coeff}
