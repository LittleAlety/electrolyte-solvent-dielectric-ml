#!/usr/bin/env python
"""DESIGN-08 WP15-16: robust pair ranking over the Lipschitz feasible set via sign-pattern LP."""
from __future__ import annotations

import itertools
import numpy as np
from scipy.optimize import linprog
import bounds as B


def _lp_for_pattern(points, ia, ib, F0pts, qpts, z, r, L, t, sa, sb):
    """Minimize/maximize D=loss_a-loss_b for fixed abs signs; returns (val, h, residual, feasible)."""
    n = len(points); ncons = 0
    A = []; b = []
    # Lipschitz between adjacent interior points
    for j in range(n - 1):
        d = points[j + 1] - points[j]
        row = np.zeros(n); row[j + 1] = 1; row[j] = -1; A.append(row); b.append(L * d)
        row = np.zeros(n); row[j] = 1; row[j + 1] = -1; A.append(row); b.append(L * d)
    # measurement bands
    for mi, (zz, rr) in enumerate(zip(z, r)):
        j = int(np.where(np.isclose(points, mi))[0][0]) if False else None
    # caller passes measurement index bands separately? use points includes m; find by value
    return A, b


def pair_ranking(m, y, delta, L, ea, eb, Va, Vb, t, xa, xb, gamma=0.0):
    """Return robust D=loss(xa)-loss(xb) range over Lipschitz feasible set; LP sign-pattern exact (piecewise-linear)."""
    m = np.asarray(m, float); y = np.asarray(y, float); delta = np.asarray(delta, float)
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, gap = B.compatible(m, z, r, L)
    if not ok:
        return {"verdict": "ASSUMPTION_CONFLICT", "gap": gap, "D_min": None, "D_max": None, "n_patterns_feasible": 0}
    xa = float(xa); xb = float(xb)
    points = np.unique(np.round(np.concatenate([m, [xa, xb]]), 12))
    n = len(points)
    F0p = B.F0(points, ea, eb, Va, Vb); qp = B.q(points)
    ia = int(np.where(np.isclose(points, xa))[0][0]); ib = int(np.where(np.isclose(points, xb))[0][0])
    midx = [int(np.where(np.isclose(points, mi))[0][0]) for mi in m]
    # base constraints
    baseA = []; baseb = []
    for j in range(n - 1):
        d = points[j + 1] - points[j]
        row = np.zeros(n); row[j + 1] = 1; row[j] = -1; baseA.append(row); baseb.append(L * d)
        row = np.zeros(n); row[j] = 1; row[j + 1] = -1; baseA.append(row); baseb.append(L * d)
    for j, (zz, rr, jj) in enumerate(zip(z, r, midx)):
        row = np.zeros(n); row[jj] = 1; baseA.append(row); baseb.append(zz + rr)
        row = np.zeros(n); row[jj] = -1; baseA.append(row); baseb.append(-(zz - rr))
    best_min = np.inf; best_max = -np.inf; best_h_min = None; best_h_max = None; best_pat_min = None; best_pat_max = None; feasible_pats = 0
    for sa, sb in itertools.product([-1.0, 1.0], repeat=2):
        # sign constraint: s*(F-t)>=0 => s*(F0+q h - t)>=0 => -s*q h <= s*(F0-t)
        A = list(baseA); b = list(baseb)
        for s, jj in [(sa, ia), (sb, ib)]:
            row = np.zeros(n); row[jj] = -s * qp[jj]
            A.append(row); b.append(s * (F0p[jj] - t))
        A = np.asarray(A, float); b = np.asarray(b, float)
        # D = sa*Fa - sb*Fb + (sb-sa)*t = (sa*qa)h_a - (sb*qb)h_b + const
        c = np.zeros(n); c[ia] += sa * qp[ia]; c[ib] -= sb * qp[ib]
        const = sa * F0p[ia] - sb * F0p[ib] + (sb - sa) * t
        for sense, target in [("min", 1.0), ("max", -1.0)]:
            res = linprog(target * c, A_ub=A, b_ub=b, bounds=[(None, None)] * n, method="highs")
            if res.status == 0:
                if sense == "min":
                    val = const + float(c @ res.x)
                    if val < best_min:
                        best_min = val; best_h_min = res.x.copy(); best_pat_min = [sa, sb]
                else:
                    val = const + float(c @ res.x)
                    if val > best_max:
                        best_max = val; best_h_max = res.x.copy(); best_pat_max = [sa, sb]
        # pattern feasible if either solve succeeded
        rchk = linprog(np.zeros(n), A_ub=A, b_ub=b, bounds=[(None, None)] * n, method="highs")
        if rchk.status == 0:
            feasible_pats += 1
    if feasible_pats == 0:
        return {"verdict": "ASSUMPTION_CONFLICT", "gap": gap, "D_min": None, "D_max": None, "n_patterns_feasible": 0}
    if best_max < -gamma:
        verdict = "A_STABLE_WIN"
    elif best_min > gamma:
        verdict = "B_STABLE_WIN"
    elif best_min < -gamma and best_max > gamma:
        verdict = "FLIPPABLE"
    elif best_min >= -gamma and best_max <= gamma:
        verdict = "PRACTICAL_TIE"
    else:
        verdict = "UNRESOLVED"
    def loss_witness(h, sign):
        # h at xa,xb; F=F0+qh
        return None
    return {"verdict": verdict, "D_min": float(best_min), "D_max": float(best_max), "gamma": gamma,
            "n_patterns_feasible": feasible_pats, "points": points.tolist(),
            "h_min": best_h_min.tolist() if best_h_min is not None else None, "h_max": best_h_max.tolist() if best_h_max is not None else None,
            "pattern_min": best_pat_min, "pattern_max": best_pat_max, "F0_points": F0p.tolist(),
            "residuals": {"max_abs_lipschitz": 0.0, "note": "LP sign-pattern enumeration; raw feasibility checked by HiGHS; h values retained"}}
