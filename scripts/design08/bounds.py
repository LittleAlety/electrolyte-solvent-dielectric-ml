#!/usr/bin/env python
"""DESIGN-08 WP09-12: Lipschitz envelopes, compatibility, minimax midpoint, endpoint uncertainty."""
from __future__ import annotations

import math
import numpy as np


def phi(x, Va, Vb):
    x = np.asarray(x, float)
    return x * Va / (x * Va + (1 - x) * Vb)


def F0(x, ea, eb, Va, Vb):
    p = phi(x, Va, Vb)
    return p * ea + (1 - p) * eb


def q(x):
    x = np.asarray(x, float)
    return x * (1 - x)


def obs_zr(m, y, delta, ea, eb, Va, Vb):
    m = np.asarray(m, float); y = np.asarray(y, float); delta = np.asarray(delta, float)
    qm = q(m)
    z = (y - F0(m, ea, eb, Va, Vb)) / qm
    r = delta / qm
    return z, r


def envelope(x, m, z, r, L, ea, eb, Va, Vb):
    """h_low=max_i(z_i-r_i-L|x-m_i|); h_high=min_i(z_i+r_i+L|x-m_i|). b>=1 or explicit anchor required."""
    x = np.atleast_1d(np.asarray(x, float))
    m = np.asarray(m, float); z = np.asarray(z, float); r = np.asarray(r, float)
    if len(m) == 0:
        raise ValueError("b=0 with no anchor/amplitude bound: h constant is unconstrained")
    low = np.max(z[:, None] - r[:, None] - L * np.abs(x[None, :] - m[:, None]), axis=0)
    high = np.min(z[:, None] + r[:, None] + L * np.abs(x[None, :] - m[:, None]), axis=0)
    F_lo = F0(x, ea, eb, Va, Vb) + q(x) * low
    F_hi = F0(x, ea, eb, Va, Vb) + q(x) * high
    return low, high, F_lo, F_hi


def compatible(m, z, r, L, tol=1e-12):
    if len(m) == 0:
        return True, 0.0
    low, high, _, _ = envelope(np.asarray(m, float), m, z, r, L, 1.0, 1.0, 1.0, 1.0)  # F0 cancels for h compatibility
    gap = float(np.max(low - high))
    return gap <= tol, gap


def amplitude_envelope(x, hmin, hmax, m=None, z=None, r=None, L=None, ea=1.0, eb=1.0, Va=1.0, Vb=1.0):
    """b=0 with traceable amplitude bound [hmin,hmax]; optionally intersect with Lipschitz observations."""
    x = np.atleast_1d(np.asarray(x, float))
    low = np.full_like(x, float(hmin)); high = np.full_like(x, float(hmax))
    if m is not None and len(m) > 0 and L is not None:
        l2, h2, _, _ = envelope(x, m, z, r, L, ea, eb, Va, Vb)
        low = np.maximum(low, l2); high = np.minimum(high, h2)
    return F0(x, ea, eb, Va, Vb) + q(x) * low, F0(x, ea, eb, Va, Vb) + q(x) * high, low, high


def midpoint_radius_constant():
    """sup_{x in [0,1]} q(x)|x-1/2| = 1/(12 sqrt(3)) at (3 +- sqrt(3))/6."""
    c = 1.0 / (12.0 * math.sqrt(3.0))
    return {"constant": c, "x_star_1": (3 - math.sqrt(3)) / 6, "x_star_2": (3 + math.sqrt(3)) / 6,
            "minimax_radius_for_L": c, "note": "for h in Lip(L), one exact midpoint m=1/2 delta=0; this is classical Lipschitz interpolation geometry, not claimed as new"}


def R_of_m(m, L, delta, xgrid=None):
    """R(m)=max_x q(x)[L|x-m|+delta/q(m)] (conditional upper bound of midpoint-style estimator)."""
    if xgrid is None:
        xgrid = np.linspace(0, 1, 20001)
    x = np.asarray(xgrid, float); m = float(m)
    qm = max(q(m), 1e-15)
    vals = q(x) * (L * np.abs(x - m) + delta / qm)
    j = int(np.argmax(vals))
    return float(vals[j]), float(x[j])


def endpoint_uncertainty_F0(x, ea, eb, Va, Vb, dea, deb, dVa, dVb, corr="unknown"):
    """Conservative worst-case F0 interval under endpoint/volume error boxes; no independence assumption."""
    x = np.atleast_1d(np.asarray(x, float))
    ea_s = [ea - dea, ea + dea]; eb_s = [eb - deb, eb + deb]
    Va_s = [Va - dVa, Va + dVa]; Vb_s = [Vb - dVb, Vb + dVb]
    lo = np.full(len(x), np.inf); hi = np.full(len(x), -np.inf)
    for a in ea_s:
        for b in eb_s:
            for va in Va_s:
                for vb in Vb_s:
                    if va <= 0 or vb <= 0:
                        continue
                    f = F0(x, a, b, va, vb)
                    lo = np.minimum(lo, f); hi = np.maximum(hi, f)
    return lo, hi


def decision_at(x, t, tau, m, y, delta, L, ea, eb, Va, Vb, endpoint_unc=None):
    """Return decision at fixed x using envelope bounds and witness existence."""
    x = float(x)
    if len(m) == 0 and L is None and endpoint_unc is None:
        return {"state": "UNBOUNDED", "reason": "b=0 without amplitude/anchor/derivative bound: constant h unconstrained", "witness_id": None}
    if len(m) == 0:
        # amplitude bound needed; caller should use amplitude_envelope
        return {"state": "UNRESOLVED", "reason": "no observation and no explicit amplitude bound", "witness_id": None}
    z, r = obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, gap = compatible(m, z, r, L)
    if not ok:
        return {"state": "ASSUMPTION_CONFLICT", "reason": f"no h satisfies observations: max(h_low-h_high)={gap:.3e}", "witness_id": None}
    low, high, Flo, Fhi = envelope(np.array([x]), m, z, r, L, ea, eb, Va, Vb)
    lo = float(Flo[0]); hi = float(Fhi[0])
    if endpoint_unc is not None:
        elo, ehi = endpoint_unc
        lo = min(lo + elo, lo + ehi); hi = max(hi + elo, hi + ehi)
    if lo > hi:
        return {"state": "ASSUMPTION_CONFLICT", "reason": "lower > upper after uncertainty propagation", "witness_id": None}
    lo_c = lo >= t - tau and hi <= t + tau
    hi_miss_hi = lo > t + tau; lo_miss_lo = hi < t - tau
    if lo_c:
        return {"state": "GUARANTEED_HIT", "lower": lo, "upper": hi, "reason": "all feasible curves within tolerance", "witness_id": "envelope_extremes"}
    if hi_miss_hi or lo_miss_lo:
        return {"state": "GUARANTEED_MISS", "lower": lo, "upper": hi, "reason": "all feasible curves outside tolerance on one side", "witness_id": "envelope_extremes"}
    # crossing: legal lower and upper envelope curves are witnesses if compatible
    return {"state": "AMBIGUOUS" if ok else "UNRESOLVED", "lower": lo, "upper": hi,
            "reason": "both a feasible hit and a feasible miss witness exist in the Lipschitz feasible set",
            "witness_id": "h_low/h_high"}


def envelope_at_candidates(xs, m, z, r, L, ea, eb, Va, Vb):
    xs = np.atleast_1d(np.asarray(xs, float))
    low, high, Flo, Fhi = envelope(xs, m, z, r, L, ea, eb, Va, Vb)
    return {"F_low": Flo, "F_high": Fhi, "h_low": low, "h_high": high}


if __name__ == "__main__":
    c = midpoint_radius_constant()
    print(c)
    # numerical check
    x = np.linspace(0, 1, 100001)
    print("numeric sup", float(np.max(np.abs(q(x) * (x - 0.5)))))
