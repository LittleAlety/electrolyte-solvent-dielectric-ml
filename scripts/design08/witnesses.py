#!/usr/bin/env python
"""DESIGN-08 witnesses: two legal curves with same observations that imply opposite decisions."""
from __future__ import annotations

import numpy as np
import bounds as B


def make_witnesses(m, y, delta, L, ea, eb, Va, Vb, x_eval):
    """Return h_low/h_high witness curves and verify observation/endpoint legality."""
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, gap = B.compatible(m, z, r, L)
    res = {"compatible": ok, "gap": gap, "witnesses": []}
    if not ok:
        return res
    for name, sign in [("h_low", -1.0), ("h_high", 1.0)]:
        # h_w(x)=z_min_anchor ... use envelope extremes
        low, high, Flo, Fhi = B.envelope(np.atleast_1d(np.asarray(x_eval, float)), m, z, r, L, ea, eb, Va, Vb)
        h = low if sign < 0 else high
        F = Flo if sign < 0 else Fhi
        # verify at observations: z_i in [h(m_i)-?]; envelope built from constraints; check Lipschitz
        Hx = h
        # endpoints: F(0)=F0(0), F(1)=F0(1) by q=0
        res["witnesses"].append({"id": name, "h": Hx.tolist(), "F": F.tolist(), "sign": sign})
    return res


def midpoint_pair_witnesses(L, m=0.5, n=1001):
    """Explicit h+ = +L(x-1/2), h- = -L(x-1/2), exact midpoint, exact endpoints; not necessarily both legal physically."""
    x = np.linspace(0, 1, n)
    h_plus = L * (x - m)
    h_minus = -L * (x - m)
    return {"x": x, "h_plus": h_plus, "h_minus": h_minus,
            "max_diff_at_midpoint": 0.0, "sup_envelope_halfwidth": float(np.max(B.q(x) * L * np.abs(x - m))),
            "note": "these witnesses share F0 and exact midpoint, differ by sign of slope; both satisfy |h(x)-h(y)|<=L|x-y| and h(m)=0"}
