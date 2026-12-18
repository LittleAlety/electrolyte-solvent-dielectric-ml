#!/usr/bin/env python
"""DESIGN-08 WP17-18: fixed/sequential acquisition on a discrete grid; cost lower/upper bounds."""
from __future__ import annotations

import itertools
import numpy as np
import bounds as B


def envelope_width_at(xs, m, y, delta, L, ea, eb, Va, Vb, target_x):
    """Max width of F envelope on candidate set xs (or at target_x)."""
    if len(m) == 0:
        return np.inf
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, _ = B.compatible(m, z, r, L)
    if not ok:
        return np.inf
    low, high, Flo, Fhi = B.envelope(np.asarray(xs, float), m, z, r, L, ea, eb, Va, Vb)
    return float(np.max(Fhi - Flo))


def worst_target_error(m, y, delta, L, ea, eb, Va, Vb, xs, t):
    """min_x sup_F |F(x)-t| over discrete X using envelope extremes (exact within envelope)."""
    if len(m) == 0:
        return np.inf, None
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, _ = B.compatible(m, z, r, L)
    if not ok:
        return np.inf, None
    xs = np.asarray(xs, float)
    low, high, Flo, Fhi = B.envelope(xs, m, z, r, L, ea, eb, Va, Vb)
    worst = np.maximum(np.abs(Flo - t), np.abs(Fhi - t))
    j = int(np.argmin(worst))
    return float(worst[j]), float(xs[j])


def compare_designs(ea, eb, Va, Vb, t, tau, L, y_true_fn, delta=0.0, allowed=None, max_b=3):
    """Fixed-design, sequential midpoint-then-best, and oracle-min-b on small grid.
    y_true_fn(x) returns exact measurement (synthetic in tests / PCHIP in examples)."""
    if allowed is None:
        allowed = np.round(np.linspace(0.05, 0.95, 19), 4)
    allowed = np.asarray(allowed, float)
    targets = np.arange(0.1, 0.901, 0.05)
    rows = []
    def eval_design(design):
        m = np.asarray(design, float); y = np.asarray([y_true_fn(x) for x in m], float); dd = np.full(len(m), delta)
        z, r = B.obs_zr(m, y, dd, ea, eb, Va, Vb); ok, _ = B.compatible(m, z, r, L)
        if not ok:
            return np.inf, np.inf, 0
        vals = []
        for x in targets:
            low, high, Flo, Fhi = B.envelope(np.array([x]), m, z, r, L, ea, eb, Va, Vb)
            vals.append(float(np.max(Fhi - Flo)))
        # target error at fixed candidate set: compute envelope at allowed, min worst
        return float(np.mean(vals)), float(np.max(vals)), len(m)
    best_fixed = {}
    for b in range(1, max_b + 1):
        best = None
        for design in itertools.combinations(allowed, b):
            mae_w, max_w, _ = eval_design(design)
            if best is None or max_w < best[0]:
                best = (max_w, design)
        best_fixed[b] = best
    # sequential: first nearest midpoint, then choose next minimizing max width
    seq = [float(allowed[np.argmin(np.abs(allowed - 0.5))])]
    seq_rows = {}
    for b in range(1, max_b + 1):
        if b > 1:
            cand = [x for x in allowed if x not in seq]
            best = None
            for x in cand:
                mw, _, _ = eval_design(seq + [x])
                if best is None or mw < best[0]:
                    best = (mw, x)
            if best is not None:
                seq.append(best[1])
        mw, _, _ = eval_design(seq)
        seq_rows[b] = (mw, tuple(seq))
    # oracle minimal b per target (evaluate each fixed design on each target, choose first b meeting tau on target worst error)
    oracle = []
    for x in targets:
        got = None
        for b in range(1, max_b + 1):
            best_t = None
            for design in itertools.combinations(allowed, b):
                m = np.asarray(design, float); y = np.asarray([y_true_fn(z) for z in m], float); dd = np.full(len(m), delta)
                z, r = B.obs_zr(m, y, dd, ea, eb, Va, Vb); ok, _ = B.compatible(m, z, r, L)
                if not ok:
                    continue
                low, high, Flo, Fhi = B.envelope(np.array([x]), m, z, r, L, ea, eb, Va, Vb)
                worst = float(max(abs(Flo[0] - t), abs(Fhi[0] - t)))
                if best_t is None or worst < best_t:
                    best_t = worst
            if best_t is not None and best_t <= tau:
                got = b; break
        oracle.append(got if got is not None else max_b + 1)
    out = {"best_fixed": {b: {"max_envelope_width": v[0], "design": list(v[1])} for b, v in best_fixed.items()},
           "sequential_midpoint": {b: {"max_envelope_width": v[0], "design": list(v[1])} for b, v in seq_rows.items()},
           "oracle_min_b": {"values": oracle, "mean": float(np.mean(oracle)), "note": "oracle uses true curve; strategy cost is not proven minimal"}}
    return out
