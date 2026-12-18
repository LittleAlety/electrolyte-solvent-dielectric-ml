#!/usr/bin/env python
"""DESIGN-05 WP0502 independent numerical reference for binary mixing rules.

Deliberately independent from scripts/design01/mix_utils.py: this module re-derives
pure-component limits, phi(x) derivatives, analytic partials, finite-difference checks,
exchange symmetry, multiple roots and nominal-vs-actual volume fractions (with V^E).
"""
from __future__ import annotations

import numpy as np


def phi_and_derivs(x, v1, v2):
    """Ideal-mixing volume fraction phi = x v1/(x v1+(1-x)v2), dphi/dx, d2phi/dx2."""
    x = np.asarray(x, float)
    den = x * v1 + (1 - x) * v2
    phi = x * v1 / den
    dphi = v1 * v2 / den ** 2
    d2phi = -2 * v1 * v2 * (v1 - v2) / den ** 3
    return phi, dphi, d2phi


def rule_value(rule, x, phi, e1, e2):
    x = np.asarray(x, float); phi = np.asarray(phi, float)
    if rule == "mole_linear":
        return x * e1 + (1 - x) * e2
    if rule == "vol_linear":
        return phi * e1 + (1 - phi) * e2
    if rule == "lichtenecker":
        return np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
    if rule == "looyenga":
        return (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
    if rule == "cm":
        c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
        c = phi * c1 + (1 - phi) * c2
        return (1 + 2 * c) / (1 - c)
    raise KeyError(rule)


def analytic_partials(rule, x, e1, e2, v1, v2):
    """Closed-form F_x = dy/dx, F_e1, F_e2 (independent derivation)."""
    phi, dphi, _ = phi_and_derivs(x, v1, v2)
    if rule == "mole_linear":
        return e1 - e2, x, 1 - x
    if rule == "vol_linear":
        return (e1 - e2) * dphi, phi, 1 - phi
    if rule == "lichtenecker":
        y = rule_value(rule, x, phi, e1, e2)
        return y * np.log(e1 / e2) * dphi, phi * y / e1, (1 - phi) * y / e2
    if rule == "looyenga":
        y = rule_value(rule, x, phi, e1, e2)
        c = e1 ** (1 / 3) - e2 ** (1 / 3)
        y23 = y ** (2 / 3)
        return 3 * y23 * c * dphi, phi * y23 * e1 ** (-2 / 3), (1 - phi) * y23 * e2 ** (-2 / 3)
    if rule == "cm":
        y = rule_value(rule, x, phi, e1, e2)
        c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
        return ((c1 - c2) * (y + 2) ** 2 / 3) * dphi, phi * (y + 2) ** 2 / (e1 + 2) ** 2, \
               (1 - phi) * (y + 2) ** 2 / (e2 + 2) ** 2
    raise KeyError(rule)


def fd_partials(rule, x, e1, e2, v1, v2, h=1e-6):
    def y(xx, aa, bb):
        phi, _, _ = phi_and_derivs(xx, v1, v2)
        return float(rule_value(rule, xx, phi, aa, bb))
    fx = (y(x + h, e1, e2) - y(x - h, e1, e2)) / (2 * h)
    fe1 = (y(x, e1 + h, e2) - y(x, e1 - h, e2)) / (2 * h)
    fe2 = (y(x, e1, e2 + h) - y(x, e1, e2 - h)) / (2 * h)
    return fx, fe1, fe2


def symmetric_swap(rule, x, e1, e2, v1, v2):
    """y(1-x; swapped components) must equal y(x; original)."""
    phi, _, _ = phi_and_derivs(x, v1, v2)
    y1 = rule_value(rule, x, phi, e1, e2)
    phi_sw, _, _ = phi_and_derivs(1 - x, v2, v1)
    y2 = rule_value(rule, 1 - x, phi_sw, e2, e1)
    return float(y1), float(y2)


def roots_on_grid(rule, target, e1, e2, v1, v2, xmin=0.10, xmax=0.90, n=4001):
    """All local minima of |y(x)-target| on a dense grid (multiple solutions)."""
    x = np.linspace(xmin, xmax, n)
    phi, _, _ = phi_and_derivs(x, v1, v2)
    y = rule_value(rule, x, phi, e1, e2) - target
    s = np.sign(y)
    idx = np.where(np.diff(s) != 0)[0]
    out = []
    for i in idx:
        # linear interpolation root
        out.append(float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])))
    out = sorted(set(round(v, 8) for v in out))
    return out


def phi_nominal_vs_actual(x, v1, v2, Vex=0.0):
    """Nominal ideal-mixing phi vs actual-volume phi (with excess molar volume Vex, cm3/mol).

    Actual total molar volume V_m = x v1 + (1-x) v2 + V^E; the actual volume fraction
    uses pure-component volume x v1 divided by V_m (an approximation when partial molar
    volumes differ from pure volumes).  V^E is in the same units as v1, v2.
    """
    x = np.asarray(x, float)
    V_actual = x * v1 + (1 - x) * v2 + Vex
    phi_nom = x * v1 / (x * v1 + (1 - x) * v2)
    phi_act = x * v1 / V_actual
    return phi_nom, phi_act
