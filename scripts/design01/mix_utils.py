#!/usr/bin/env python
"""Shared helpers for DESIGN-01 mixture rules (volume-fraction based, RK calibration).

Used by design_benchmark_eval.py, experiment_acquisition.py, blind_design_cases.py,
endpoint_error_decomposition.py, endpoint_error_by_stratum.py.
"""

from __future__ import annotations

import numpy as np


def phi_from_x(x, vm1, vm2):
    """Ideal-mixing volume fraction of component 1 given molar volumes V1, V2."""
    x = np.asarray(x, float)
    return x * vm1 / (x * vm1 + (1 - x) * vm2)


def rules(x, phi, e1, e2):
    """Classical mixing rules; phi is the volume fraction of component 1."""
    x = np.asarray(x, float); phi = np.asarray(phi, float)
    out = {}
    out["mole_linear"] = x * e1 + (1 - x) * e2
    out["vol_linear"] = phi * e1 + (1 - phi) * e2
    out["lichtenecker"] = np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
    out["looyenga"] = (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
    cm1 = (e1 - 1) / (e1 + 2); cm2 = (e2 - 1) / (e2 + 2)
    cm = phi * cm1 + (1 - phi) * cm2
    out["cm"] = (1 + 2 * cm) / (1 - cm)
    # Jouyban-Acree (mole-fraction log-additive; identical to a Redlich-Kister k=0 in log space)
    out["jouyban"] = np.exp(x * np.log(e1) + (1 - x) * np.log(e2))
    return out


def rk_basis(x):
    """Redlich-Kister basis x(1-x)[1, (2x-1), (2x-1)^2]."""
    x = np.asarray(x, float)
    z = 2 * x - 1
    return np.column_stack([x * (1 - x), x * (1 - x) * z, x * (1 - x) * z ** 2])


def fit_rk(xcal, resid, n_coef=3):
    """Redlich-Kister coefficients.

    n_coef=1: fit only a1 (consistent 1-point parameterisation);
    n_coef=3: fit a1, a2, a3 (3-point parameterisation).
    """
    A = rk_basis(xcal)[:, :n_coef]
    coef, *_ = np.linalg.lstsq(A, np.asarray(resid, float), rcond=None)
    return coef


def apply_rk(x, coef):
    coef = np.asarray(coef, float)
    return rk_basis(x)[:, :len(coef)] @ coef
