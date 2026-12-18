"""Analytic and synthetic checks for descriptive spectral baselines."""

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SPEC = importlib.util.spec_from_file_location(
    "standard_families", ROOT / "scripts/b775_dielectric_spectra/fit_standard_families_20261215.py"
)
MODEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODEL)


@pytest.mark.parametrize("family", MODEL.FAMILIES)
def test_endpoints_loss_and_frequency_symmetry(family):
    f = np.logspace(3, 22, 100)
    actual = MODEL.kernel(family, f, 1e-10, 0.5)
    assert MODEL.kernel(family, 0.0, 1e-10, 0.5) == 1
    assert abs(actual[-1]) < 1e-5
    assert np.all(-actual.imag >= 0)
    np.testing.assert_allclose(MODEL.kernel(family, -f, 1e-10, 0.5), actual.conj())


def test_debye_limits_and_distinct_exponent_meanings():
    # At omega*tau=1: CD(beta=.5) has phase -pi/8, whereas CC(q=.5)
    # has real part exactly .5. This catches a common CD/CC substitution.
    f = 1 / (2*math.pi*1e-10)
    cd = MODEL.kernel("Cole-Davidson", f, 1e-10, 0.5)
    cc = MODEL.kernel("Cole-Cole", f, 1e-10, 0.5)
    assert cd == pytest.approx(2**(-0.25) * complex(math.cos(math.pi/8), -math.sin(math.pi/8)))
    assert cc.real == pytest.approx(0.5)
    assert abs(cd-cc) > 0.1
    for family in MODEL.FAMILIES:
        assert MODEL.kernel(family, f, 1e-10, 1) == pytest.approx(0.5-0.5j)


def test_cd_loss_peak_is_not_debye_peak_for_beta_half():
    tau = 1e-10
    peak = math.sqrt(3)/(2*math.pi*tau)
    loss = lambda f: -MODEL.kernel("Cole-Davidson", f, tau, 0.5).imag
    assert loss(peak) > loss(peak*0.999)
    assert loss(peak) > loss(peak*1.001)
    assert loss(peak) > loss(1/(2*math.pi*tau))


@pytest.mark.parametrize("family", MODEL.FAMILIES)
def test_synthetic_recovery_matches_entire_real_curve(family):
    f = np.linspace(1e9, 18e9, 18)
    parameters = [3.0, 12.0, -10.2] + ([] if family == "Debye" else [0.65])
    y = MODEL.predict(family, f, parameters)
    fit, prediction = MODEL.fit_curve(family, f, y)
    assert fit["status"] == "CONVERGED_NUMERICAL_FIT"
    assert fit["rmse"] < 1e-8
    np.testing.assert_allclose(prediction, y, atol=1e-8)
    assert fit["physical_identification_claim"] is False
    assert len(fit["attempts"]) == (5 if family == "Debye" else 15)


def test_source_curve_units_exclude_polynomial_endpoints_and_keep_non_neat():
    groups, excluded = MODEL.load_curves()
    assert len(groups) == 64
    assert excluded == {"EPS_POLY_EXTRAP_0": 64}
    assert sum(k[-1] == "nominal_neat_ionic_liquid" for k in groups) == 62
    assert all(len(records) == 18 for records in groups.values())
    assert len({r[2] for records in groups.values() for r in records}) == 1152
    assert MODEL.PROTOCOL["split_policy"].startswith("no train/test split")


def test_source_drift_fails_closed(tmp_path):
    source = tmp_path / MODEL.SOURCE
    source.parent.mkdir(parents=True)
    source.write_bytes((ROOT / MODEL.SOURCE).read_bytes() + b"\n")
    with pytest.raises(ValueError, match="hash changed"):
        MODEL.load_curves(tmp_path)


@pytest.mark.parametrize("tau,shape", [(0, 1), (float("nan"), 1), (1e-10, 0), (1e-10, 1.1)])
def test_invalid_domain_rejected(tau, shape):
    with pytest.raises(ValueError):
        MODEL.kernel("Cole-Davidson", [1e9], tau, shape)
