"""The published dielectric equation broadens only the third process."""

import importlib.util
from pathlib import Path

import pytest

MODULE = (
    __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b775_dielectric_spectra/model_vs_measured.py"
)
SPEC = importlib.util.spec_from_file_location("b775_equation3", MODULE)
MODEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODEL)


def test_static_limit_includes_all_three_strengths():
    actual = MODEL.published_response(0.0, 4.0, [(2.0, 20.0), (3.0, 150.0)], (6.0, 1000.0), 0.8)
    assert actual.real == pytest.approx(15.0)
    assert actual.imag == pytest.approx(0.0)


def test_beta_does_not_broaden_the_two_fast_processes():
    fast = [(2.0, 20.0), (3.0, 150.0)]
    actual = MODEL.published_response(1e9, 4.0, fast, None, 0.8)
    assert actual == pytest.approx(MODEL.eps_complex(1e9, 4.0, fast, 1.0))


def test_broadening_applies_to_the_ns_scale_third_process():
    frequency = 1e9
    omega = 2 * 3.141592653589793 * frequency
    expected = (
        4.0
        + 2.0 / (1 + 1j * omega * 20e-12)
        + 3.0 / (1 + 1j * omega * 150e-12)
        + 6.0 / (1 + (1j * omega * 1e-9) ** 0.8)
    )
    actual = MODEL.published_response(
        frequency, 4.0, [(2.0, 20.0), (3.0, 150.0)], (6.0, 1000.0), 0.8
    )
    assert actual == pytest.approx(expected)
