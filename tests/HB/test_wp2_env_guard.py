#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tests for the WP2 pinned-interpreter guard and the bootstrap script (task t19).

The guard is the thing that must fail closed, so its verdict has to be testable
without actually launching a wrong interpreter -- ``environment_report`` takes
injected versions for exactly that reason.

Pinned invariants:

* the real interpreter (when these tests run under it) matches the pin;
* a wrong python / rdkit / numpy / missing module is reported, never tolerated;
* ``require_pinned_environment`` raises ``SystemExit`` whose text tells the user
  to run ``scripts/bootstrap_wp2_env.ps1`` and names Python 3.10;
* the sha256 values hardcoded in the bootstrap script equal the ones recorded in
  ``wp2_pool_manifest.json`` -- if they drift, a rebuild would "verify" wheels
  that are not the ones the products were built from;
* both entry scripts actually call the guard (a static check, so it cannot be
  dropped silently in a later refactor).
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPTS = REPO / "scripts"
CANDIDATES = REPO / "outputs" / "physics_completion" / "candidates"

PASSING_MODULES = {"rdkit": "2026.09.1", "numpy": "2.2.6", "scipy": "1.15.3"}


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def bwp():
    return _load("build_wp2_pool")


# ---------------------------------------------------------------------------
# pin declaration
# ---------------------------------------------------------------------------
def test_pin_constants(bwp):
    assert bwp.PINNED_PYTHON == (3, 10)
    assert bwp.PINNED_VERSIONS == {
        "rdkit": "2026.09.1", "scipy": "1.15.3", "numpy": "2.2.6"}


# ---------------------------------------------------------------------------
# environment_report: the decision logic
# ---------------------------------------------------------------------------
def test_report_accepts_the_pinned_combination(bwp):
    report = bwp.environment_report(
        python_version=(3, 10), module_versions=PASSING_MODULES)
    assert report["matches"] is True
    assert report["problems"] == []


def test_report_accepts_python_version_as_string(bwp):
    report = bwp.environment_report(
        python_version="3.10", module_versions=PASSING_MODULES)
    assert report["matches"] is True


def test_report_rejects_wrong_python(bwp):
    report = bwp.environment_report(
        python_version=(3, 12), module_versions=PASSING_MODULES)
    assert report["matches"] is False
    assert any("python is 3.12" in problem for problem in report["problems"])


@pytest.mark.parametrize("module,version", [
    ("rdkit", "2026.09.2"),
    ("numpy", "2.5.5"),
    ("scipy", "1.14.0"),
])
def test_report_rejects_wrong_module_version(bwp, module, version):
    modules = dict(PASSING_MODULES)
    modules[module] = version
    report = bwp.environment_report(python_version=(3, 10), module_versions=modules)
    assert report["matches"] is False
    assert any(module in problem and version in problem
               for problem in report["problems"])


def test_report_rejects_missing_module(bwp):
    modules = dict(PASSING_MODULES)
    modules["rdkit"] = None
    report = bwp.environment_report(python_version=(3, 10), module_versions=modules)
    assert report["matches"] is False
    assert any("rdkit is not importable" in p for p in report["problems"])


def test_scipy_is_only_required_when_asked(bwp):
    without_scipy = {"rdkit": "2026.09.1", "numpy": "2.2.6", "scipy": None}
    relaxed = bwp.environment_report(
        need_scipy=False, python_version=(3, 10), module_versions=without_scipy)
    assert relaxed["matches"] is True
    assert relaxed["checked_modules"] == ["rdkit", "numpy"]

    strict = bwp.environment_report(
        need_scipy=True, python_version=(3, 10), module_versions=without_scipy)
    assert strict["matches"] is False
    assert strict["checked_modules"] == ["rdkit", "numpy", "scipy"]


# ---------------------------------------------------------------------------
# require_pinned_environment: fail closed, with actionable text
# ---------------------------------------------------------------------------
def test_require_returns_report_when_pinned(bwp):
    report = bwp.require_pinned_environment(
        "demo.py", need_scipy=False, python_version=(3, 10),
        module_versions=PASSING_MODULES)
    assert report["matches"] is True


def test_require_exits_and_points_at_the_bootstrap(bwp):
    with pytest.raises(SystemExit) as excinfo:
        bwp.require_pinned_environment(
            "demo.py", need_scipy=False, python_version=(3, 12),
            module_versions=PASSING_MODULES)
    message = str(excinfo.value)
    assert "demo.py" in message
    assert "bootstrap_wp2_env.ps1" in message
    assert "PYTHONPATH" in message
    assert "3.10" in message
    assert "3.12" in message


# ---------------------------------------------------------------------------
# entry scripts must actually invoke the guard
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("script", ["build_wp2_pool.py", "run_wp2_pool_p0.py"])
def test_entry_script_calls_the_guard(script):
    source = (SCRIPTS / script).read_text(encoding="utf-8")
    assert "require_pinned_environment(" in source
    assert 'require_pinned_environment("' + script + '"' in source


def test_p0_guard_runs_before_the_scipy_dependent_import():
    """The guard must precede ``run_broad_pool_p0``, which imports scipy."""
    source = (SCRIPTS / "run_wp2_pool_p0.py").read_text(encoding="utf-8")
    guard_at = source.index('require_pinned_environment("run_wp2_pool_p0.py"')
    heavy_at = source.index("import run_broad_pool_p0")
    assert guard_at < heavy_at, (
        "the interpreter guard must run before importing the frozen P0 pipeline, "
        "otherwise an unpinned interpreter dies with a raw ModuleNotFoundError")


# ---------------------------------------------------------------------------
# bootstrap script <-> manifest must not drift
# ---------------------------------------------------------------------------
def test_bootstrap_script_exists():
    assert (SCRIPTS / "bootstrap_wp2_env.ps1").is_file()


def test_bootstrap_hashes_match_the_manifest():
    manifest_path = CANDIDATES / "wp2_pool_manifest.json"
    if not manifest_path.exists():
        pytest.skip("manifest not built yet")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    recorded = manifest["runtime_environment"]["offline_wheels_sha256"]
    assert len(recorded) == 4, recorded

    text = (SCRIPTS / "bootstrap_wp2_env.ps1").read_text(encoding="utf-8").lower()
    for name, digest in recorded.items():
        assert name.lower() in text, name
        assert digest.lower() in text, (name, digest)


def test_bootstrap_script_is_ascii():
    """Windows PowerShell 5.1 misreads UTF-8 without a BOM; keep it ASCII."""
    raw = (SCRIPTS / "bootstrap_wp2_env.ps1").read_bytes()
    assert max(raw) < 128, "bootstrap script must stay ASCII-only"
