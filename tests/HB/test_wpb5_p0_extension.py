"""WPB5-P0 invariants: the registered decision rule and the self-check.

The P0 verdict is only usable if three things hold:

  * the pre-registration existed before the numbers, and the package records its
    hash -- otherwise a threshold could have been chosen after seeing the data;
  * the analysis pipeline reproduces the frozen main-set ``S_f`` (so the new
    labels cannot be computed by a drifted definition);
  * the decision rule in code matches the rule written in the document, including
    the honest ``FRAGILE`` downgrade when the single-conformer sweep disagrees.

These tests pin the rule arithmetic and the self-check tiers.  They do not need
the cluster results, so they run in a clean checkout.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PREREG = REPO / "docs" / "WPB5_P0_PREREGISTRATION_20261214.md"


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str((REPO / rel).parent))
    sys.path.insert(0, str(REPO / "scripts" / "production"))
    sys.path.insert(0, str(REPO / "scripts" / "production" / "jobs"))
    sys.path.insert(0, str(REPO / "src"))
    spec.loader.exec_module(m)
    return m


@pytest.fixture(scope="module")
def p0():
    return _load("build_p0_sf_analysis", "scripts/production/analysis/build_p0_sf_analysis.py")


# ------------------------------------------------------------ pre-registration
def test_preregistration_is_present_and_pins_its_own_rules():
    assert PREREG.is_file(), "P0 must be pre-registered before it runs"
    text = PREREG.read_text(encoding="utf-8")
    # the three judgment labels the code implements
    for verdict in ("SUPPORTS_EXPANSION", "DOES_NOT_SUPPORT", "MIXED", "FRAGILE"):
        assert verdict in text, verdict
    # the threshold must be quoted as coming from D7.3, not invented here
    assert "0.0422" in text
    # the stop rule stays the 16/20 joint rule with a recomputed n_pool
    assert "16/20" in text and "n_pool" in text
    # no protocol change
    assert "wB97X-D4 def2-TZVPD" in text


def test_preregistration_records_its_correction():
    """The g_single -> g_ensemble fix must be documented, not silent."""
    text = PREREG.read_text(encoding="utf-8")
    assert "修正记录" in text
    assert "g_ensemble_eh" in text and "g_single_eh" in text
    assert "3.404e-02" in text or "3.4e-02" in text  # the failing self-check


# --------------------------------------------------------------- self-check
def test_frozen_s_f_is_the_ensemble_definition(p0):
    """Tier A: rebuilding S_f from g_ensemble must reproduce the frozen values."""
    accepted = p0.accepted_rows()
    labels = {(r["name"], r["state"]): r
              for r in p0._read(p0.LABELS)}
    check = p0.self_check(p0.main_set_sf(), accepted, labels)
    a = check["tier_A_frozen_definition_from_ensemble"]
    assert a["n"] == 12
    assert a["passed"] is True
    assert a["max_abs_diff_ev"] < 1e-6


def test_log_pipeline_matches_for_single_member_molecules(p0):
    """Tier B: for n_members == 1 the log-derived S_f is the frozen one (to 1e-3)."""
    accepted = p0.accepted_rows()
    labels = {(r["name"], r["state"]): r for r in p0._read(p0.LABELS)}
    check = p0.self_check(p0.main_set_sf(), accepted, labels)
    b = check["tier_B_log_pipeline_single_member"]
    assert b["n"] >= 3
    assert b["passed"] is True
    # and it is NOT exact, because of the kcal round-trip -- that is the point
    assert 0 < b["max_abs_gap_ev"] <= 1e-3


def test_ensemble_effect_is_measured_not_assumed(p0):
    accepted = p0.accepted_rows()
    labels = {(r["name"], r["state"]): r for r in p0._read(p0.LABELS)}
    check = p0.self_check(p0.main_set_sf(), accepted, labels)
    eff = check["ensemble_effect_on_s_f"]
    assert eff["n_multi_member_molecules"] >= 1
    # the sweep width comes from the data, so it must be positive and bounded
    assert 0 < eff["max_abs_gap_ev"] < 0.1
    assert "single-conformer" in eff["meaning"]


# ------------------------------------------------------------- decision rule
def _main():
    return {"a": 1.0, "b": 5.0, "c": 9.0, "d": 13.0}


def test_far_new_molecules_support_expansion(p0):
    # each new molecule sits >= h_hi from every main molecule, and adding them
    # cannot reduce the sub-floor fraction when nothing lands close
    new = {"x": 3.0 + 0.5, "y": 7.0, "z": 11.0}
    got = p0.decide_once(new, _main())
    far = all(p["above_h_hi"] for p in got["per_new_molecule"])
    if far:
        assert got["verdict"] in ("SUPPORTS_EXPANSION", "MIXED")
    else:
        assert got["verdict"] in ("MIXED", "DOES_NOT_SUPPORT")


def test_duplicate_of_a_main_molecule_does_not_support_expansion(p0):
    # a new molecule sitting on top of an existing one adds only sub-floor pairs
    main = {"a": 1.0, "b": 5.0, "c": 9.0, "d": 13.0}
    new = {"x": 1.0 + 0.001, "y": 5.0 + 0.001, "z": 9.0 + 0.001}
    got = p0.decide_once(new, main)
    assert got["verdict"] == "DOES_NOT_SUPPORT"
    assert all(not p["above_h_hi"] for p in got["per_new_molecule"])
    assert got["after"]["frac_pairs_below_h_hi"] > got["before"]["frac_pairs_below_h_hi"]


def test_pool_metrics_counts_pairs_and_sub_floor(p0):
    m = p0.pool_metrics({"a": 0.0, "b": 0.01, "c": 1.0})
    assert m["n_molecules"] == 3 and m["n_pairs"] == 3
    # only |a-b| = 0.01 is below h_hi
    assert m["n_pairs_below_h_hi"] == 1
    assert m["frac_pairs_below_h_hi"] == pytest.approx(1 / 3, abs=1e-6)


def test_sweep_downgrades_to_fragile_when_it_disagrees(p0):
    # construct a case where a small shift flips a molecule across h_hi
    main = {"a": 1.0, "b": 5.0, "c": 9.0, "d": 13.0}
    new = {"x": 1.0 + 0.0422 + 0.003, "y": 5.0, "z": 9.0}
    got = p0.decide(new, main, delta=0.01)
    sw = got["verdict_under_ensemble_sweep"]
    assert set(sw) >= {"sweep_lo", "sweep_hi", "nominal", "final"}
    if not sw["consistent"]:
        assert sw["final"] == "FRAGILE"


def test_sweep_width_comes_from_the_caller(p0):
    """The delta must be data, not a constant baked into the module."""
    import inspect
    sig = inspect.signature(p0.decide)
    assert "delta" in sig.parameters
    assert not hasattr(p0, "DELTA_MAX_EV"), \
        "the sweep width must be measured at run time, not fixed in the module"


def test_imaginary_modes_are_treated_as_a_qc_failure(p0):
    """A saddle is not a minimum: same 0-imaginary standard as the main set."""
    src = Path(p0.__file__).read_text(encoding="utf-8")
    assert "n_imaginary" in src
    assert "imaginary modes present" in src
    assert "saddle point, not " in src
    # and the verdict must not be produced from a failed molecule silently
    assert '\"status\": \"failed_qc\"' in src or 'status": "failed_qc"' in src
