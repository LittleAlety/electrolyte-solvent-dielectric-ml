#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unit tests for the WP2 P0 wrapper's pure helpers.

These pin the two defects that actually bit during t7, plus the byte-level
contract with the frozen writer:

* **A partial run must never shadow the canonical table.** A ``--limit`` /
  ``--only`` run once overwrote ``wp2_p0_pool.csv``, so a one-row pilot briefly
  looked like the delivered product. Partial runs now target ``*.partial.csv``.
* **Reused ledger rows must be checked against the running engine build.** A
  version mismatch has to be reported with a recomputed |ΔP0| sample instead of
  being mixed in silently.
* ``render_csv`` must stay byte-identical to ``run_broad_pool_p0.write_csv``,
  otherwise ``--check`` could not prove reproducibility.

No xTB is executed here.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPTS = REPO / "scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(REPO / "src"))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def wp0():
    return _load("run_wp2_pool_p0")


@pytest.fixture(scope="module")
def rb():
    return _load("run_broad_pool_p0")


class _Args:
    def __init__(self, limit=None, only=None, out=None):
        self.limit = limit
        self.only = only
        self.out = out


# ---------------------------------------------------------------------------
# output targeting: a partial run can never be mistaken for the product
# ---------------------------------------------------------------------------
def test_full_run_targets_the_canonical_table(wp0):
    out_csv, out_summary = wp0._output_paths(_Args(), partial=False)
    assert out_csv == wp0.OUT_CSV
    assert out_summary == wp0.OUT_SUMMARY


@pytest.mark.parametrize("kwargs", [{"limit": 5}, {"only": "P001"}])
def test_partial_run_never_targets_the_canonical_table(wp0, kwargs):
    out_csv, out_summary = wp0._output_paths(_Args(**kwargs), partial=True)
    assert out_csv == wp0.PARTIAL_CSV
    assert out_csv != wp0.OUT_CSV
    assert out_summary != wp0.OUT_SUMMARY
    assert ".partial." in out_csv.name


def test_explicit_out_overrides_everything(wp0, tmp_path):
    target = tmp_path / "custom.csv"
    out_csv, out_summary = wp0._output_paths(_Args(out=target), partial=True)
    assert out_csv == target.resolve()
    assert out_summary.name == "custom.summary.json"


# ---------------------------------------------------------------------------
# engine-build compatibility of the reused ledger rows
# ---------------------------------------------------------------------------
def _reused(version, n=3):
    return [({"mol_id": "C%02d" % i, "name": "m%d" % i},
             {"xtb_version": version}) for i in range(n)]


def test_same_engine_version_needs_no_recompute(wp0):
    block = wp0.check_ledger_engine_versions(
        _reused("6.7.1pre"), "6.7.1pre",
        executable_path="xtb", scratch="/nonexistent", seed=1, timeout=1.0)
    assert block["consistent"] is True
    assert block["n_rows_with_different_version"] == 0
    assert block["n_recomputed_for_cross_check"] == 0
    assert block["cross_version_mixing_allowed"] is True


def test_empty_reuse_set_is_trivially_consistent(wp0):
    block = wp0.check_ledger_engine_versions(
        [], "6.7.1pre", executable_path="xtb", scratch=".", seed=1, timeout=1.0)
    assert block["consistent"] is True
    assert block["max_abs_delta_p0_ev"] is None


def test_tolerance_is_the_ruled_value(wp0):
    assert wp0.CROSS_VERSION_TOLERANCE == 0.05
    assert wp0.CROSS_VERSION_SAMPLE == 5


# ---------------------------------------------------------------------------
# byte contract with the frozen writer
# ---------------------------------------------------------------------------
def test_render_csv_is_byte_identical_to_the_frozen_writer(wp0, rb, tmp_path):
    rows = [
        {"mol_id": "A", "name": "a", "p0_ox_ev": 1.5, "p0_red_ev": None,
         "source_provenance": "ledger:core", "extra": "ignored"},
        {"mol_id": "B", "name": "b", "p0_ox_ev": 2.25, "p0_red_ev": -3.0,
         "source_provenance": "computed:wp2_scratch", "extra": "ignored"},
    ]
    columns = ["mol_id", "name", "p0_ox_ev", "p0_red_ev", "source_provenance"]
    path = tmp_path / "out.csv"
    rb.write_csv(path, rows, columns)
    assert path.read_bytes().decode("utf-8") == wp0.render_csv(rows, columns)


# ---------------------------------------------------------------------------
# geometry_source normalisation keeps the table cache-state independent
# ---------------------------------------------------------------------------
def test_geometry_source_prefix_is_dropped(wp0):
    assert (wp0._normalise_geometry_source("cached:rdkit-embed-mmff-seed-12648430")
            == "rdkit-embed-mmff-seed-12648430")
    assert (wp0._normalise_geometry_source("rdkit-embed-mmff-seed-12648430")
            == "rdkit-embed-mmff-seed-12648430")
    assert wp0._normalise_geometry_source("") == ""
    assert wp0._normalise_geometry_source(None) is None


# ---------------------------------------------------------------------------
# determinism spot check: guards must not reach xTB when there is nothing to do
# ---------------------------------------------------------------------------
def test_spot_check_disabled_returns_none(wp0):
    result = wp0.determinism_spot_check(
        [{"mol_id": "C01", "name": "DMC"}], [{"mol_id": "C01"}],
        executable_path="xtb", scratch=".", seed=1, timeout=1.0, count=0)
    assert result is None


def test_spot_check_with_no_overlap_returns_none(wp0):
    result = wp0.determinism_spot_check(
        [{"mol_id": "C01", "name": "DMC"}], [],
        executable_path="xtb", scratch=".", seed=1, timeout=1.0, count=5)
    assert result is None
