#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tests for the WP0-E label-discrepancy ledger (task t15).

Pinned invariants:

* exactly four cases, with **different** verdicts -- three assignment errors that
  are revised, and the chelating case retained because geometry refutes it (the
  lead explicitly forbade a blanket rule, so a test that let all four go the same
  way would be wrong);
* the frozen inputs and the rule YAML are byte-identical to the snapshot, i.e.
  the ledger really never rewrote a frozen file;
* the revision is a separate versioned file that touches only the tag column;
* the era evidence is actually the same-commit case, so nobody can claim the rule
  came later and the labels should be frozen;
* the coverage statistics that the ruling must not move (cells, families) stay
  put, while the flexible tag count moves by exactly +3;
* the WP2 manifest points at this ledger.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPTS = REPO / "scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(REPO / "src"))

OUTDIR = REPO / "outputs" / "physics_completion_v2" / "wp0e_label_discrepancy"
LEDGER = OUTDIR / "LABEL_DISCREPANCY_LEDGER.csv"
REVISION = OUTDIR / "frozen_label_revision_v1.csv"
SNAPSHOT = OUTDIR / "frozen_byte_snapshot"
SUMMARY = OUTDIR / "wp0e_summary.json"
COVERAGE = OUTDIR / "coverage_before_after.csv"

FROZEN = {
    "core_set.csv": REPO / "data" / "metadata" / "core_set.csv",
    "broad_pool.csv": REPO / "data" / "metadata" / "broad_pool.csv",
}


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def builder():
    return _load("build_wp0e_label_discrepancy")


@pytest.fixture(scope="module")
def summary():
    if not SUMMARY.exists():
        pytest.skip("ledger not built yet")
    return json.loads(SUMMARY.read_text(encoding="utf-8"))


def _rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


# ---------------------------------------------------------------------------
# the four verdicts must NOT be uniform
# ---------------------------------------------------------------------------
def test_four_cases_with_two_distinct_verdicts(summary):
    verdicts = summary["verdicts"]
    assert set(verdicts) == {"B16", "B30", "B32", "B28"}
    assert verdicts["B16"] == verdicts["B30"] == verdicts["B32"] == "REVISE_ASSIGNMENT_ERROR"
    assert verdicts["B28"] == "RETAINED_GEOMETRY_REFUTES"
    assert len(set(verdicts.values())) == 2


def test_ledger_covers_every_case(summary):
    rows = _rows(LEDGER)
    assert {row["mol_id"] for row in rows} == {"B16", "B30", "B32", "B28"}
    for row in rows:
        assert row["evidence"], row["mol_id"]


def test_chelating_case_is_never_revised(summary):
    rows = {row["mol_id"]: row for row in _rows(LEDGER)}
    assert rows["B28"]["frozen_value"] == rows["B28"]["rule_value"]
    assert [row["mol_id"] for row in _rows(REVISION)] == ["B16", "B30", "B32"]


# ---------------------------------------------------------------------------
# frozen files untouched
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("name", sorted(FROZEN))
def test_frozen_inputs_are_byte_identical_to_the_snapshot(name):
    recorded = hashlib.sha256(FROZEN[name].read_bytes()).hexdigest()
    snapshot = SNAPSHOT / name
    assert snapshot.exists(), snapshot
    assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == recorded


def test_summary_records_that_no_frozen_file_was_modified(summary):
    assert summary["frozen_files_modified"] is False
    for rel, digest in summary["frozen_inputs"].items():
        assert hashlib.sha256((REPO / rel).read_bytes()).hexdigest() == digest


def test_revision_only_touches_the_tag_column():
    for row in _rows(REVISION):
        assert row["field"] == "functionalization_tags"
        assert row["file"] == "data/metadata/broad_pool.csv"
        assert row["old_value"] != row["new_value"]
        assert "flexible" in row["new_value"].split("|")
        assert "flexible" not in row["old_value"].split("|")


def test_revision_keeps_the_documented_tag_order():
    builder = _load("build_wp0e_label_discrepancy")
    for row in _rows(REVISION):
        tags = row["new_value"]
        # canonical_tags is idempotent exactly when the value already follows the
        # documented taxonomy order.
        assert builder.canonical_tags(tags.split("|")) == tags, row["mol_id"]


# ---------------------------------------------------------------------------
# era evidence
# ---------------------------------------------------------------------------
def test_rule_and_freeze_share_the_root_commit(summary):
    era = summary["era"]
    assert era["same_commit_as_frozen"] is True
    assert era["freeze_commits"]["core"] == [era["root_commit"]]
    assert era["freeze_commits"]["broad"] == [era["root_commit"]]
    assert era["rule_present_at_root"]["flexible_ge_4"] is True
    assert era["rule_present_at_root"]["chelating_geometric"] is True


def test_frozen_csvs_unchanged_since_root(summary):
    assert summary["era"]["frozen_unchanged_since_root"] == {
        "core": True, "broad": True}


def test_flexible_rule_was_applied_inconsistently(summary):
    evidence = summary["flexible_rule_application"]
    assert evidence["n_with_flexible"] >= 1, "the rule must have been applied somewhere"
    assert evidence["n_without_flexible"] == 3
    assert evidence["n_rows_at_or_above"] == (
        evidence["n_with_flexible"] + evidence["n_without_flexible"])


# ---------------------------------------------------------------------------
# B28 geometry
# ---------------------------------------------------------------------------
def test_b28_geometry_refutes_a_comfortable_bite(summary):
    geometry = summary["geometry_b28"]
    assert geometry["chelate_ring_size"] == 6
    ensemble = geometry["ensemble"]
    assert ensemble["n"] == 50
    assert ensemble["min_ang"] >= 3.5, ensemble
    # P0 conformer is even more extended than the ETKDG minimum.
    assert geometry["p0_on_ang"] >= ensemble["min_ang"]
    # Required bite at a 2.0 A Li bond must be far outside a normal 6-ring range.
    builder = _load("build_wp0e_label_discrepancy")
    angle = builder.required_bite_angle(ensemble["min_ang"], 2.0)
    assert angle is not None and angle > 130.0


def test_bite_angle_helper_matches_the_law_of_cosines(builder):
    # An O...N of 2*sqrt(2) with 2.0 A bonds forces exactly 90 degrees.
    assert builder.required_bite_angle(2.0 * 2.0 ** 0.5, 2.0) == pytest.approx(90.0, abs=0.1)
    assert builder.required_bite_angle(4.5, 2.0) is None  # cannot close


# ---------------------------------------------------------------------------
# coverage impact
# ---------------------------------------------------------------------------
def test_axis_based_coverage_is_unaffected(summary):
    before, after = summary["coverage_before"], summary["coverage_after"]
    assert before["n_rows"] == after["n_rows"] == 58
    assert before["n_cells"] == after["n_cells"]
    assert before["n_families"] == after["n_families"]
    assert before["n_tag_chelating"] == after["n_tag_chelating"]
    assert after["n_tag_flexible"] - before["n_tag_flexible"] == 3


def test_coverage_csv_matches_the_summary(summary):
    rows = {row["metric"]: row for row in _rows(COVERAGE)}
    assert int(rows["n_cells"]["delta"]) == 0
    assert int(rows["n_tag_flexible"]["delta"]) == 3


# ---------------------------------------------------------------------------
# products are reproducible
# ---------------------------------------------------------------------------
def test_products_match_a_rebuild(builder):
    payloads = builder.build_all()
    for path, text in payloads.items():
        assert path.exists(), path
        assert path.read_bytes().decode("utf-8") == text, (
            "%s is stale: re-run scripts/build_wp0e_label_discrepancy.py" % path.name)


def test_wp2_manifest_points_at_this_ledger():
    manifest_path = (REPO / "outputs" / "physics_completion" / "candidates"
                     / "wp2_pool_manifest.json")
    if not manifest_path.exists():
        pytest.skip("WP2 manifest not built yet")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    pointer = manifest["tag_agreement_disposition"]
    assert "wp0e_label_discrepancy" in pointer["ledger"]
    assert pointer["task"] == "t15 (WP0-E)"
