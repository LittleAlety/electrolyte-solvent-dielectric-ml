"""Contract tests for the INNOVATION-1 full-archive dielectric scans (2026-12-16)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs" / "innovation" / "innov1"


def load(name):
    return json.loads((INN1 / name).read_text(encoding="utf-8"))


def test_binary_scan_counts_and_new_pairs():
    s = load("termoml_binary_dielectric_scan.json")
    assert s["n_xml_files"] == 11923
    assert s["n_candidate_rows"] >= 2000
    assert s["n_binary_pairs_total"] >= 40
    assert s["n_pairs_new_vs_dev"] >= 5
    assert s["n_ionic_rows"] == 0


def test_pure_scan_confirms_archive_adds_almost_nothing_new():
    s = load("termoml_pure_dielectric_scan.json")
    assert s["n_molecules"] == 102
    assert s["n_molecules_new_vs_local"] <= 3
    assert s["n_dois_new_vs_local"] == 0
    assert "zero frequency" in " ".join(s["top_diel_property_names"])


def test_new_independent_mixture_lichtenecker_beats_looyenga():
    m = load("je9002515_new_mixture_eval.json")
    assert m["n_points"] == 33
    assert m["metrics"]["lichtenecker"]["MAE"] < m["metrics"]["looyenga"]["MAE"]
    assert m["metrics"]["lichtenecker"]["MAE"] < 1.0


def test_innov1_report_exists():
    assert (INN1 / "INNOV1_SCAN_REPORT_20261216.md").exists()
