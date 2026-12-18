"""Contract tests for the INNOVATION-2 g_eff expansion (2026-12-16)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov2"


def load():
    return json.loads((OUT / "innov2_expanded_g_eff.json").read_text(encoding="utf-8"))


def test_expansion_reaches_79_and_validates_against_original():
    d = load()
    assert d["n_molecules_expanded"] == 79
    assert d["n_original_matched_by_name"] == 14
    assert d["original_validation_median_rel_diff_g"] < 0.05


def test_g_eff_distribution_and_protic_contrast():
    d = load()
    assert 1.0 < d["g_eff"]["median"] < 2.0
    assert d["g_eff"]["n_gt_1"] > d["g_eff"]["n_lt_1"]
    assert d["g_eff_protic_HBD_gt0"]["median"] > d["g_eff_nonprotic_HBD_eq0"]["median"]


def test_archive_extract_counts():
    s = json.loads((OUT / "archive_density_ri_scan.json").read_text(encoding="utf-8"))
    assert s["n_target_molecules"] == 247
    assert s["n_molecules_with_density"] >= 150
    assert s["n_molecules_with_refractive_index"] >= 100


def test_report_exists():
    assert (OUT / "INNOV2_EXPANSION_20261216.md").exists()
