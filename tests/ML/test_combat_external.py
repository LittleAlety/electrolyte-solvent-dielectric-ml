"""Contract tests for the COMBAT external check (round 7)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov1"


def load():
    return json.loads((OUT / "combat_m0_external_check.json").read_text(encoding="utf-8"))


def test_combat_counts_and_new_molecules():
    d = load()
    assert d["n_combat_molecules"] == 56
    assert d["n_with_De"] == 29
    assert d["n_with_De_in_v04"] == 21
    assert d["n_with_De_new_vs_v04"] == 8
    assert d["n_with_De_new_vs_v04"] <= d["n_with_De"]


def test_combat_conflicts_and_negative_predictions_recorded():
    d = load()
    abbrs = {c["Abbreviation"] for c in d["v04_overlap_conflicts_abs_diff_gt_2"]}
    assert {"NMA", "ACN"} <= abbrs
    assert d["n_negative_predictions_all"] >= 10
    # M0 external failure on the 8 new COMBAT molecules (honest negative)
    assert d["new_molecules_MAE_M0_vs_De"] > 10


def test_report_exists():
    assert (OUT / "COMBAT_EXTERNAL_CHECK_20261216.md").exists()
