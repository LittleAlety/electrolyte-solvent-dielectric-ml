"""Contract tests for the chemical-family analysis (round 8)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov1"


def load():
    return json.loads((OUT / "family_analysis.json").read_text(encoding="utf-8"))


def test_family_counts_and_external_breakdown():
    d = load()
    assert d["family_counts_train"]["alcohol"] == 27
    nb = d["external_nbs514"]
    assert nb["n"] == 73
    assert nb["n_unseen_family"] > 0
    assert nb["MAE_unseen_family"] > nb["MAE_in_train_family"]


def test_combat_family_and_fp_results():
    d = load()
    cz = d["external_combat_new8"]
    assert "sulfone" in cz["per_family"]
    fp = d["morgan_fp_ridge"]
    # fingerprint ridge improves in-distribution LOOCV over descriptor M0 (11.04)
    assert fp["10.0"]["LOOCV_MAE"] < 11.0
    # but does not improve the NBS514 external over M0 (8.46)
    assert fp["10.0"]["NBS514_MAE"] > 8.46


def test_report_exists():
    assert (OUT / "FAMILY_ANALYSIS_20261216.md").exists()
