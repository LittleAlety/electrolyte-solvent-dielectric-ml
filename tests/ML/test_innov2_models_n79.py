"""Contract tests for the INNOVATION-2 n=79 model comparison (2026-12-16)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov2"


def load():
    return json.loads((OUT / "innov2_models_n79.json").read_text(encoding="utf-8"))


def test_models_present_with_n79():
    d = load()
    assert d["n"] == 79
    m = d["models"]
    for k in ("M0_structure_ridge", "M1_structure_mu_gap_ridge",
              "M2_physical_g1", "M4_predict_logg_reconstruct"):
        assert k in m and m[k]["n"] == 79


def test_physics_models_beat_structure_only():
    m = load()["models"]
    assert m["M4_predict_logg_reconstruct"]["MAE"] < m["M1_structure_mu_gap_ridge"]["MAE"]
    assert m["M1_structure_mu_gap_ridge"]["MAE"] < m["M0_structure_ridge"]["MAE"]
    # M4 vs M1 paired bootstrap CI excludes zero
    assert m["delta_M4_vs_M1"]["ci95"][1] < 0
    # M4 vs M2 (g=1) is not significant: CI crosses zero
    assert m["delta_M4_vs_M2"]["ci95"][0] < 0 < m["delta_M4_vs_M2"]["ci95"][1]


def test_report_exists():
    assert (OUT / "INNOV2_MODELS_N79_20261216.md").exists()
