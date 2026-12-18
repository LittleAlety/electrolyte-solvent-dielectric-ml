"""Contract tests for the conformal external coverage check (round 26)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov5" / "conformal_external_v2.json"


def test_conformal_external_coverage():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    assert d["M0"]["n_calibration"] == 79
    assert d["M0"]["n_external"] == 184
    assert 0.85 < d["M0"]["external_coverage"] < 0.99
    assert d["CRAFT_epsilon"]["n_calibration"] == 77
    assert d["CRAFT_epsilon"]["n_external"] == 148
    assert d["CRAFT_epsilon"]["external_coverage"] >= 0.9
