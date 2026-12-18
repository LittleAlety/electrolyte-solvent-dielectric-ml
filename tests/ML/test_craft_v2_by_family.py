"""Contract tests for the CRAFT-epsilon benchmark-v2 family breakdown."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov2" / "craft_epsilon_benchmark_v2_by_family.json"


def test_by_family():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    by = {r["family"]: r for r in d["families"]}
    assert by["alkane"]["n"] == 33
    assert by["alcohol"]["n"] == 28
    assert by["amide"]["CRAFT_MAE"] > 10
    assert by["alkane"]["CRAFT_MAE"] < 0.5
