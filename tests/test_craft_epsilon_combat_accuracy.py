"""Contract tests for CRAFT-epsilon accuracy on COMBAT measured De."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "innovation" / "innov6" / "craft_epsilon_combat_accuracy.json"


def test_combat_accuracy():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    assert d["all_measured"]["n"] == 29
    assert d["excluding_conflicts"]["n"] == 27
    assert d["new_8_measured"]["n"] == 8
    assert d["excluding_conflicts"]["CRAFT_MAE"] < 5
    assert d["new_8_measured"]["CRAFT_MAE"] < 6
    assert d["new_8_measured"]["CRAFT_better"] == 7
