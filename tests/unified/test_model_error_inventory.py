"""UER011/UER012: model registry + known-error impact inventory."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER011_012_MODEL_ERROR_INVENTORY.json")
                      .read_text(encoding="utf-8"))


class TestModelErrorInventory:
    def test_models(self):
        m = _f()["UER011_models"]
        assert m["design07_model_registry_rows"] == 60
        assert m["design06_leaderboard_rows"] == 192
        assert m["design07_status"]["blocked"] == 14

    def test_known_errors(self):
        e = _f()["UER012_known_errors"]
        assert e["design06_1_impact_rows"] == 9
        notes = " ".join(e["notes"])
        assert "task_weights" in notes and "M50" in notes and "R42" in notes

    def test_reproduced_failures_present(self):
        e = _f()["UER012_known_errors"]
        assert len(e["reproduced_failures"]) >= 3
