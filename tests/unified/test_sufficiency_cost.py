"""UER055/UER056/UER066: conformer/cost NOT_ESTIMABLE; sufficiency conditional."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER055_056_066_SUFFICIENCY.json")
                      .read_text(encoding="utf-8"))


class TestSufficiencyCost:
    def test_conformer_not_estimable(self):
        f = _f()["UER055_conformer_method"]
        assert "NOT_ESTIMABLE" in f["conformer_decomposition"]
        assert "not_available_in_repo" in f["conformer_count_values"]

    def test_cost_not_estimable(self):
        f = _f()["UER056_cost_precision"]
        assert f["actual_cost_recorded"] is False
        assert f["status"] == "NOT_ESTIMABLE"

    def test_sufficiency_conditional(self):
        f = _f()["UER066_sufficiency_model"]
        assert "SUPPORTED_CONDITIONAL" in f["status"]
        assert any("independent" in x for x in f["not_supported"])
