"""UER107-UER120: independent-validation status must stay honest (NOT_TESTED)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER107_120_INDEPENDENT_AUDIT.json")
                      .read_text(encoding="utf-8"))


class TestIndependentAudit:
    def test_blind_not_tested(self):
        s = _f()["UER107_source_recovery"]
        assert s["d07_blind_status"] == "NOT_TESTED"
        assert "already viewed" in s["d07_blind_reason"]

    def test_new_data_not_tested(self):
        assert _f()["UER108_111_new_independent_data"]["status"] == "NOT_TESTED"

    def test_craft_blocked(self):
        assert _f()["UER112_craft_overlap_audit"]["status"] == "BLOCKED_INPUT"

    def test_no_overclaim(self):
        f = _f()
        assert f["UER113_116"]["status"] == "NOT_TESTED"
        assert f["UER117_118"]["status"] == "NOT_TESTED"
