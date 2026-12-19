"""UER095-UER106: decision bundle invariants from frozen DESIGN-08 outputs."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER095_106_DECISION_BUNDLE.json")
                      .read_text(encoding="utf-8"))


class TestDecisionBundle:
    def test_h801_fail(self):
        h = _f()["H801"]
        assert h["status"] == "FAIL"
        assert h["n_tasks"] == 1104
        assert h["n_clusters"] == 36
        assert h["released_failure_B09"]["n_released"] == 3
        assert h["released_failure_B09"]["n_failure"] == 2

    def test_theory_checks_all_pass(self):
        t = _f()["theory_checks"]
        assert t["n"] == 16
        assert t["n_pass"] == 16

    def test_decision_states_cover_all(self):
        assert len(_f()["decision_states"]) == 8

    def test_math_vs_empirical_separation(self):
        m = _f()["math_vs_empirical"]
        assert m["cannot_conflate"] is True
        assert "L not measured" in m["deterministic_bounds"]
