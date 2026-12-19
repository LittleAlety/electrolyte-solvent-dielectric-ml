"""UER121-UER130: theory integration must keep evidence status honest."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER121_130_THEORY_INTEGRATION.json")
                      .read_text(encoding="utf-8"))


class TestTheoryIntegration:
    def test_all_five_questions_present(self):
        f = _f()
        for q in ("Q1_microphysics_sufficiency", "Q2_environment_response",
                  "Q3_liquid_statistical_physics", "Q4_information_value",
                  "Q5_trustworthy_design"):
            assert q in f, q

    def test_no_overclaim_on_validation(self):
        s = _f()["evidence_status_summary"]
        assert s["independent_validation"] == "NOT_TESTED"
        assert s["wet_lab"] == "BLOCKED_RESOURCE"
        assert s["liquid_md"] == "BLOCKED_RESOURCE"

    def test_q3_blocked(self):
        assert "BLOCKED_RESOURCE" in _f()["Q3_liquid_statistical_physics"]["status"]

    def test_final_audit_partial(self):
        assert _f()["UER129_final_audit"]["status"] == "PARTIAL"

    def test_next_stage_questions(self):
        q = _f()["UER130_next_stage_open_questions"]
        assert len(q) >= 5
        assert any("cost-normalized" in x for x in q)

    def test_topic_notes_written(self):
        ws = workspace()
        for folder in ("Q1_微观计算可靠性", "Q2_化学环境与分子响应", "Q3_液相集体性质",
                       "Q4_物理信息与预测价值", "Q5_可信筛选与逆向设计"):
            p = ws / "04_research_topics" / folder / "UER_THEORY_INTEGRATION.md"
            assert p.exists(), p
