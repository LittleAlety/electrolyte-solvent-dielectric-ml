"""OPEN RESEARCH 2.0 final closure: cross-WP consistency + historical negatives."""
from __future__ import annotations

import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
BASE = REPO / "outputs" / "physics_completion" / "open_research_2_0"
WPB7 = REPO / "outputs" / "physics_completion" / "wpb7_20261216"


def _j(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def test_all_wp_directories_and_summaries_exist():
    for wp in ("wp1_20261217", "wp2a_20261217", "wp2b_20261217", "wp2c_20261217",
               "wp3a_20261217", "wp3b_20261217", "wp3c_20261217", "wp3d_20261217",
               "wp4_20261217", "wp5_20261217", "wp6_20261217", "wp7_20261217"):
        assert (BASE / wp).is_dir(), wp
    for wp in ("wp2a", "wp2b", "wp2c", "wp3a", "wp3b", "wp3c", "wp3d", "wp4", "wp5", "wp7"):
        assert (BASE / f"{wp}_20261217" / f"{wp}_summary.json").exists(), wp
    assert (BASE / "wp6_20261217" / "handoff_manifest.json").is_file()
    assert (BASE / "wp1_20261217" / "resource_audit_summary.json").is_file()


def test_historical_negatives_are_preserved():
    h701 = _j(WPB7 / "h701_lofo.json")
    assert h701["verdict"]["linear"] == "FAIL"
    assert h701["verdict"]["knn3"] == "FAIL"
    h702 = _j(WPB7 / "h702_pairs.json")
    assert h702["verdict"] == "FAIL"
    h703 = _j(WPB7 / "h703_policy.json")
    assert all(v["verdict"] == "FAIL" for v in h703["verdict"].values())
    gate1 = _j(REPO / "outputs/physics_completion/anchor/anchor_source_verification_20261216.json")
    assert gate1["gate1"]["verdict"].startswith("NOT_PASSED")
    assert gate1["gate1"]["tier1_thermodynamic_quantitative"] == 0
    assert abs(gate1["gate1"]["tau_b"] - 0.42857142857142855) < 1e-12
    orp6 = _j(REPO / "outputs/physics_completion/open_research/wp_a2_20261217/orp6_decomposition_ratios.json")
    assert orp6["verdict"] == "FAIL"


def test_cross_wp_consistency_and_boundaries():
    wp2c = _j(BASE / "wp2c_20261217/wp2c_summary.json")
    assert wp2c["reliability_verdict"]["reliable_reduction_axis"] is False
    wp3b = _j(BASE / "wp3b_20261217/wp3b_summary.json")
    assert wp3b["H3B_4"]["status"] == "NOT_TESTED_OR_P5_FREE_ENERGY"
    wp4 = _j(BASE / "wp4_20261217/wp4_summary.json")
    assert wp4["H4_4"]["status"] == "NOT_TESTED_ORP5_LI_FREE_ENERGY"
    wp5 = _j(BASE / "wp5_20261217/wp5_summary.json")
    assert wp5["unified_single_theory_claimed"] is False
    assert wp5["all_8_criteria_satisfied"] is False
    wp6 = _j(BASE / "wp6_20261217/handoff_manifest.json")
    assert "NOT included" in wp6["target_policy"] or "not included" in wp6["target_policy"].lower()
    wp7 = _j(BASE / "wp7_20261217/wp7_summary.json")
    assert wp7["H7_4"]["passed"] is True
    assert wp7["H7_4"]["forbidden_columns"] == []
    assert wp7["H7_3"]["passed"] is True


def test_final_report_answers_six_questions():
    text = (REPO / "docs/OPEN_RESEARCH_2_0_FINAL_REPORT_20261217.md").read_text(encoding="utf-8")
    for q in ("Q1：", "Q2：", "Q3：", "Q4：", "Q5：", "Q6："):
        assert q in text, q
    assert "不宣称" in text or "不声称" in text
    assert "OR-P5" in text and "不可判定" in text
    assert "H701" in text and "NOT_PASSED" in text
