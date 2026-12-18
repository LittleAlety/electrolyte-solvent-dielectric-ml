"""OPEN RESEARCH 2.1 final closure: deliverables, manifest, historical negatives."""
from __future__ import annotations

import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
BASE = REPO / "outputs/physics_completion/open_research_2_1"


def _j(path):
    return json.loads(path.read_text(encoding="utf-8"))


def test_all_wp_summaries_exist():
    for wp in ("wp1", "wp2", "wp3", "wp4", "wp5", "wp6", "wp7", "wp8", "wp9"):
        d = BASE / f"{wp}_20261217"
        assert d.is_dir(), wp
        files = list(d.glob("*"))
        assert files, wp
    assert (BASE / "wp1_20261217/cross_repo_identity_union.csv").is_file()
    assert (BASE / "wp2_20261217/wp2_summary.json").is_file()
    assert (BASE / "wp3_20261217/wp3_summary.json").is_file()
    assert (BASE / "wp4_20261217/wp4_summary.json").is_file()
    assert (BASE / "wp5_20261217/wp5_summary.json").is_file()
    assert (BASE / "wp6_20261217/wp6_summary.json").is_file()
    assert (BASE / "wp7_20261217/wp7_summary.json").is_file()
    assert (BASE / "wp8_20261217/wp8_summary.json").is_file()
    assert (BASE / "wp9_20261217/wp9_summary.json").is_file()


def test_final_report_and_manifest():
    text = (REPO / "OPEN_RESEARCH_2_1_FINAL_REPORT.md").read_text(encoding="utf-8")
    assert "阶段验收" in text
    for n in ("1.", "2.", "3.", "4.", "5.", "6.", "7.", "8.", "9."):
        assert n in text
    assert "未验证" in text
    assert "没有统一 T5 理论" in text or "无 T5" in text
    m = _j(REPO / "REPRODUCIBILITY_MANIFEST.json")
    assert m["schema"] == "open_research_2_1.reproducibility_manifest/v1"
    assert m["zero_new_calculations"] is True
    assert len(m["wp_outputs"]) == 9
    assert all(v["exists"] for v in m["documents"].values())


def test_historical_negatives_still_preserved():
    h701 = _j(REPO / "outputs/physics_completion/wpb7_20261216/h701_lofo.json")
    assert h701["verdict"]["linear"] == "FAIL"
    assert h701["verdict"]["knn3"] == "FAIL"
    h702 = _j(REPO / "outputs/physics_completion/wpb7_20261216/h702_pairs.json")
    assert h702["verdict"] == "FAIL"
    gate1 = _j(REPO / "outputs/physics_completion/anchor/anchor_source_verification_20261216.json")
    assert gate1["gate1"]["verdict"].startswith("NOT_PASSED")
    orp6 = _j(REPO / "outputs/physics_completion/open_research/wp_a2_20261217/orp6_decomposition_ratios.json")
    assert orp6["verdict"] == "FAIL"
