"""OPEN RESEARCH 2.0 WP5: layered framework synthesis contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp5_20261217"


def _json():
    return json.loads((D / "wp5_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp5_outputs_and_law_register():
    for name in ("law_register.csv", "wp5_summary.json", "wp5_report.md"):
        assert (D / name).is_file(), name
    rows = _rows("law_register.csv")
    assert len(rows) == 19
    ids = {r["law_id"] for r in rows}
    for lid in ("L0-IDENTITY", "L1-ORDER", "L2-SAT", "L3-ORP5",
                "L4-EXPLICIT", "L5-EXT-CHAIN", "L5-REDUCTION", "L-NEG-ORP6"):
        assert lid in ids, lid
    assert all(r["evidence_grade"] for r in rows)


def test_wp5_no_unified_theory_claim():
    s = _json()
    assert s["unified_single_theory_claimed"] is False
    assert s["all_8_criteria_satisfied"] is False
    criteria = {c["criterion"].split()[0]: c["status"] for c in s["lrf_assessment"]}
    assert criteria["1"] == "PARTIAL"
    assert criteria["5"] == "PARTIAL"
    assert criteria["7"] == "PARTIAL"
    assert criteria["4"] == "PASS"
    assert criteria["8"] == "PASS"
    assert len(s["predictions"]) == 5


def test_wp5_keeps_unresolved_items_visible():
    s = _json()
    unresolved = " ".join(s["local_rules_not_transferable_or_unresolved"])
    assert "OR-P5" in unresolved
    assert "Reduction-axis" in unresolved
    assert "A23" in unresolved
    rows = {r["law_id"]: r for r in _rows("law_register.csv")}
    assert rows["L5-REDUCTION"]["evidence_grade"].startswith("D")
    assert rows["L5-REDUCTION"]["passed"] == "False"
    assert rows["L2-STATE"]["passed"] == "True"
    text = (D / "wp5_report.md").read_text(encoding="utf-8")
    assert "单一统一" in text
    assert "不是预测理论" in text
