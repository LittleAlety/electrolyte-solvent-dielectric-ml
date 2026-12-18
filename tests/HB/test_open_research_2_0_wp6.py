"""OPEN RESEARCH 2.0 WP6: handoff interface contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp6_20261217"


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _json():
    return json.loads((D / "handoff_manifest.json").read_text(encoding="utf-8"))


def test_wp6_outputs_and_shapes():
    for name in ("descriptor_catalog.csv", "microphysics_handoff_246.csv",
                 "microphysics_handoff_A23.csv", "handoff_manifest.json",
                 "CROSS_REPO_HANDOFF_2_0.md"):
        assert (D / name).is_file(), name
    assert len(_rows("descriptor_catalog.csv")) == 22
    assert len(_rows("microphysics_handoff_246.csv")) == 246
    assert len(_rows("microphysics_handoff_A23.csv")) == 23


def test_wp6_target_leakage_policy():
    rows = _rows("microphysics_handoff_246.csv")
    cols = set(rows[0])
    assert "B_TARGET_EPS" not in cols
    assert not any("epsilon_measured" in c or c == "epsilon" for c in cols)
    catalog = {r["descriptor_id"]: r for r in _rows("descriptor_catalog.csv")}
    assert catalog["B_TARGET_EPS"]["target_leakage_risk"].startswith("YES")
    assert "not use" in catalog["B_TARGET_EPS"]["target_leakage_risk"].lower() or \
        "never use" in catalog["B_TARGET_EPS"]["target_leakage_risk"].lower()


def test_wp6_validation_grades_and_unreliable_descriptors():
    catalog = {r["descriptor_id"]: r for r in _rows("descriptor_catalog.csv")}
    assert catalog["B_GFN2_EA"]["evidence_grade"].startswith("D")
    assert catalog["B_GFN2_STATE_LEGAL"]["evidence_grade"].startswith("D")
    assert catalog["B_EXPLICIT_S_LIR"]["evidence_grade"].startswith("C")
    assert catalog["A_S_f"]["evidence_grade"] == "C"
    text = (D / "CROSS_REPO_HANDOFF_2_0.md").read_text(encoding="utf-8")
    assert "不宣称" in text
    assert "目标泄漏" in text
    assert "PROVISIONAL" in text
    assert "EXPLORATORY" in text


def test_wp6_manifest_and_counts():
    m = _json()
    assert m["files"]["microphysics_handoff_246.csv"]["rows"] == 246
    assert m["files"]["microphysics_handoff_A23.csv"]["rows"] == 23
    assert m["files"]["descriptor_catalog.csv"]["rows"] == 22
    assert "not included" in m["target_policy"].lower()
