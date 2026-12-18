"""OPEN RESEARCH 2.0 WP7: Pareto interface contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp7_20261217"


def _json():
    return json.loads((D / "wp7_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp7_outputs_and_shapes():
    for name in ("innov6_joint_table_13.csv", "pareto_layers.csv",
                 "wp7_summary.json", "wp7_report.md"):
        assert (D / name).is_file(), name
    rows = _rows("innov6_joint_table_13.csv")
    assert len(rows) == 13
    assert len(_rows("pareto_layers.csv")) == 31
    names = {r["key"] for r in rows}
    assert "MEIM" in names
    assert {"TMP", "DMSO", "TEGDME"}.issubset(names)


def test_wp7_verdicts_and_layers():
    s = _json()
    assert s["H7_1"]["passed"] is True
    assert s["H7_1"]["n_with_S_f"] == 3
    assert s["H7_2"]["passed"] is True
    assert s["H7_2"]["pure_front_on_common"] == ["DMA", "DMF", "DMSO"]
    assert s["H7_2"]["gfn2_front_on_common"] == ["DMA", "DMF", "DMSO", "TMP"]
    assert s["H7_3"]["passed"] is True
    assert s["H7_3"]["expected"] == s["H7_3"]["recomputed"]
    assert s["H7_4"]["passed"] is True
    assert s["H7_4"]["forbidden_columns"] == []


def test_wp7_source_and_physical_boundaries():
    rows = {r["key"]: r for r in _rows("innov6_joint_table_13.csv")}
    assert rows["MEIM"]["eps_source"] == "CRAFT_predicted"
    assert rows["TMP"]["eps_source"] == "measured_De"
    assert rows["TMP"]["repo_a_S_f_ev"] != ""
    assert rows["DMI"]["gfn2_IP_free_gas_ev"] == ""
    text = (D / "wp7_report.md").read_text(encoding="utf-8")
    assert "不是 Gibbs" in text
    assert "纯组分物性" in text
    assert "加权" in text
    assert "MEIM" in text
