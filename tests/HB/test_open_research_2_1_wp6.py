"""OPEN RESEARCH 2.1 WP6: reduction/state-validity audit contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp6_20261217"


def _json():
    return json.loads((D / "wp6_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp6_outputs_and_shapes():
    for name in ("wp6_gfn2_legality_summary.csv", "wp6_orca_legality_summary.csv",
                 "wp6_paired_legality.csv", "wp6_missing_evidence_audit.csv",
                 "wp6_failure_taxonomy.csv", "wp6_summary.json", "wp6_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp6_gfn2_legality_summary.csv")) == 4
    assert len(_rows("wp6_orca_legality_summary.csv")) == 4
    assert len(_rows("wp6_paired_legality.csv")) == 44
    assert len(_rows("wp6_missing_evidence_audit.csv")) == 9
    assert len(_rows("wp6_failure_taxonomy.csv")) == 5


def test_wp6_reduction_axis_stays_unestablished():
    s = _json()
    g = _rows("wp6_gfn2_legality_summary.csv")
    assert [int(r["legal"]) for r in g] == [52, 154, 154, 161]
    assert abs(float(g[0]["bound_ea_positive_agreement"]) - 0.5934959349) < 1e-9
    o = _rows("wp6_orca_legality_summary.csv")
    o_map = {(r["subset"], r["medium"]): r for r in o}
    assert int(o_map[("full_28", "gas")]["legal"]) == 0
    assert int(o_map[("full_28", "smd_acetonitrile")]["legal"]) == 4
    assert int(o_map[("paired_22_registry", "gas")]["legal"]) == 0
    assert int(o_map[("paired_22_registry", "smd_acetonitrile")]["legal"]) == 2
    assert s["wp2c_reference"]["paired_legal_kappa"] == 0.0
    assert s["wp2c_reference"]["reliable_reduction_axis"] is False
    assert "NOT established" in s["conclusion"]


def test_wp6_missing_evidence_and_taxonomy():
    s = _json()
    missing = s["missing_evidence"]
    assert missing["diffuse basis sensitivity"] == "MISSING_NOT_COMPUTED"
    assert missing["wavefunction stability (STAB)"] == "MISSING_NOT_COMPUTED"
    assert missing["adiabatic EA with geometry relaxation"] == "MISSING_NOT_COMPUTED"
    assert missing["explicit-solvent EA"] == "MISSING_NOT_COMPUTED"
    text = (D / "wp6_report.md").read_text(encoding="utf-8")
    assert "不同类别" in text
    assert "不启动新计算" in text or "不启动" in text
    classes = {r["failure_class"] for r in _rows("wp6_failure_taxonomy.csv")}
    assert "isolated_nonbound_anion" in classes
    assert "environment_stabilized" in classes
    assert "method_limitation" in classes
