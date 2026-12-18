"""OPEN RESEARCH 2.0 WP1: cross-repo resource audit contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp1_20261217"


def _json():
    return json.loads((D / "resource_audit_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp1_outputs_exist_and_universe_is_deduplicated():
    for name in ("molecule_universe.csv", "electronic_structure_coverage.csv",
                 "protocol_compatibility.csv", "resource_audit_summary.json",
                 "chemical_space_representativeness.md",
                 "CROSS_REPO_RESOURCE_AUDIT.md"):
        assert (D / name).is_file(), name
    rows = _rows("molecule_universe.csv")
    s = _json()
    assert len(rows) == s["universe"]["n_unique_inchikey"] == 32612
    assert len({r["inchikey"] for r in rows}) == len(rows)
    # identity classes partition the universe
    counts = {}
    for r in rows:
        counts[r["identity_class"]] = counts.get(r["identity_class"], 0) + 1
    assert counts == s["universe"]["identity_class_counts"]
    assert counts["neutral"] + counts["salt_or_ion_pair"] + counts["charged"] + counts["unknown"] == len(rows)
    # unknown entries are exactly those without a SMILES
    assert all(not r["smiles"] for r in rows if r["identity_class"] == "unknown")


def test_wp1_anchor_and_required_memberships():
    s = _json()
    assert s["anchors"]["repo_b_head"].startswith("617be6c")
    assert s["anchors"]["repo_b_branch"] == "design03"
    assert s["anchors"]["repo_a_audited_anchor"] == "bfcd3ef"
    assert s["anchors"]["repo_b_audited_anchor"] == "617be6c"
    assert s["dataset_counts"]["A23"] == 23
    assert s["dataset_counts"]["B_core239"] == 239
    assert s["dataset_counts"]["B_w21_246"] == 246
    assert s["dataset_counts"]["B_thermoml_2013"] == 2013
    # fixed membership facts that representativeness depends on
    rows = _rows("molecule_universe.csv")
    a23 = [r for r in rows if r["in_A23"] == "True"]
    assert len(a23) == 23
    assert sum(1 for r in a23 if r["in_B_w21_246"] == "True") == 19
    assert sum(1 for r in a23 if r["in_B_core239"] == "True") == 7
    assert sum(1 for r in a23 if r["in_A_main12"] == "True"
               and r["in_B_core239"] == "True") == 3
    assert s["universe"]["n_core239_intersect_w21"] == 125


def test_wp1_protocol_table_and_coverage_are_consistent():
    s = _json()
    prot = _rows("protocol_compatibility.csv")
    assert len(prot) >= 14
    ids = {r["protocol_id"] for r in prot}
    for pid in ("A_WB97XD4_TZVPD_SMD", "B_GFN2_XTB_ALPB_W23_MEDIUM",
                "B_ORCA_R2SCAN3C_W24_2", "B_ORCA_R2SCAN3C_239",
                "B_WB97XV_TZVPPD_SMD185", "B_EXPERIMENT_THERMOML"):
        assert pid in ids, pid
    cov = _rows("electronic_structure_coverage.csv")
    assert len(cov) == 32612
    assert sum(1 for r in cov if r["has_homo_lumo_gap"] == "True") == s["coverage"]["has_homo_lumo_gap"]
    assert sum(1 for r in cov if r["has_ensemble"] == "True") == 12


def test_wp1_representativeness_report_states_the_honest_limits():
    text = (D / "chemical_space_representativeness.md").read_text(encoding="utf-8")
    assert "19/23" in text and "7/23" in text and "3/12" in text
    assert "32612" in text
    assert "不代表" in text
    audit = (D / "CROSS_REPO_RESOURCE_AUDIT.md").read_text(encoding="utf-8")
    assert "617be6c" in audit
    assert "不作为本轮证据" in audit
