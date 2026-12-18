"""OPEN RESEARCH 2.1 WP1: identity, provenance, leakage audit contract."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217"


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp1_required_outputs_and_shapes():
    for name in ("core239_microphysics.csv", "w21_246_microphysics.csv",
                 "cross_repo_identity_union.csv", "descriptor_provenance.csv",
                 "descriptor_applicability_domain.csv", "identity_conflicts.csv",
                 "feature_leakage_audit.md", "CROSS_REPO_HANDOFF_2_1.md"):
        assert (D / name).is_file(), name
    assert len(_rows("core239_microphysics.csv")) == 239
    assert len(_rows("w21_246_microphysics.csv")) == 246
    assert len(_rows("cross_repo_identity_union.csv")) == 360
    assert len(_rows("descriptor_provenance.csv")) == 81
    assert len(_rows("descriptor_applicability_domain.csv")) == 8
    assert len(_rows("identity_conflicts.csv")) == 33


def test_wp1_identity_union_and_conflicts():
    union = _rows("cross_repo_identity_union.csv")
    assert sum(int(r["in_core239"]) for r in union) == 239
    assert sum(int(r["in_w21_246"]) for r in union) == 246
    assert sum(1 for r in union if r["membership"] == "core239+w21") == 125
    assert sum(int(r["identity_verified"]) for r in union) == 360
    classes = Counter(r["identity_class"] for r in union)
    assert classes["salt_or_ion_pair"] == 27
    assert classes["neutral_complex_disconnected"] == 1
    conflicts = _rows("identity_conflicts.csv")
    ctypes = Counter(r["conflict_type"] for r in conflicts)
    assert ctypes["name_synonym"] == 4
    assert ctypes["tautomer_or_smiles_representation"] == 1
    assert ctypes["salt_or_ion_pair"] == 27
    assert ctypes["neutral_complex_disconnected"] == 1
    taut = [r for r in conflicts if r["conflict_type"] == "tautomer_or_smiles_representation"]
    assert taut and taut[0]["inchikey"] == "OHLUUHNLEMFGTQ-UHFFFAOYSA-N"


def test_wp1_target_columns_are_prefixed_and_audited():
    for name in ("core239_microphysics.csv", "w21_246_microphysics.csv"):
        cols = set(_rows(name)[0])
        assert "target_epsilon_measured" in cols
        assert "epsilon" not in cols
        assert all(c.startswith("target_") for c in cols if "epsilon" in c or c == "target_state_evidence_path")
    core = _rows("core239_microphysics.csv")
    assert sum(1 for r in core if r["orca_sp_gap_ev"] != "") == 239
    text = (D / "feature_leakage_audit.md").read_text(encoding="utf-8")
    assert "目标列" in text or "target" in text.lower()
    assert "选择偏倚" in text
    assert "target_epsilon_measured" in text
    handoff = (D / "CROSS_REPO_HANDOFF_2_1.md").read_text(encoding="utf-8")
    assert "360" in handoff and "125" in handoff
    assert "salt/ion pair" in handoff
    assert "tautomer" in handoff
