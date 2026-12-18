"""CROSS-REPO 1.1A batch A1 (CR129-134) contract tests."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
META = REPO / "outputs/cross_repo_v1_1/metadata"


def _rows(name):
    with (META / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_core_17_provenance_and_availability():
    prov = _rows("CORE_PROVENANCE.csv")
    assert len(prov) == 17
    assert {r["method"] for r in prov} == {"GFN2-xTB", "B3LYP/def2-SVP", "ORCA r2SCAN-3c"}
    avail = {r["feature_id"]: r for r in _rows("CORE_AVAILABILITY.csv")}
    assert len(avail) == 17
    assert int(avail["core.gfn2_polarizability_au"]["n_present"]) == 213
    assert int(avail["core.gfn2_dipole_D"]["n_present"]) == 238
    assert int(avail["core.b3lyp_dipole_D"]["n_present"]) == 234
    assert int(avail["core.orca_sp_dipole_D"]["n_present"]) == 238
    assert len(_rows("CORE_COMMON_AVAILABLE.csv")) == 210
    assert all(r["overlap_with_core"] == "none" for r in _rows("CORE_B0_OVERLAP.csv"))


def test_algebraic_gap_identity():
    rows = {r["method"]: r for r in _rows("CORE_ALGEBRAIC_REDUNDANCY.csv")}
    for m in ("GFN2", "ORCA_SP", "ORCA_OPT"):
        assert rows[m]["status"] == "IDENTITY_VERIFIED"
        assert float(rows[m]["max_abs_residual_ev"]) == 0.0
    assert rows["B3LYP"]["status"].startswith("NOT_TESTABLE")


def test_duplicate_audit_and_nma():
    legal = {r["metric"]: r["value"] for r in _rows("DUPLICATE_AUDIT_legal_eligible_true.csv")}
    assert legal["multi_row_groups"] == "0"
    assert legal["multi_microstate_groups"] == "0"
    assert legal["multi_context_groups"] == "0"
    nma = {r["item"]: r["value"] for r in _rows("NMA_AUDIT.csv")}
    assert nma["feature_rows"] == "46"
    assert nma["eligible_rows"] == "0"
    assert len(_rows("UNRESOLVED_IDENTITY_AUDIT.csv")) == 4


def test_method_geometry_pairs():
    rows = _rows("METHOD_GEOMETRY_PAIRS.csv")
    assert len(rows) == 23
    by = {r["pair_id"]: r for r in rows}
    assert by["C1.dipole"]["n_common"] == "238"
    assert by["C2.gap"]["n_common"] == "234"
    assert by["C4.dipole"]["n_common"] == "238"
    assert any(r["contrast_type"] == "missing_cross_cell" for r in rows)
    q = _rows("QUANTITY_CLASSIFICATION.csv")
    assert len(q) == 70
    assert any(r["feature_id"] == "core.gfn2_gap_ev" and r["quantity_class"] == "derived_orbital_gap" for r in q)


def test_selection_rules_frozen():
    rows = _rows("CONTEXT_SELECTION.csv")
    assert len(rows) == 11573
    c = Counter(r["action"] for r in rows)
    assert c["KEEP"] == 6975 and c["REVIEW"] == 131 and c["EXCLUDE"] == 4467
    assert all(r["rule_version"] == "v1.1-selection-1.0" for r in rows)
    assert all((r["action"] == "KEEP") == (r["reason"] == "unique legal QC-A value") for r in rows)
    assert len(_rows("CONTEXT_CONFLICTS.csv")) == 0
    assert len(_rows("QC_EXCLUSIONS.csv")) == 4598
    assert all(r["action"] != "KEEP" for r in _rows("QC_EXCLUSIONS.csv"))
    assert {r["action"] for r in _rows("QC_EXCLUSIONS.csv")} == {"EXCLUDE", "REVIEW"}


def test_ensemble_boundary_and_blockers():
    ens = {r["metric"]: r["value"] for r in _rows("ENSEMBLE_BOUNDARY_AUDIT.csv")}
    assert ens["A23_main_ensemble"] == "12"
    assert ens["A23_extension"] == "11"
    assert ens["v1.0_constructed_observations_total"] == "21"
    assert ens["STRICT48_states"] == "48"
    assert "298.15" in ens["STRICT48_temperature_K"]
    assert float(ens["coverage_12_of_360_pct"]) == 3.33
    assert len(_rows("BLOCKERS.csv")) == 9
