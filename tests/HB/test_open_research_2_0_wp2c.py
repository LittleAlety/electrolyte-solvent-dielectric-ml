"""OPEN RESEARCH 2.0 WP2C: reduction-axis legality contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp2c_20261217"


def _json():
    return json.loads((D / "wp2c_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp2c_outputs_and_shapes():
    for name in ("gfn2_medium_legality.csv", "gfn2_medium_summary.csv",
                 "orca_state_legality.csv", "orca_state_legality_summary.csv",
                 "paired_gfn2_orca_legality.csv", "ea_bound_consistency.csv",
                 "state_identity_audit.csv", "wp2c_summary.json", "wp2c_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("gfn2_medium_legality.csv")) == 246 * 4
    assert len(_rows("orca_state_legality.csv")) == 28 * 2
    assert len(_rows("paired_gfn2_orca_legality.csv")) == 22
    assert len(_rows("state_identity_audit.csv")) == 4


def test_wp2c_verdicts_and_key_counts():
    s = _json()
    assert s["H2C_1"]["passed"] is True
    assert [s["H2C_1"]["per_medium"][m]["legal"]
            for m in ("gas", "thf", "benzaldehyde", "water")] == [52, 154, 154, 161]
    assert s["H2C_2"]["passed"] is False
    assert s["H2C_2"]["orca_gas_legal_full_w24_2"] == 0
    assert s["H2C_2"]["paired_gfn2_legal"] == 1
    assert s["H2C_2"]["paired_orca_legal"] == 0
    assert s["H2C_2"]["paired_legal_kappa"] == 0.0
    assert s["H2C_3"]["passed"] is False
    assert abs(s["H2C_3"]["agreement"] - 0.8773388773388774) < 1e-9
    gas = next(r for r in s["H2C_3"]["per_medium"] if r["medium"] == "gas")
    assert abs(gas["agreement"] - 0.588) < 0.01
    assert s["reliability_verdict"]["reliable_reduction_axis"] is False
    assert s["reliability_verdict"]["conditions"]["legal_subset_ge_5"] is False
    assert s["reliability_verdict"]["conditions"]["cross_level_legal_agreement"] is False
    assert s["reliability_verdict"]["conditions"]["ea_bound_consistency"] is False


def test_wp2c_missing_evidence_is_not_guessed():
    s = _json()
    me = s["H2C_4_missing_evidence"]
    for key in ("diffuse_basis_sensitivity", "wavefunction_stability",
                "adiabatic_EA_with_relaxation", "explicit_solvent_EA"):
        assert me[key] == "MISSING_NOT_COMPUTED", key
    assert s["reliability_verdict"]["conditions"]["diffuse_basis_present"] is False
    assert s["reliability_verdict"]["conditions"]["wavefunction_stability_present"] is False


def test_wp2c_report_keeps_undecidable_verdict():
    text = (D / "wp2c_report.md").read_text(encoding="utf-8")
    assert "不可判定" in text
    assert "H2C-3 FAIL" in text
    assert "MISSING_NOT_COMPUTED" in text
    assert "0/28" in text
