"""OPEN RESEARCH 2.2 contract tests."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
B22 = REPO / "outputs/physics_completion/open_research_2_2"


def _j(p):
    return json.loads(p.read_text(encoding="utf-8"))


def _rows(p):
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp0_audit_correction():
    s = _j(B22 / "wp0_20261217/wp0_audit_summary.json")
    a = s["pair_A"]
    assert a["n"] == 241
    assert abs(a["rho_static_pearson"] + 0.98059561666) < 1e-9
    assert abs(a["rho_response_pearson"] + 0.3701816268) < 1e-9
    assert abs(a["rho_response_centered_dy"] - a["rho_response_pearson"]) < 1e-12
    assert abs(a["rho_formula"] - a["rho_response_pearson"]) < 1e-9
    assert s["verdicts"]["pair_A_mean_shift_not_cause"] is True
    assert s["verdicts"]["identity_360_verified"] is True
    assert s["verdicts"]["tmp_sign_relation_verified"] is True
    assert "mean_shift_note" in a


def test_wp1_wp2_84_jobs_and_control_numbers():
    raw = _rows(B22 / "wp2_20261217/wp2_orca_controls_raw.csv")
    assert len(raw) == 84
    assert all(r["status"] == "ok" for r in raw)
    assert len({r["molecule"] for r in raw}) == 6
    assert len({r["control"] for r in raw}) == 7
    assert len({r["medium"] for r in raw}) == 2
    s = _j(B22 / "wp1_20261217/wp1_wp2_summary.json")
    cs = {r["control"]: r for r in s["control_summary"]}
    assert 3.7 < cs["E_li_frozen"]["median_homo_shift_ev"] < 3.9
    assert 4.1 < cs["E_li_frozen"]["median_core_shift_ev"] < 4.4
    assert abs(cs["E_li_frozen"]["median_internal_shift_ev"]) < 0.5
    assert abs(cs["A_neutral"]["median_homo_shift_ev"]) < 0.2
    assert abs(cs["B_pc"]["median_homo_shift_ev"]) < 0.1
    # vertical IP shifts all negative
    for v in s["vertical_IP_shift_gas_to_water_ev"].values():
        assert v < 0
    # P3.1
    wp3 = _j(B22 / "wp3_20261217/wp3_prediction_results.json")
    assert wp3["P3_1_status"] == "PASS"
    assert min(x["li_minus_pc"] for x in wp3["P3_1"]["values"]) > 2.5


def test_hpc_ledger_and_predictions_results():
    led = _rows(REPO / "HPC_RESOURCE_LEDGER.csv")
    # cumulative ledger: the 2.2 baseline 100 rows remain a subset
    assert len(led) >= 100
    assert sum(1 for r in led if r['status'] == 'ok') >= 98
    assert all(float(r["nprocs"]) == 4 for r in led)
    res = _rows(REPO / "INDEPENDENT_PREDICTION_RESULTS.csv")
    assert len(res) == 9
    by = {r["prediction_id"]: r for r in res}
    assert by["P3.1"]["result_status"] == "PASS"
    for k in ("P2.1A", "P2.1B", "P3.4", "P4.1", "P4.2", "P5.1", "P6.1", "P7.1"):
        assert by[k]["result_status"].startswith("NOT_TESTED")


def test_core_documents_exist_and_claims():
    for name in ("OPEN_RESEARCH_2_2_MASTER_PLAN.md", "OPEN_RESEARCH_2_1_INDEPENDENT_AUDIT.md",
                 "ELECTROSTATIC_REFERENCE_AUDIT.md", "CHARGE_FIELD_COORDINATION_DECOMPOSITION.md",
                 "RESPONSE_TRANSFERABILITY_THEORY.md", "CONFORMATIONAL_SUFFICIENCY_REPORT.md",
                 "REDUCTION_STATE_DIAGNOSTICS.md", "MANY_BODY_RESPONSE_REPORT.md",
                 "ORP5_SEQUENTIAL_DESIGN.md", "CROSS_REPO_HANDOFF_2_2.md",
                 "HYPOTHESIS_REGISTER_2_2.md", "NOVELTY_AND_COMPETING_THEORIES.md",
                 "OPEN_RESEARCH_2_2_FINAL_REPORT.md"):
        assert (REPO / name).is_file(), name
    audit = (REPO / "OPEN_RESEARCH_2_1_INDEPENDENT_AUDIT.md").read_text(encoding="utf-8")
    assert "不会改变 Pearson" in audit or "不改变 Pearson" in audit
    assert "SOMO" in audit
    final = (REPO / "OPEN_RESEARCH_2_2_FINAL_REPORT.md").read_text(encoding="utf-8")
    assert "84" in final and "P3.1" in final
    assert "NOT_IDENTIFIABLE" in final or "不可识别" in final
    assert "未启动" in final


def test_wp4_to_wp9_summaries_and_new_predictions():
    for wp in ("wp4_20261217", "wp5_20261217", "wp6_20261217", "wp8_20261217", "wp9_20261217"):
        assert (B22 / wp).is_dir(), wp
    s4 = _j(B22 / "wp4_20261217/wp4_summary.json")
    assert s4["zero_new_calculation"] is True
    assert "NOT EXECUTED" in s4["levels"]["C3_extended"]
    s5 = _j(B22 / "wp5_20261217/wp5_summary.json")
    assert s5["historical_verdict"].startswith("reliable reduction axis NOT established")
    s6 = _j(B22 / "wp6_20261217/wp6_summary.json")
    assert "NOT_IDENTIFIABLE" in s6["nonadditivity"]
    q = _rows(B22 / "wp9_20261217/wp9_open_questions.csv")
    assert len(q) == 7
    preds = _rows(REPO / "INDEPENDENT_PREDICTION_REGISTER_2_2.csv")
    assert len(preds) == 6
    assert all(p["status"] == "FROZEN_FOR_FUTURE_VALIDATION" for p in preds)
    assert all(p["prediction_id"].startswith("P2.2-") for p in preds)


def test_wp5_small_reduction_diagnostic():
    d = _rows(B22 / "wp5_20261217/wp5_ma_def2_stab_diagnostic.csv")
    by = {(r["molecule"], r["medium"]): r for r in d}
    assert float(by[("DMC", "gas")]["EA_ev"]) < 0
    assert float(by[("AN", "gas")]["EA_ev"]) < 0
    assert float(by[("DME", "gas")]["EA_ev"]) < 0
    assert float(by[("DMC", "water")]["EA_ev"]) > 0
    assert by[("DMC", "water")]["stability_stable"] == "True"
    assert by[("AN", "water")]["anion_ok"] == "False"
    assert by[("DME", "water")]["anion_ok"] == "False"
    s = _j(B22 / "wp5_20261217/wp5_diag_summary.json")
    assert s["findings"]["gas_EA_all_negative"] is True
