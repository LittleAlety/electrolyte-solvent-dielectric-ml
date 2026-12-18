"""OPEN RESEARCH 2.4 contract tests."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import yaml

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
O24 = REPO / "outputs/physics_completion/open_research_2_4"


def _j(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def _rows(p):
    with Path(p).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp2401_2402_audit_and_core_reference():
    a = _j(O24 / "wp2401_20261218/wp2401_audit.json")
    assert abs(a["recomputed"]["pair_A_rho_static"] + 0.9805956166604733) < 1e-9
    assert abs(a["recomputed"]["pair_A_rho_response"] + 0.37018162681440947) < 1e-9
    assert a["jobs"]["n_ledger"] == 143 and a["jobs"]["n_ok"] == 141
    assert a["jobs"]["n_2_2"] == 100 and a["jobs"]["n_2_3"] == 43
    s = _j(O24 / "wp2402_20261218/wp2402_summary.json")
    assert s["diagnosis"]["median_vs_mean_all_rows"][0] > 60
    assert s["by_molecule"]["TMP_deep_min_range_ev"][0] < -2000
    c1 = s["same_element_c1s_estimator"]
    assert c1["ion_rows_max_abs_diff_ev"] < 0.5
    assert c1["n_pairs"] == 42


def test_wp2403_wp2409():
    rows = _rows(O24 / "wp2403_20261218/wp2403_orbital_matching.csv")
    assert len(rows) == 42
    d = {(r["molecule"], r["control"]): r for r in rows}
    assert float(d[("DMC", "A_neutral")]["matched_mean_abs_delta_ev"]) < 0.5
    assert float(d[("DMC", "E_li_frozen")]["matched_mean_abs_delta_ev"]) > 3.0
    cap = {r["capability"]: r for r in _rows(O24 / "wp2409_20261218/EMBEDDING_CAPABILITY_MATRIX.csv")}
    assert len(cap) == 15
    assert cap["ORCA SAPT"]["available"] == "False"
    assert cap["PySCF"]["available"] == "False"
    assert cap["ORCA static polarizability (Polar 1)"]["available"] == "True"


def test_wp2412_k():
    rows = _rows(O24 / "wp2412_20261218/wp2412_K_summary.csv")
    d = {r["molecule"]: r for r in rows}
    assert len(rows) == 2
    assert abs(float(d["DMC"]["dHOMO"]) - 3.7235) < 0.01
    assert abs(float(d["DME"]["dHOMO"]) - 3.572) < 0.01
    assert abs(float(d["DMC"]["dCore"]) - 4.4268) < 0.01


def test_wp2423_polar_and_field():
    rows = _rows(O24 / "wp2423_20261218/wp2423_polarizability_panel.csv")
    assert len(rows) == 12
    assert all(r["terminated"] == "True" and r["scf_converged"] == "True" for r in rows)
    d = {(r["molecule"], r["medium"]): float(r["alpha_iso_au"]) for r in rows}
    assert abs(d[("DMC", "gas")] - 46.80449) < 0.01
    assert abs(d[("DMC", "water")] - 62.58572) < 0.01
    assert abs(d[("DME", "water")] - 77.10913) < 0.01
    assert all(d[(m, "water")] > d[(m, "gas")] for m in ("DMC", "DME", "AN", "DMF", "TMP", "HEX"))
    panel = _rows(REPO / "POLARIZABILITY_TENSOR_PANEL.csv")
    assert len(panel) == 12
    f = _j(O24 / "wp2422_20261218/wp2422_3d_field_summary.json")
    assert abs(f["E0_eh"] + 343.552362373181) < 1e-6
    assert abs(f["alpha_iso_from_diag_au"] - 46.824235854122286) < 0.01
    assert abs(f["mu_from_energy_derivative_eh_per_au"]["z"] - 0.1657129796967638) < 0.01


def test_wp2433_explicit():
    rows = {r["molecule"]: r for r in _rows(O24 / "wp2433_20261218/wp2433_explicit_cluster_summary.csv")}
    assert len(rows) == 2
    assert abs(float(rows["DMC"]["dHOMO_explicit_cluster"]) - 3.3859) < 0.01
    assert abs(float(rows["DME"]["dHOMO_explicit_cluster"]) - 3.757) < 0.01
    assert abs(float(rows["DMC"]["dCore_explicit_cluster"]) - 4.0945) < 0.01


def test_wp2450_retry():
    rows = {r["molecule"]: r for r in _rows(O24 / "wp2450_20261218/wp2450_anion_water_retry.csv")}
    assert len(rows) == 3
    dmc = rows["DMC"]
    assert dmc["terminated"] == "True" and dmc["stability_stable"] == "True"
    assert abs(float(dmc["EA_ev"]) - 0.7412436874) < 0.001
    for m in ("AN", "DME"):
        assert rows[m]["terminated"] == "False"
        assert rows[m]["scf_converged"] == "True"
        assert rows[m]["stability_stable"] == "False"
        assert "unstable" in rows[m]["note"]
        assert rows[m]["EA_ev"] == ""


def test_wp2446_dec_search():
    s = _j(O24 / "wp2446_20261218/wp2446_dec_search_summary.json")
    assert abs(s["saddle"]["energy_eh"] + 739.175515173078) < 1e-6
    assert abs(s["saddle"]["imaginary_frequencies_cm-1"][0] + 61.36) < 0.01
    assert s["saddle"]["n_atoms"] == 35
    assert any(r.get("opt_converged") for r in s["opt_runs"] if r.get("terminated"))
    assert "freq_r2scan" in s and "sp_wb97x" in s
    assert s["freq_r2scan"]["terminated"] is True
    assert s["freq_r2scan"]["n_imaginary"] == 0
    assert s["sp_wb97x"]["terminated"] is True
    assert abs(s["sp_wb97x"]["energy_eh"] + 739.174832361104) < 1e-5
    # method-dependent PES: the r2SCAN-3c minimum is HIGHER at wB97X-D4/def2-TZVPD
    assert s["delta_E_vs_saddle_ev"] > 0.0
    assert abs(s["delta_E_vs_saddle_ev"] - 0.01858026035795684) < 1e-4
    assert "HIGHER" in s["verdict"]


def test_core_deliverables_2_4():
    for n in (
        "OPEN_RESEARCH_2_4_MASTER_PLAN.md", "OPEN_RESEARCH_2_3_INDEPENDENT_AUDIT.md",
        "CORE_REFERENCE_ANOMALY_REPORT.md", "GAUGE_CONSISTENT_RESPONSE_THEORY.md",
        "ORBITAL_MATCHING_REPORT.md", "MATCHED_REACTION_FIELD_REPORT_2_4.md",
        "EMBEDDING_CAPABILITY_MATRIX.csv", "ION_SPECIFICITY_THEORY_2_4.md",
        "ION_SPECIFICITY_COMPETING_MECHANISMS.csv", "MOLECULAR_RESPONSE_TENSOR_THEORY.md",
        "POLARIZABILITY_TENSOR_PANEL.csv", "FIELD_RESPONSE_VALIDITY_DOMAIN.csv",
        "MANY_BODY_RESPONSE_THEORY_2_4.md", "PAIR_AND_CLUSTER_RESPONSE_DATASET.csv",
        "DEC_MINIMUM_SEARCH_REPORT_2_4.md", "CONFORMATIONAL_SUFFICIENCY_C3_REPORT.md",
        "ELECTRON_BINDING_DIAGNOSTICS_2_4.md", "ORP5_DIAGNOSTIC_REPORT_2_4.md",
        "RESPONSE_TRANSFERABILITY_THEORY_2_4.md", "MODEL_COMPETITION_RESULTS.csv",
        "INFORMATION_ABLATION_RESULTS.csv", "INDEPENDENT_PREDICTION_RESULTS_2_4.csv",
        "CROSS_REPO_HANDOFF_2_4.md", "NOVELTY_AND_COMPETING_THEORIES_2_4.md",
        "HYPOTHESIS_REGISTER_2_4.md", "HYPOTHESIS_REGISTER_2_4.csv",
        "OPEN_RESEARCH_2_4_GATE_STATUS.csv", "OPEN_RESEARCH_2_4_NEGATIVE_RESULTS.md",
        "OPEN_RESEARCH_2_4_FINAL_REPORT.md", "REPRODUCIBILITY_MANIFEST.json",
        "SHA256SUMS.txt", "MODEL_REGISTRY_2_4.yaml", "CALCULATION_REGISTRY_2_4.csv",
        "EVIDENCE_REGISTER_2_4.csv", "PREDICTION_REGISTER_2_4.csv",
        "COMPLETED_TASKS.csv",
    ):
        assert (REPO / n).is_file(), n
    text = (REPO / "OPEN_RESEARCH_2_4_FINAL_REPORT.md").read_text(encoding="utf-8")
    assert "NOT_IDENTIFIABLE" in text and "C3" in text and "OR-P5" in text


def test_registers_and_gates():
    models = yaml.safe_load((REPO / "MODEL_REGISTRY_2_4.yaml").read_text(encoding="utf-8"))
    assert len(models["models"]) == 18
    assert {m["id"] for m in models["models"]} == {f"M{i:02d}" for i in range(1, 19)}
    comp = _rows(REPO / "MODEL_COMPETITION_RESULTS.csv")
    assert len(comp) == 18
    abl = _rows(REPO / "INFORMATION_ABLATION_RESULTS.csv")
    assert len(abl) == 6
    assert any(r["ablation_id"] == "ABL-05" and abs(float(r["delta_vs_full"])) < 1e-9 for r in abl)
    ev = _rows(REPO / "EVIDENCE_REGISTER_2_4.csv")
    assert len(ev) == 21
    hyp = _rows(REPO / "HYPOTHESIS_REGISTER_2_4.csv")
    assert len(hyp) == 12
    assert {r["hypothesis_id"] for r in hyp} == {f"H2.4-{i}" for i in range(1, 13)}
    pred = _rows(REPO / "INDEPENDENT_PREDICTION_RESULTS_2_4.csv")
    assert len(pred) == 15
    p = {r["prediction_id"]: r["result_status"] for r in pred}
    assert p["P3.1"] == "PASS" and p["P2.2-2"] == "PASS" and p["P2.2-1"] == "FAIL"
    assert sum(1 for v in p.values() if v == "NOT_TESTED") == 12
    newp = _rows(REPO / "PREDICTION_REGISTER_2_4.csv")
    assert len(newp) >= 5
    gates = {r["gate"]: r["status"] for r in _rows(REPO / "OPEN_RESEARCH_2_4_GATE_STATUS.csv")}
    assert len(gates) == 16
    assert gates["OR24-G0"] == "PASS" and gates["OR24-G1"] == "PASS"
    assert gates["OR24-G5"] == "NOT_ACHIEVED" and gates["OR24-G6"] == "PARTIAL"
    assert gates["OR24-G10"] == "NOT_ACHIEVED" and gates["OR24-G12"] == "NOT_ACHIEVED"
    calc = _rows(REPO / "CALCULATION_REGISTRY_2_4.csv")
    assert sum(int(r["n_jobs"]) for r in calc) == 35


def test_hpc_ledger_and_state():
    led = _rows(REPO / "HPC_RESOURCE_LEDGER.csv")
    rows24 = [r for r in led if "or_2_4" in r["job_dir"]]
    assert len(rows24) == 35
    assert sum(1 for r in rows24 if r["status"] == "ok") == 33
    assert len(led) == 143 + 35
    st = _j(REPO / "RESEARCH_STATE.json")
    assert st["baseline_repo_a"] == "e245f91"
    assert st["new_orca_jobs_2_4"]["total"] == 35
    assert st["historical_preserved"] and "Li-specific NOT_IDENTIFIABLE" in " ".join(st["key_findings"])
