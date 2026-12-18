"""Contract tests for DESIGN-04 deliverables and frozen gate verdicts.

Read-only over docs/design04 and outputs/design04; does not rerun heavy computations
(except one small call to the multiproperty design API).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DOCS = ROOT / "docs" / "design04"
OUT = ROOT / "outputs" / "design04"


def jload(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def test_required_docs_exist():
    required = [
        "DESIGN04_MASTER_PLAN.md", "DESIGN04_HYPOTHESIS_REGISTER.md",
        "DESIGN03_INDEPENDENT_AUDIT.md", "INVERSE_DESIGN_ERROR_THEORY.md",
        "NONIDEAL_DIELECTRIC_MODEL.md", "VISCOSITY_DATA_AND_MODEL_REPORT.md",
        "UNCERTAINTY_CALIBRATION_REPORT.md", "CROSS_REPO_ABLATION_REPORT.md",
        "MULTIPROPERTY_DESIGN_REPORT.md", "MD_MECHANISM_VALIDATION.md",
        "FROZEN_CANDIDATE_FORMULATIONS.csv", "PROSPECTIVE_EXPERIMENT_PROTOCOL.md",
        "NOVELTY_AND_COMPETING_RESEARCH.md", "DESIGN04_GATE_STATUS.csv",
        "DESIGN04_NEGATIVE_RESULTS.md", "DESIGN04_COMPLETION_REPORT.md",
    ]
    for f in required:
        assert (DOCS / f).exists(), f


def test_gate_verdicts_and_history():
    g = pd.read_csv(DOCS / "DESIGN04_GATE_STATUS.csv").set_index("gate")
    expected = {
        "D4-G0": "PARTIAL", "D4-G1": "PARTIAL", "D4-G2": "FAIL",
        "D4-G3": "PARTIAL", "D4-G4": "PARTIAL", "D4-G5": "FAIL",
        "D4-G6": "PASS", "D4-G7": "PASS", "D4-G8": "NOT_ACHIEVED",
        "D4-G9": "PASS",
    }
    for k, v in expected.items():
        assert g.loc[k, "status"] == v, (k, g.loc[k, "status"])
    # historical negatives preserved
    assert g.loc["HIST_D3_G3", "status"] == "FAIL"
    assert g.loc["HIST_D3_G5", "status"] == "FAIL"
    assert g.loc["HIST_D3_G8", "status"] == "NOT_ACHIEVED"
    assert g.loc["HIST_G2", "status"] == "FAIL"
    assert g.loc["HIST_G5_G6", "status"] == "NOT_ACHIEVED"


def test_audit_findings():
    chk = pd.read_csv(OUT / "audit/audit_checks.csv")
    assert len(chk) == 41
    assert (chk.status == "MISMATCH").sum() == 0
    assert (chk.status == "FINDING").sum() >= 10
    der = pd.read_csv(OUT / "audit/derivative_check.csv")
    assert len(der) > 500
    for rule in ("lichtenecker", "looyenga", "cm"):
        s = der[der.rule == rule]
        assert s.rel_err_stored_Fx_vs_FD.gt(1e-3).mean() > 0.99
        assert s.rel_err_corr_Fx_vs_FD.lt(1e-3).all()
    summ = jload("audit/audit_summary.json")
    assert summ["n_finding"] == 12
    assert abs(summ["corrected_precision_overall"]["frac_sufficient_corrected"] - 0.459) < 0.002
    cs = pd.read_csv(OUT / "audit/corrected_precision_summary.csv")
    assert {"lichtenecker", "looyenga", "cm"} <= set(cs.rule.unique())


def test_error_theory_outputs():
    sens = pd.read_csv(OUT / "error_theory/corrected_sensitivity.csv")
    assert len(sens) == 8685 and sens.task_id.nunique() == 1737
    assert sens.unreachable.mean() > 0.10  # boundary/unreachable is substantial
    val = pd.read_csv(OUT / "error_theory/propagation_validation_summary.csv")
    # first-order median ratio ~1; second-order similar; all rows present
    assert len(val) == 8
    assert val.median_ratio_mc_over_first.between(0.8, 1.05).all()
    assert val.mean_coverage80_first.between(0.75, 0.90).all()
    sc = pd.read_csv(OUT / "error_theory/prediction_uncertainty_scenarios.csv")
    assert {"gaussian_d1", "craft_test_pool", "m0_test_pool", "same_bias"} <= set(sc.scenario)
    # CRPS improvement vs first-order is not positive (pre-registered D4-G1 partial)
    assert (sc.crps_improvement.dropna() < 0).mean() > 0.6
    ae = pd.read_csv(OUT / "error_theory/actual_endpoint_design_errors.csv")
    assert len(ae) >= 6
    assert np.isclose(ae[ae.method == "S1_looyenga"].hit_rate.iloc[0], 0.557, atol=0.002)
    assert np.isclose(ae[ae.method == "M0_looyenga"].hit_rate.iloc[0], 0.185, atol=0.005)


def test_risk_model():
    b = pd.read_csv(OUT / "risk/risk_model_benchmark.csv")
    assert len(b) == 7
    s7 = b[b.feature_set == "S7_physical_combination"].iloc[0]
    assert 0.83 < s7.auc < 0.88
    assert 0.19 < s7.brier < 0.22
    assert s7.ece > 0.10  # calibration fails under dev->test prior shift
    assert 0.9 < s7.calib_slope < 1.15
    assert s7["hit_at_coverage_0.5"] < 0.90  # D3-G3 remains unmet
    sm = jload("risk/risk_summary.json")
    assert sm["test_label_agreement_with_frozen_benchmark"] == 1.0
    assert abs(sm["dev_fail_rate"] - 0.144) < 0.01
    assert abs(sm["test_fail_rate"] - 0.443) < 0.01


def test_nonideal_models():
    spec = jload("nonideal/model_specs.json")
    assert spec["verdicts"]["D4_G2"]["verdict"] == "FAIL"
    assert spec["verdicts"]["H402"]["verdict"] == "FAIL"
    assert spec["verdicts"]["H409"]["verdict"] == "PASS"
    b = pd.read_csv(OUT / "nonideal/model_benchmark.csv")
    assert set(b.model.unique()) == {f"M{i}" for i in range(9)}
    t = b[b.split == "test"].set_index(["stratum", "model"]).rmse
    assert abs(t[("overall", "M5")] - 4.385) < 0.01
    assert t[("overall", "M6")] < t[("overall", "M5")]
    assert t[("overall", "M8")] < 2.0
    # pure limits and symmetry checks pass
    assert spec["checks"]["pure_limits_pass"] is True
    assert spec["checks"]["exchange_symmetry_pass"] is True
    # M8 excluded from no-measurement verdict
    assert "M8" in spec["verdicts"]["D4_G2"]["M8_note"]


def test_viscosity_data_and_models():
    s = jload("viscosity/viscosity_summary.json")
    assert s["verdicts"]["D4_G4"]["verdict"] == "PARTIAL"
    assert s["verdicts"]["H404"]["verdict"] == "FAIL"
    assert s["verdicts"]["H403"]["verdict"] == "NOT_SUPPORTED"
    assert s["target_ge30"]["target_reached"] is False
    assert s["verdicts"]["D4_G4"]["n_systems_AB"] == 24
    assert abs(s["verdicts"]["D4_G4"]["heldout_log_mae_primary"] - 0.068) < 0.005
    assert s["verdicts"]["D4_G4"]["joint_hit_primary"] >= 0.60
    ms = pd.read_csv(OUT / "viscosity/matched_systems.csv")
    ts = ms[ms.record_type == "tier_summary"].set_index("tier")
    assert ts.loc["A", "n_points"] == 49 and ts.loc["B", "n_points"] == 191
    assert ts.loc["A_or_B_union", "n_systems"] == 24


def test_acquisition_and_conformal():
    c = jload("acquisition/calibration_summary.json")
    v = c["verdicts"]
    assert v["H408_supported"] == 0
    assert v["H407_supported"] == 0
    assert v["D4_G3_frozen_budgets_0_1_3"]["verdict"] == "PARTIAL"
    assert v["D4_G3_by_budget"]["0"]["verdict"] == "FAIL"
    ps = pd.read_csv(OUT / "acquisition/policy_summary.csv")
    p1 = ps[(ps.policy == "P1_fixed_equal") & (ps.stratum == "ALL")].set_index("budget").hit_rate
    assert p1.loc[1] > 0.90 and p1.loc[2] > 0.95 and p1.loc[3] > 0.99
    cc = pd.read_csv(OUT / "acquisition/conformal_coverage.csv")
    g0 = cc[(cc.target == "recommended_x") & (cc.method == "global_split")
            & (cc.stratum == "ALL") & (cc.budget == 0) & np.isclose(cc.nominal, 0.8)]
    assert list(g0.empirical_coverage)[0] < 0.60  # under-coverage
    mt = pd.read_csv(OUT / "acquisition/minimum_information_table.csv")
    assert len(mt) >= 12


def test_cross_repo_ablation():
    audit = jload("cross_repo/cross_repo_audit.json")
    assert audit["identity"]["union_n"] == 360
    assert audit["identity"]["li_qc"]["li_eligible_union"] == 156
    assert audit["feature_coverage_union"]["A6"] == 88
    pe = pd.read_csv(OUT / "cross_repo/ablation_pure_epsilon.csv")
    # primary complete-case A0 vs A6 (Ridge)
    p = pe[(pe.eval_regime == "primary_common_complete_case") & (pe.model == "Ridge")]
    a0 = p[p.feature_set == "A0"].mae.iloc[0]
    a6 = p[p.feature_set == "A6"].mae.iloc[0]
    assert a6 > a0  # repo A descriptors did not improve primary
    risk = pd.read_csv(OUT / "cross_repo/ablation_design_risk.csv")
    assert {"A0_features", "classical_Fx_only", "A6_features"} <= set(risk.feature_set)
    # no target_* or legality/EA columns among features (audit)
    assert audit["feature_layers"] is not None


def test_multiproperty_program_and_candidates():
    js = pd.read_csv(OUT / "multiproperty/joint_design_summary.csv").set_index("group")
    assert js.loc["aprotic", "hit_both"] == 1.0
    assert js.loc["protic", "hit_both"] == 0.0
    assert js.loc["protic", "unreachable_frac"] > 0.20
    fz = pd.read_csv(DOCS / "FROZEN_CANDIDATE_FORMULATIONS.csv")
    assert len(fz) == 5
    assert fz.pair_key.nunique() == 5
    for c in ["x_rec", "eps_target", "eps_tol", "eta_max_Pa_s", "model_version",
              "decision_threshold", "evidence_grade", "next_experiment"]:
        assert c in fz.columns and fz[c].notna().all(), c
    val = pd.read_csv(OUT / "multiproperty/frozen_candidate_validation.csv")
    assert len(val) == 5
    assert abs(val.hit_both.mean() - 0.60) < 1e-6
    assert val[val.candidate_id.isin(["C03", "C04", "C05"])].hit_both.all()
    # program API smoke test on an aprotic system
    import sys
    sys.path.insert(0, str(ROOT / "scripts/design04"))
    import multiproperty_design as mpd
    res = mpd.design_candidate({"pair": "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N",
                                "T": 303.15, "eps_target": 2.06, "eps_tol": 0.5,
                                "eta_max": 2e-3, "risk_tolerance": 0.2})
    assert res["candidate"]["joint_hit_prob"] > 0.5
    assert "feasible_x_intervals" in res["candidate"]


def test_md_blocked_and_novelty():
    md = (DOCS / "MD_MECHANISM_VALIDATION.md").read_text(encoding="utf-8")
    assert "BLOCKED" in md and "am1bcc" in md
    nv = (DOCS / "NOVELTY_AND_COMPETING_RESEARCH.md").read_text(encoding="utf-8")
    assert nv.count("http") >= 12
    assert "CRAFT" in nv and "Looyenga" in nv and "conformal" in nv.lower()


def test_figures_exist():
    figs = list((DOCS / "figures").glob("*.png"))
    assert len(figs) >= 5
    assert all(f.stat().st_size > 20000 for f in figs)
