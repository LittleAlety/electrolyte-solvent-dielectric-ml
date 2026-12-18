"""DESIGN-05 output/data/model contract tests (read-only over structured outputs)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"
DOCS = ROOT / "docs/design05"


def jload(rel):
    return json.loads((OUT / rel).read_text(encoding="utf-8"))


def test_unified_property_database_and_units():
    s = jload("wp0503/unified_property_summary.json")
    assert s["thermoml_xml_files"] == 165
    assert s["thermoml_all_rows"] == 43758
    assert s["thermoml_selected_rows"] > 30000
    assert s["binary_dielectric_rows"] == 4183
    assert s["thermo_binary_rows"] > 3000
    cat = pd.read_csv(OUT / "wp0503/unified_property_catalog.csv")
    assert len(cat) >= 10
    for prop in ["Excess molar enthalpy", "Excess molar volume", "Refractive index"]:
        assert any(cat.property.str.contains(prop, regex=False)), prop
    man = pd.read_csv(ROOT / "data/design05/manifests/unified_property_manifest.csv")
    assert {"file", "sha256", "role"} <= set(man.columns)
    assert man.file.str.contains("thermoml_full").any()


def test_excess_thermo_matching_is_strict():
    m = pd.read_csv(OUT / "wp0513/thermo_dielectric_matches.csv")
    exact = m[m.match_tier.str.startswith("A")]
    assert len(exact[exact.thermo_property.str.contains("Excess")]) == 0
    s = jload("wp0514/result_summary.json")
    assert s["D5_G4_verdict"] == "NOT_IDENTIFIABLE"
    assert s["exact_excess_matches"] == 0
    b = pd.read_csv(OUT / "wp0514/model_comparison_B0_B7.csv")
    assert b.model_id.str.contains("B4").any()
    assert "NOT_IDENTIFIABLE" in b[b.model_id.str.contains("B4")].status.iloc[0]


def test_amplitude_shape_and_identifiability():
    s = jload("wp0505/result_summary.json")
    assert s["reference_rule_selected_on_dev"] == "vol_linear"
    assert s["D5_G1_verdict"] == "PARTIAL"
    assert s["D5_G1_criteria"]["same_budget_improvement_ge10pct_CI_excl0"] is False
    assert s["D5_G1_criteria"]["K3_explains_ge80pct"] is True
    c = pd.read_csv(OUT / "wp0505/shape_vs_rk_contrasts.csv")
    assert len(c) >= 4
    # same-budget shape model must not be reported as better when delta > 0
    assert (c[c.shape_model == "shape_global"].mean_delta > 0).all()
    s7 = jload("wp0507/result_summary.json")
    assert s7["D5_G2_verdict"] == "PASS_NEGATIVE_EQUIVALENT"
    comp = pd.read_csv(OUT / "wp0507/midpoint_vs_optimal.csv").set_index("split")
    assert comp.loc["test", "mean_rmse_mid"] < comp.loc["test", "mean_rmse_opt"]


def test_path_descriptors_and_cross_scale_negative():
    s = jload("wp0509/result_summary.json")
    assert s["D5_G3_pair_descriptor_gain"] is False
    assert s["feature_coverage"]["n_total"] > 300
    b = pd.read_csv(OUT / "wp0517/cross_scale_mixture_benchmark.csv")
    assert set(["L0_structure", "L1_static_electronic", "L2_polarization",
                "L3_coordination", "L4_pair_interactions"]) <= set(b.level)
    ct = pd.read_csv(OUT / "wp0517/cross_scale_contrasts.csv")
    row = ct[(ct.level_a == "L4_pair_interactions") & (ct.level_b == "L0_structure")
             & (ct.target == "A1") & (ct.model == "ridge") & (ct.split == "test")].iloc[0]
    assert row.delta_mae_a_minus_b > 0  # pair descriptors worsen the zero-shot prediction


def test_viscosity_transport_and_temperature():
    s = jload("wp0515/result_summary.json")
    assert s["H506_verdict"] == "NOT_SUPPORTED"
    corr = pd.read_csv(OUT / "wp0515/excess_activation_vs_dielectric_correlation.csv")
    assert corr.pearson.between(-1, 1).all()
    s16 = jload("wp0516/result_summary.json")
    assert s16["same_vs_new_mean_abs_err"]["same_system"] < s16["same_vs_new_mean_abs_err"]["new_system_global"] / 3
    assert s16["n_systems_3T_transfer"] > 50


def test_distribution_shift_calibration_and_states():
    s = jload("wp0518/result_summary.json")
    assert s["shift"]["prior_fail_rate_test"] > s["shift"]["prior_fail_rate_dev"]
    assert s["shift"]["domain_classifier_auc"] > 0.6
    assert s["calibration_criteria_met"] is False
    conf = pd.read_csv(OUT / "wp0518/weighted_conformal.csv")
    assert set(conf.method) >= {"unweighted_split", "domain_weighted", "stratum_mondrian",
                                "worst_doi_cluster_quantile"}
    # weighted/unweighted conformal under-cover nominal 0.9 at least once
    assert conf[conf.nominal == 0.9].coverage_test.min() < 0.7
    s19 = jload("wp0519/result_summary.json")
    assert s19["D5_G6_verdict"] == "PARTIAL"
    assert s19["abstention_criterion_50pct_90hit"] is True
    assert s19["information_sufficient_by_budget"]["1"]["hit_rate"] > 0.9
    st = pd.read_csv(OUT / "wp0519/task_states.csv")
    assert {"INFORMATION_SUFFICIENT", "TARGET_UNREACHABLE", "MODEL_OUT_OF_DOMAIN",
            "ADDITIONAL_MEASUREMENT_REQUIRED"} <= set(st.state)


def test_frozen_predictions_and_validation():
    s = jload("wp0522/result_summary.json")
    assert s["D5_G8_verdict"] == "PASS"
    assert s["D5_G9_verdict"] == "PARTIAL_EXTERNAL_NEW_DOI"
    fz = pd.read_csv(DOCS / "FROZEN_PREDICTIONS.csv")
    assert len(fz) == 10 and fz.pair_key.nunique() >= 4
    assert {"eps_target", "eps_tol", "x_rec", "model_version", "decision_threshold",
            "evidence_grade", "measurement_plan"} <= set(fz.columns)
    val = pd.read_csv(DOCS / "INDEPENDENT_VALIDATION_RESULTS.csv")
    ext = val[val.pool == "external_new_doi"]
    assert len(ext) == 4
    assert ext.hit_both_0pt.mean() == 0.0
    assert ext.hit_both_1pt.mean() == 0.5
    assert ext.eps_meas_at_xrec_1pt.sub(ext.eps_target).abs().mean() < \
        ext.eps_meas_at_xrec_0pt.sub(ext.eps_target).abs().mean()
    assert (val.evidence_grade.astype(str).str.contains("retrospective|external")).all()


def test_xtb_and_md_artifacts():
    man = pd.read_csv(OUT / "wp0510/xtb_job_manifest.csv")
    res = pd.read_csv(OUT / "wp0510/xtb_results.csv")
    assert len(man) == len(res) == 60
    inter = pd.read_csv(OUT / "wp0510/xtb_interaction_results.csv")
    assert {"AA", "AB", "BB"} <= set(inter["dim"])
    md = jload("wp0521/md_feasibility_audit.json")
    assert md["status"] == "BLOCKED_ENVIRONMENT_INCOMPLETE"
    assert md["results_claimed"].startswith("none")


def test_all_wp_directories_have_required_files():
    for i in range(1, 25):
        d = OUT / f"wp{500 + i:04d}"
        for f in ["README.md", "result_summary.json", "evidence.csv", "limitations.md"]:
            assert (d / f).exists(), (d, f)
