"""Contract tests for DESIGN-03 outputs and frozen gate verdicts.

These tests are read-only over the committed Design-03 products under
outputs/design03 and docs/design03.  They do not rerun the Monte-Carlo
simulations (see scripts/design03 for that).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "design03"
DOCS = ROOT / "docs" / "design03"
IN01 = ROOT / "outputs" / "design01"
IN02 = ROOT / "outputs" / "design02"


def jload(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def test_required_docs_exist():
    required = [
        "DESIGN03_MASTER_PLAN.md", "DESIGN03_HYPOTHESIS_REGISTER.md",
        "DESIGN03A_BASELINE_AUDIT.md", "DESIGN03B_INVERSE_ERROR_THEORY.md",
        "DESIGN03C_PHYSICS_SUFFICIENCY.md", "DESIGN03D_MINIMUM_EXPERIMENTS.md",
        "DESIGN03E_NONIDEAL_MECHANISMS.md", "DESIGN03F_MULTIPROPERTY_DESIGN.md",
        "DESIGN03G_BLIND_VALIDATION.md", "DESIGN03H_CROSS_REPO_INTEGRATION.md",
        "DESIGN03_COMPLETION_REPORT.md", "DESIGN03_GATE_STATUS.csv",
        "DESIGN03_DATA_PROVENANCE.md", "DESIGN03_REPRODUCIBILITY.md",
        "DESIGN03_NEGATIVE_RESULTS.md", "DESIGN03_HPC_REGISTER.csv",
        "DESIGN03_THEORY_LIMITATIONS.md", "SHA256SUMS.txt",
    ]
    for f in required:
        assert (DOCS / f).exists(), f


def test_baseline_audit_and_delta_definition():
    a = pd.read_csv(OUT / "task_dependency_audit.csv").iloc[0]
    assert a.n_task_rows == 5211
    assert a.n_unique_task_id == 1737
    assert a.n_base_tasks_budget0 == 1737
    assert a.b0_dup_task_id == 0
    assert a.n_group_xstar == 579
    assert a.n_dois == 21
    assert str(a.task_sha256_16) == "734dbf768780ecf9"

    d = pd.read_csv(OUT / "endpoint_error_definition.csv")
    row = d[np.isclose(d.delta_sigma, 1.0)].iloc[0]
    assert abs(row.mae_if_gaussian - 0.7979) < 1e-3
    assert abs(row.rmse_if_gaussian - 1.0) < 1e-9

    m = pd.read_csv(OUT / "multiseed_reproduction.csv")
    assert len(m) == 5
    assert abs(m.value.mean() - 0.8124) < 0.001
    assert m.value.std(ddof=1) < 0.01


def test_input_hashes_match_frozen_design02_baseline():
    rep = pd.read_csv(OUT / "design02_reproduction.csv")
    assert len(rep) == 5
    for _, r in rep.iterrows():
        p = ROOT / r.file.replace("\\", "/")
        h = hashlib.sha256(p.read_bytes()).hexdigest()[:16]
        assert h == r.sha256_16, r.file


def test_gate_verdicts_preserved():
    g = pd.read_csv(DOCS / "DESIGN03_GATE_STATUS.csv").set_index("gate")
    expected = ["D3-G0", "D3-G1", "D3-G2", "D3-G3", "D3-G4", "D3-G5",
                "D3-G6", "D3-G7", "D3-G8", "D3-G9"]
    assert list(g.index) == expected
    assert g.loc["D3-G0", "status"] == "PASS"
    assert g.loc["D3-G1", "status"] == "PARTIAL"
    assert g.loc["D3-G3", "status"] == "FAIL"
    assert g.loc["D3-G5", "status"] == "FAIL"
    assert g.loc["D3-G7", "status"] == "PASS_RETROSPECTIVE"
    assert g.loc["D3-G8", "status"] == "NOT_ACHIEVED"
    h = pd.read_csv(DOCS / "DESIGN03_HPC_REGISTER.csv")
    assert str(h.job_id.iloc[0]) == "none"


def test_inverse_error_theory_outputs():
    sens = pd.read_csv(OUT / "analytic_sensitivity.csv")
    assert len(sens) == 8685
    assert sorted(sens.rule.unique()) == ["cm", "lichtenecker", "looyenga",
                                         "mole_linear", "vol_linear"]
    assert sens.task_id.nunique() == 1737

    prec = pd.read_csv(OUT / "task_precision_requirements.csv")
    assert len(prec) == 8685
    assert prec.delta_max_property_guarantee.gt(0).all()
    assert prec.property_hit_prob_delta1_normal.between(0, 1).all()
    assert set(prec.dominant_error_source.unique()) <= {"endpoint", "mixing_rule"}

    s = jload("error_propagation_summary.json")
    v = s["validation"]
    assert 0.75 < v["corr_log_mc_vs_analytic_sd_dx"] < 0.95
    assert 0.85 < v["median_ratio_mc_over_analytic"] < 1.15
    assert "composition_recovery_sd_dx" in s["two_reliabilities"]
    assert "property_target_sd_dy" in s["two_reliabilities"]
    tp = s["task_precision_requirements"]
    assert tp["n_rows"] == 8685 and tp["n_tasks"] == 1737
    assert "model misspecification" in tp["note"]


def test_error_propagation_matrix():
    em = pd.read_csv(OUT / "error_propagation_matrix.csv")
    assert len(em) == 1737 * 2 * 10
    piv = em.pivot_table(index=["rule", "error_model"], values="hit_rate", aggfunc="mean")
    for rule in ("lichtenecker", "looyenga"):
        assert 0.45 < piv.loc[(rule, "independent_gaussian"), "hit_rate"] < 0.60
        assert piv.loc[(rule, "craft_residual"), "hit_rate"] < \
            piv.loc[(rule, "independent_gaussian"), "hit_rate"] - 0.1
        assert piv.loc[(rule, "m0_residual"), "hit_rate"] < \
            piv.loc[(rule, "craft_residual"), "hit_rate"] + 0.01


def test_designability_metrics():
    s = jload("designability_summary.json")
    assert s["n_tasks"] == 1737
    assert abs(s["hit_rate"] - 0.5567) < 0.002
    abl = {r["feature_set"]: r["auc"] for r in s["ablation"]}
    assert 0.84 < abl["sensitivity_only"] < 0.87
    assert abl["sensitivity_only"] > abl["all_design_time"] > abl["disagreement_only"]
    assert abl["all_design_time"] > abl["endpoint_contrast_only"] > abl["domain_only"]

    cov = pd.read_csv(OUT / "risk_coverage_curves.csv")
    at50 = cov[np.isclose(cov.coverage, 0.5)].iloc[0]
    assert at50.hit_rate < 0.90
    assert cov.hit_rate.max() < 0.90

    ds = pd.read_csv(OUT / "designability_scores.csv")
    assert len(ds) == 1737
    # positive direction: high |F_x| is associated with failure (AUC > 0.5)
    from sklearn.metrics import roc_auc_score
    assert roc_auc_score(ds.fail.astype(bool), ds.F_x) > 0.8
    assert roc_auc_score(ds.fail.astype(bool), -ds.F_x) < 0.2


def test_minimum_experiments():
    a = pd.read_csv(OUT / "acquisition_strategy_summary.csv")
    key = a.set_index(["budget", "policy_base"]).hit_rate
    assert abs(key[(0, "P0_none")] - 0.5567) < 0.002
    assert key[(1, "P1_equal")] > key[(1, "P5_target")]
    assert key[(3, "P1_equal")] > key[(3, "P5_target")]
    assert key[(3, "P1_equal")] > key[(1, "P1_equal")]
    # random policy seeds averaged (n=8685 rows)
    assert a[(a.budget == 1) & (a.policy_base == "P4_random")].n.iloc[0] == 8685

    b = pd.read_csv(OUT / "minimum_experiment_budget.csv")
    hit = b.set_index(["budget", "stratum"]).hit_rate
    assert hit[(0, "aprotic")] > 0.90
    assert hit[(1, "protic")] > 0.90
    assert hit[(0, "protic")] < 0.55
    assert hit[(3, "water")] < 0.80

    rk = pd.read_csv(OUT / "rk_order_stability.csv")
    assert rk.loo_mae.notna().any()
    assert rk.design_cond.notna().any()
    # RK3 leave-one-out mean across the 12 acquired policies per task at budget 3
    assert abs(rk[rk.budget == 3].loo_mae.mean() - 0.660) < 0.05
    assert 5.0 < rk[rk.budget == 3].design_cond.median() < 10.0


def test_nonideal_mechanisms():
    ic = pd.read_csv(OUT / "interaction_classification.csv").set_index("stratum")
    assert ic.loc["aprotic", "n_groups"] == 49
    assert ic.loc["protic", "n_groups"] == 145
    assert ic.loc["water", "n_groups"] == 11
    assert ic.loc["aprotic", "abs_max_median"] < ic.loc["protic", "abs_max_median"] \
        < ic.loc["water", "abs_max_median"]


def test_joint_multiproperty():
    s = jload("design03f_summary.json")
    assert s["tier_A_rows"] == 49
    assert s["tier_A_systems"] == 7
    assert s["tiers"]["B"] == 0 and s["tiers"]["C"] == 0
    assert s["joint"]["n_tasks"] == 21
    assert s["joint"]["hit_both"] <= s["joint"]["hit_eta"] + 1e-9
    assert s["joint"]["hit_both"] < s["joint"]["hit_eps"]
    assert s["viscosity_models"]["log_linear"] < s["viscosity_models"]["linear_eta"]
    jd = pd.read_csv(OUT / "joint_property_dataset.csv")
    assert len(jd) == 49
    assert (jd.epsilon_meas > 0).all() and (jd.viscosity_Pa_s > 0).all()


def test_blind_validation_is_retrospective():
    s = jload("blind_validation_summary.json")
    assert s["n_tasks"] == 378
    assert s["by_budget"]["1"]["hit_rate"] > s["by_budget"]["0"]["hit_rate"] + 0.3
    assert s["by_budget"]["0"]["interval_coverage"] < 0.5
    assert "retrospective" in s["note"]
    assert len(s["holdout_dois"]) == 4
    assert "10.1021/acs.jced.8b00217" in s["holdout_dois"]
    res = pd.read_csv(OUT / "blind_validation_results.csv")
    assert len(res) == 378
    assert set(res.budget.unique()) == {0, 1}


def test_cross_repo_precheck():
    m = pd.read_csv(OUT / "cross_repo_identity_map.csv")
    assert len(m) == 12
    assert m.inchikey.nunique() == 12
    req = pd.read_csv(OUT / "joint_information_requirements.csv")
    assert req.n_candidates.iloc[0] == 12
    assert req.needs_repoA_stability_evidence.iloc[0] == 12
    # no combined weighted score is produced (per instruction)
    assert "no combined score" in req.note.iloc[0].lower()


def test_bootstrap_summary():
    b = pd.read_csv(OUT / "bootstrap_summary.csv")
    assert len(b) == 16
    assert b.n_clusters.ge(4).all()
    assert b.estimate.between(0, 1).all()
    fx = b[b.metric == "designability|sensitivity_Fx_auc"].iloc[0]
    assert 0.8 < fx.estimate < 0.9
    assert fx.ci_low > 0.5
    risk = b[b.metric == "designability|risk_score_auc"].iloc[0]
    assert 0.5 < risk.estimate < 0.7
    # CI spans 0.5 -> not evidence of better-than-chance risk ranking
    assert risk.ci_low < 0.5 < risk.ci_high
    assert b.metric.str.startswith("blind|").sum() == 2


def test_sha256sums_manifest_is_consistent():
    p = DOCS / "SHA256SUMS.txt"
    lines = [ln for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 60
    for ln in lines:
        h, rel = ln.split("  ", 1)
        assert len(h) == 64 and all(c in "0123456789abcdef" for c in h), ln
        f = ROOT / rel.replace("\\", "/")
        assert f.exists(), rel
        assert hashlib.sha256(f.read_bytes()).hexdigest() == h, rel
