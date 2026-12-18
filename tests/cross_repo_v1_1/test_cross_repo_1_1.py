"""CROSS-REPO 1.1B tests: panels/prereg, component/CR-H1, decomposition closure, blocks, sentinels, H801, docs SHA."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/cross_repo_v1_1"; OUT = ROOT / "outputs/cross_repo_v1_1"
D8 = ROOT / "docs/design08"; D8O = ROOT / "outputs/design08"
sys.path.insert(0, str(ROOT / "scripts/cross_repo_v1_1")); sys.path.insert(0, str(ROOT / "scripts/design08"))


def test_panels_and_historical_anchors():
    pan = pd.read_csv(DOC / "PANEL_MANIFEST.csv")
    expect = {("eps", "P0_all_legal_neutral"): 210, ("eps", "P1_core17_complete_legal"): 106, ("eps", "P2_w21neutral_complete"): 210,
              ("eps", "P3_legalLi_complete"): 148, ("eps", "P4_legacy_A6_available"): 87,
              ("eta", "P0_all_legal_neutral"): 166, ("eta", "P1_core17_complete_legal"): 114, ("eta", "P2_w21neutral_complete"): 116,
              ("eta", "P3_legalLi_complete"): 92, ("eta", "P4_legacy_A6_available"): 58}
    for (t, p), n in expect.items():
        assert int(pan.query("target==@t and panel==@p")["n"].iloc[0]) == n
    h = pd.read_csv(DOC / "HISTORICAL_REPLAY.csv")
    assert h["match"].all()
    # P1 is not assumed 123; P4 is a subset of P0; P1 and P4 overlap but not nested
    ov = pd.read_csv(DOC / "OVERLAP.csv")
    assert int(ov.query("target=='eps' and panel_a=='P4_legacy_A6_available' and panel_b=='P0_all_legal_neutral'")["intersection"].iloc[0]) == 87
    assert int(ov.query("target=='eps' and panel_a=='P1_core17_complete_legal' and panel_b=='P4_legacy_A6_available'")["intersection"].iloc[0]) == 69
    # pre-reg lock artifacts present
    assert (DOC / "CR_PREREGISTRATION.md").exists()
    fma = pd.read_csv(OUT / "audit/FOLD_MISSING_AUDIT.csv")
    assert fma["n_missing_fold"].sum() == 0 and fma["fillna0_identities"].eq("none").all()


def test_component_structure_and_cr_h1_not_estimable():
    comp = pd.read_csv(OUT / "source/COMPONENT_STRUCTURE.csv")
    p1 = comp.query("target=='eps' and panel=='P1_core17_complete_legal'").iloc[0]
    assert int(p1["n"]) == 106 and int(p1["n_components"]) == 3 and p1["giant_fraction"] > 0.9
    h = json.loads((OUT / "metrics/CR_H1_VERDICT.json").read_text(encoding="utf-8"))
    assert h["status"] == "NOT_ESTIMABLE" and h["panel_P1_n"] == 106
    # no confirmatory primary pass stored
    assert "PASS" not in h["status"].upper().replace("NOT_ESTIMABLE", "")


def test_decomposition_closure_and_training_switch():
    dec = pd.read_csv(DOC / "EFFECT_DECOMPOSITION.csv")
    e = dec.query("target=='eps' and panel=='P0_fixed_OOF'").iloc[0]
    assert int(e.n) == 210 and int(e.n_P4) == 87 and int(e.n_rest) == 123
    assert abs(float(e.closure_residual)) < 1e-10
    assert abs(float(e.delta_P0) - (87 * float(e.delta_P4) + 123 * float(e.delta_rest)) / 210) < 1e-10
    assert float(e.delta_P4) < 0 < float(e.delta_rest)
    sw = dec.query("target=='eps' and panel.str.startswith('fixed_P4_test_train_on_')")
    assert set(sw.panel) == {"fixed_P4_test_train_on_P4_legacy_A6_available", "fixed_P4_test_train_on_P0_all_legal_neutral"}
    d4 = float(sw.query("panel.str.contains('P4_legacy')").delta_P0.iloc[0]); d0 = float(sw.query("panel.str.contains('P0_all')").delta_P0.iloc[0])
    assert d4 < 0 < d0  # training-population switch flips sign
    # eta null
    et = dec.query("target=='eta' and panel=='P0_fixed_OOF'").iloc[0]
    assert abs(float(et.delta_P0)) < 0.05
    # fallback increment strictly zero
    fb = dec.query("target=='eps' and panel=='P0_fallback_to_B0_on_missing_core'").iloc[0]
    assert bool(fb.fallback_increment_nonzero) is False and int(fb.fallback_rows) == 104


def test_source_robustness_and_core_blocks():
    rob = pd.read_csv(DOC / "SOURCE_ROBUSTNESS.csv")
    eps = rob[rob.target == "eps"].set_index("split_group")
    assert eps.loc["primary_source_doi", "ci95_low"] < 0 < eps.loc["primary_source_doi", "ci95_high"]
    assert eps.loc["primary_source_doi", "delta"] != eps.loc["sample", "delta"] if "sample" in eps.index else True
    assert eps.loc["source_quality", "effective_clusters"] < 10  # effective clusters low; descriptive
    blk = pd.read_csv(DOC / "CORE_BLOCK_ABLATION.csv")
    dip = blk.query("target=='eps' and analysis=='add_block_to_B0' and block=='dipole'").iloc[0]
    assert float(dip.delta) < 0 and float(dip.ci95_high) < 0
    full = blk.query("target=='eps' and analysis=='full_core17_vs_B0'").iloc[0]
    assert float(full.delta) < 0 and int(full.n) == 106
    # eta block effects not robustly negative
    eta_full = blk.query("target=='eta' and analysis=='full_core17_vs_B0'").iloc[0]
    assert float(eta_full.delta) > -0.5
    gap = pd.read_csv(OUT / "blocks/GAP_REDUNDANCY.csv")
    assert len(gap) == 3 and gap["max_abs_gap_minus_lumo_minus_homo"].max() < 1e-9
    sens = pd.read_csv(OUT / "metrics/MODEL_SENSITIVITY.csv").set_index("model")
    assert sens.loc["Ridge", "delta"] < 0 and sens.loc["KernelRidge_RBF", "delta"] > 0
    up = pd.read_csv(OUT / "blocks/UPGRADE_VALUE.csv")
    assert up["cost_units"].isna().all()  # actual cost not recorded; no cost-normalized claim


def test_sentinels_v1_1_increment_blocked_and_v1_0_import():
    rc = json.loads((OUT / "IMPORT_RECEIPT_1_1.json").read_text(encoding="utf-8"))
    assert rc["v1_0"]["status"] == "READY_IMPORT_VERIFIED" and rc["v1_0"]["validation_ok"] is True
    assert rc["v1_0"]["release_commit"] == "23149a307be304539b5921cf008c8077bfa94a62"
    assert rc["v1_0"]["manifest_sha256"] == "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
    assert rc["v1_1_increment"]["status"] == "BLOCKED_INPUT" and rc["v1_1_increment"]["found"] is False
    s = pd.read_csv(DOC / "SENTINEL_TESTS.csv").set_index("sentinel_id")
    assert s.loc["S-01", "status"] == "BLOCKED_INPUT" and s.loc["S-11", "status"] == "BLOCKED_INPUT"
    for sid in ["S-03", "S-04", "S-05", "S-06", "S-07", "S-10"]:
        assert s.loc[sid, "status"] == "PASS", sid
    ret = pd.read_csv(DOC / "RETURN_TO_A.csv")
    assert set(ret.issue_id) >= {"RTA-1.1-001"} and ret.query("issue_id=='RTA-1.1-001'").status.iloc[0] == "OPEN_BLOCKING"


def test_h801_and_design08_docs():
    h = json.loads((D8O / "metrics/H801_results.json").read_text(encoding="utf-8"))
    assert h["n_tasks"] == 1104 and h["n_components"] == 36
    assert h["arms"]["primary_tol1"]["H801_primary_met"] is False
    assert h["arms"]["primary_tol1"]["acceptance_global"]["point"] == 0.0
    assert h["arms"]["primary_tol1"]["released_failure_global"]["n_released"] == 0
    th = pd.read_csv(D8O / "metrics/THEORY_CHECKS.csv")
    assert len(th) >= 15 and th["pass"].all()
    # theory constant and CLI demos
    demos = json.loads((D8O / "acquisition/CLI_DEMOS.json").read_text(encoding="utf-8"))
    assert demos["guaranteed_hit"]["decision"] == "RECOMMEND"
    assert demos["ambiguous_two_witnesses"]["math_state"] == "AMBIGUOUS"
    assert demos["assumption_conflict"]["math_state"] == "ASSUMPTION_CONFLICT"
    assert demos["no_budget_no_obs"]["decision"] == "ABSTAIN"
    for f in ["QUESTION_CROSSWALK.csv", "D07_ERRATUM.md", "PREREGISTRATION.md", "THEOREMS_AND_ASSUMPTIONS.md", "DATA_LINEAGE.csv",
              "HYPOTHESIS_REGISTER.csv", "GATE_STATUS.csv", "REQUEST_TO_REPO_A.csv", "EXPERIMENT_PROTOCOL.md", "NEGATIVE_RESULTS.md",
              "REPRODUCIBILITY.md", "DESIGN08_COMPLETION_REPORT.md", "FINAL_REPORT.md", "DESIGN08_RELEASE_MATRIX.csv",
              "EFFECT_DECOMPOSITION.csv", "CORE_BLOCK_ABLATION.csv", "SOURCE_ROBUSTNESS.csv", "SHA256SUMS.txt"]:
        assert (D8 / f).exists(), f
    q = pd.read_csv(D8 / "QUESTION_CROSSWALK.csv")
    assert len(q) == 5 and list(q["question"].str[:2]) == ["Q1", "Q2", "Q3", "Q4", "Q5"]


def test_docs_sha_and_named_final_deliverables():
    for base, doc in [(D8, D8), (DOC, DOC)]:
        sums = doc / "SHA256SUMS.txt"
        assert sums.exists()
        for line in sums.read_text(encoding="utf-8").strip().splitlines():
            h, path = line.split("  ", 1)
            assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == h, path
    for f in ["FINAL_REPORT.md", "EFFECT_DECOMPOSITION.csv", "CORE_BLOCK_ABLATION.csv", "SOURCE_ROBUSTNESS.csv",
              "DESIGN08_RELEASE_MATRIX.csv", "REPRODUCIBILITY.md"]:
        assert (D8 / f).exists(), f
    # final report separates three propositions and includes five-row table
    txt = (D8 / "FINAL_REPORT.md").read_text(encoding="utf-8")
    for s in ["有预测增益", "达到任务精度", "足以保证决定", "Q1", "Q5", "NOT_ESTIMABLE", "H801"]:
        assert s in txt, s
