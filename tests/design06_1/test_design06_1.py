"""DESIGN-06.1 regression tests: weights, synthetic A03, direction, inference, decisions."""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import weights as W  # noqa: E402

OUT = ROOT / "outputs/design06_1"
D6 = ROOT / "outputs/design06"
DOC = ROOT / "docs/design06_1"


def test_synthetic_hand_case_and_old_bug():
    d = W.synthetic_counterexample()
    d["w_correct"] = W.weights_correct(d)
    d["w_nested"] = W.weights_nested_groupby(d)
    d["w_old"] = W.weights_old_d06(d)
    assert abs(d.w_correct.sum() - 1.0) < 1e-12
    assert abs(d.w_nested.sum() - 1.0) < 1e-12
    assert abs(d.w_correct - d.w_nested).max() < 1e-12
    assert abs(W.weighted_rmse(d, "w_correct") ** 2 - 5.75) < 1e-12
    assert abs(W.weighted_rmse(d, "w_nested") ** 2 - 5.75) < 1e-12
    assert d.groupby("doi").w_correct.sum().to_dict() == {"DOI_A": 0.5, "DOI_B": 0.5}
    ps = d.groupby(["doi", "pair"]).w_correct.sum().to_dict()
    assert abs(ps[("DOI_A", "A|B")] - 0.25) < 1e-12 and abs(ps[("DOI_A", "A|C")] - 0.25) < 1e-12 and abs(ps[("DOI_B", "B|D")] - 0.5) < 1e-12
    # old bug: not normalized / imbalanced on the synthetic unbalanced case
    assert not np.isclose(d.w_old.sum(), 1.0)
    assert abs(W.weighted_rmse(d, "w_old") ** 2 - 4.8571428571428585) < 1e-9
    assert d.groupby("doi").w_old.sum().to_dict()["DOI_A"] > d.groupby("doi").w_old.sum().to_dict()["DOI_B"]


def test_weight_identities_duplicate_temperature_and_shuffle():
    d = W.synthetic_counterexample()
    sh = d.sample(frac=1.0, random_state=5).reset_index(drop=True)
    ws = W.weights_correct(sh); ws.index = sh.task_id
    w0 = W.weights_correct(d); w0.index = d.task_id
    assert np.allclose(ws.sort_index().to_numpy(), w0.sort_index().to_numpy())
    # duplicate curve at same temperature: primary treats curves equally; T sensitivity separates T groups
    extra = pd.DataFrame([{"doi": "DOI_A", "pair": "A|C", "T": "T3", "curve_id": "extra",
                           "task_id": "extra|0", "true_eps": 10.0, "pred_used": 12.0,
                           "pred_raw": 12.0, "raw_fail": False}])
    dup = pd.concat([d, extra], ignore_index=True)
    wc = W.weights_correct(dup); wt = W.weights_temperature_sensitivity(dup); wn = W.weights_nested_groupby(dup)
    assert abs(wc.sum() - 1.0) < 1e-12 and abs(wt.sum() - 1.0) < 1e-12 and abs(wn.sum() - 1.0) < 1e-12
    assert not np.allclose(wc.to_numpy(), wt.to_numpy())
    # replicated points in one curve keep equal weight per curve
    rep = pd.concat([d, d[d.curve_id == d.curve_id.iloc[0]]], ignore_index=True)
    wr = W.weights_correct(rep)
    assert abs(wr.sum() - 1.0) < 1e-12
    assert abs(wr[rep.curve_id == d.curve_id.iloc[0]].sum() - 0.25) < 1e-12
    # empty / single cluster
    assert W.weights_correct(d.iloc[:0]).sum() == 0.0
    single = d[d.doi == "DOI_A"]
    assert abs(W.weights_correct(single).sum() - 1.0) < 1e-12
    # duplicate task keys must be rejected by explicit merge in audit
    audit_src = (ROOT / "scripts/design06_1/audit.py").read_text(encoding="utf-8")
    assert "validate=\"one_to_one\"" in audit_src and "duplicate task_id" in audit_src


def test_main_weight_and_inference_corrected():
    wc = pd.read_csv(OUT / "weights/main_weight_comparison.csv").set_index("mode")
    assert abs(wc.loc["correct", "sum_w"] - 1.0) < 1e-12
    assert abs(wc.loc["nested", "sum_w"] - 1.0) < 1e-12
    assert abs(wc.loc["correct", "R"] - wc.loc["nested", "R"]) < 1e-12
    assert wc.loc["old", "sum_w"] > 10
    inf = json.loads((OUT / "metrics/main_contrast_corrected.json").read_text(encoding="utf-8"))
    old = inf["old_saved_main_contrast"]
    assert abs(old["relative_reduction"] - (-0.5527291306913709)) < 1e-12
    assert inf["old_reproduced_2000"]["matches_saved_main_contrast"] is True
    assert abs(inf["old_reproduced_2000"]["R"] - old["relative_reduction"]) < 1e-12
    cm = inf["corrected_main_contrast"]
    assert abs(cm["point"]["R"] - (1 - cm["point"]["rmse_new"] / cm["point"]["rmse_base"])) < 1e-12
    assert abs(cm["point"]["D"] - (cm["point"]["rmse_new"] - cm["point"]["rmse_base"])) < 1e-12
    assert cm["point"]["R"] < 0 and cm["point"]["D"] > 0
    assert cm["ciR95"][1] < 0  # corrected conditional CI entirely below zero
    assert cm["n_clusters"] == 36 and cm["nboot"] == 10000
    assert cm["shared_draw_matrix"] is True
    # old CI crossed zero; corrected does not
    assert old["ci95"][0] < 0 < old["ci95"][1]


def test_leaderboard_and_affected_metrics():
    cmp = pd.read_csv(OUT / "metrics/leaderboard_weight_recheck.csv")
    assert cmp.abs_diff.max() < 1e-12
    prop = pd.read_csv(OUT / "propagation_matrix.csv")
    assert "yes" in set(prop.affected) and "no" in set(prop.affected)
    sec = pd.read_csv(OUT / "metrics/secondary_contrasts_corrected.csv")
    assert len(sec) >= 18 and {"R", "D", "tail_R_le_0", "tail_holm_descriptive"} <= set(sec.columns)
    inner_old = pd.read_csv(D6 / "metrics/inner_selected_baseline.csv")[["fold", "chosen_baseline"]]
    inner_new = pd.read_csv(OUT / "metrics/inner_selected_baseline.csv")[["fold", "chosen_baseline"]]
    assert inner_old.equals(inner_new)
    inner = pd.read_csv(OUT / "metrics/M47_vs_inner_selected_baseline_corrected.csv")
    assert inner.R.mean() < 0
    assert abs(inner.R.mean() - (-0.5998)) < 0.01


def test_decision_audit_and_grids():
    dec = json.loads((OUT / "decision/decision_audit.json").read_text(encoding="utf-8"))
    mix = dec["M50_tolerance_mix"]
    assert abs(mix["M50_fixed_b1_reported"] - mix["equal_tol_average"]) < 1e-9
    assert abs(mix["equal_tol_average"] - 0.6571557971014492) < 1e-6
    bytol = {r["tol"]: r for r in mix["M13_b1_by_tol"]}
    assert abs(bytol[1.0]["all_success"] - 0.7364130434782609) < 1e-6
    ca = dec["continuous_audit"]
    assert ca["accepted_but_out_of_range"] == 0
    assert ca["n_not_evaluable"] > 0
    # common grid oracle constant across budgets
    cg = pd.read_csv(OUT / "decision/common_grid_summary.csv")
    for m in ["M09", "M47"]:
        o = cg[cg.model == m].oracle_common_hit
        assert o.nunique() == 1 and abs(o.iloc[0] - 0.779) < 0.01
    # dynamic grid shrinks / oracle falls
    m47 = {int(k): v for k, v in dec["choose_cal"]["oracle_upper_bound_by_budget_M47"].items()}
    assert m47[0]["oracle"] > m47[1]["oracle"] > m47[2]["oracle"] > m47[3]["oracle"]
    m50 = pd.read_csv(OUT / "decision/M50_by_tol.csv")
    t1 = m50[(m50.tol == 1.0)].set_index("policy")
    assert t1.loc["M50_sequential", "cost_per_hit"] > t1.loc["fixed_b1", "cost_per_hit"]
    assert t1.loc["M50_sequential", "all_hit"] > t1.loc["fixed_b1", "all_hit"]


def test_snapshot_phi_reconciliation_and_immutability():
    snap = json.loads((OUT / "snapshot_checks.json").read_text(encoding="utf-8"))["snapshot"]
    rec = snap["legacy_shape_phi_reconciliation"]
    assert abs(rec["b1_RK1_measured_phi"] - 0.3371271450488143) < 1e-6
    assert abs(rec["b1_RK1_ideal_phi"] - 0.33606838716698834) < 1e-6
    assert abs(rec["b3_RK3_measured_phi"] - 0.11511265743094944) < 1e-6
    assert abs(rec["b3_RK3_ideal_phi"] - 0.1151682087089267) < 1e-6
    # original D6 frozen files unchanged vs D6 commit
    r = subprocess.run(["git", "diff", "--quiet", "252127265d6cd6ac5df6bac5f4e78e8e49752a39", "--",
                        "docs/design06", "outputs/design06"], cwd=ROOT, capture_output=True)
    assert r.returncode == 0, "design06 committed files were modified"
    for f in ["ERRATUM.md", "IMPACT_MATRIX.csv", "GATE_REASSESSMENT.csv", "REPRODUCIBILITY.md"]:
        assert (DOC / f).exists()
    lock = json.loads((OUT / "D7_INPUT_LOCK.json").read_text(encoding="utf-8"))
    assert len(lock["files"]) >= 15
