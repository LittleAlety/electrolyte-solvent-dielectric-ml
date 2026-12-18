"""WPB5-D6/D7/D8 invariants.

These pin the properties that make the FULL12 result usable evidence.  Each test
corresponds to a way this analysis could quietly become wrong: a faked model
identity, a lost initial-set pairing, a subset pool, an unqueried truth leak, an
unknown cost component cancelled, or the three acceptance layers collapsed into
one boolean.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
VERSIONS = ("knn_v1", "model_v2")


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str((REPO / rel).parent))
    sys.path.insert(0, str(REPO / "scripts" / "production"))
    spec.loader.exec_module(m)
    return m


def _rows(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _candidates(version):
    return _rows(RR / version / "AB_candidate_rounds.csv")


def _endpoints(version):
    return _rows(RR / version / "AB_axis_endpoint.csv")


# --------------------------------------------------------------- D6 basics
def test_both_versions_completed_with_the_same_shape():
    for v in VERSIONS:
        assert len(_endpoints(v)) == 32, v
        assert len(_rows(RR / v / "AB_round_summary.csv")) == 5760, v
        assert len(_candidates(v)) == 69120, v


def test_axes_are_unique_and_cover_the_frozen_grid():
    for v in VERSIONS:
        keys = [(r["task"], r["baseline"], r["executed_model"])
                for r in _endpoints(v)]
        assert len(set(keys)) == 32, v
        assert {k[0] for k in keys} == {"A", "B"}
        assert {k[1] for k in keys} == {"random", "diversity",
                                        "uncertainty", "ranking_aware"}
        assert {k[2] for k in keys} == {"knn_baseline", "ridge_std",
                                        "krr_rbf", "gpr_rbf"}


def test_both_versions_share_the_frozen_initial_label_sets():
    """The initial 4 labels are seed-derived and must be version-independent."""
    def initial(version):
        out = {}
        for r in _candidates(version):
            if r["queried"] == "1" and int(r["n_T"]) == 4:
                key = (r["task"], r["baseline"], r["executed_model"], r["repeat"])
                out.setdefault(key, set()).add(r["candidate"])
        return out
    a, b = initial("knn_v1"), initial("model_v2")
    assert len(a) == len(b) == 640
    assert all(a[k] == b[k] for k in a)


def test_no_unqueried_truth_leak_in_either_version():
    for v in VERSIONS:
        leaks = [r for r in _candidates(v)
                 if r["queried"] != "1" and r["true_ev"].strip()]
        assert not leaks, (v, leaks[:2])


def test_all_predictions_are_finite():
    import math
    for v in VERSIONS:
        bad = 0
        for r in _candidates(v):
            s = r["pred_ev"].strip()
            if s and not math.isfinite(float(s)):
                bad += 1
        assert bad == 0, v


# --------------------------------------------------------------- D6.2 identity
def test_model_v2_identity_table_matches_the_frozen_spec():
    ident = {}
    for r in _candidates("model_v2"):
        ident[(r["baseline"], r["executed_model"])] = r["acquisition_uses_executed_model"]
    for model in ("knn_baseline", "ridge_std", "krr_rbf", "gpr_rbf"):
        assert ident[("random", model)] == "false"
        assert ident[("diversity", model)] == "false"
        want = "false" if model == "knn_baseline" else "true"
        assert ident[("uncertainty", model)] == want, model
        assert ident[("ranking_aware", model)] == want, model


def test_knn_baseline_is_honestly_recorded_as_not_model_driven():
    """A KNN internal proxy must never be reported as the formal model."""
    for r in _candidates("model_v2"):
        if r["executed_model"] == "knn_baseline":
            assert r["acquisition_uses_executed_model"] == "false"


def test_knn_v1_never_consumes_the_executed_model():
    """The documented legacy defect: knn_v1 acquisition is model-independent."""
    for r in _candidates("knn_v1"):
        assert r["acquisition_uses_executed_model"] == "false"


def test_behavioural_proof_that_model_v2_actually_uses_the_model():
    """Replace the predictor with a constant; the query sequence must change.

    This is the check the CSV boolean cannot give: a field can claim `true`
    while nothing reads the model.  Random/diversity must NOT change.
    """
    import numpy as np
    r = _load("replay", "scripts/production/analysis/run_wp5_AB_replay.py")

    def seq(baseline, model, version):
        cand, _ = r.replay_one("A", baseline, 0, model=model, acq_version=version)
        return tuple(sorted((int(x["n_T"]), x["candidate"])
                            for x in cand if x["queried"] == "1"))

    for baseline in ("uncertainty", "ranking_aware"):
        before = seq(baseline, "ridge_std", "model_v2")
        orig = r._FORMAL["ridge_std"]
        try:
            r._FORMAL["ridge_std"] = lambda f, v, l, q: np.zeros(len(q))
            after = seq(baseline, "ridge_std", "model_v2")
        finally:
            r._FORMAL["ridge_std"] = orig
        assert before != after, (
            "%s did not change when the model was replaced -- the model is not "
            "driving the acquisition" % baseline)


def test_random_and_diversity_are_label_free_in_both_versions():
    """Perturbing the model must not move a label-free baseline."""
    import numpy as np
    r = _load("replay2", "scripts/production/analysis/run_wp5_AB_replay.py")

    def seq(baseline, version):
        cand, _ = r.replay_one("A", baseline, 0, model="ridge_std",
                               acq_version=version)
        return tuple(sorted((int(x["n_T"]), x["candidate"])
                            for x in cand if x["queried"] == "1"))

    for baseline in ("random", "diversity"):
        before = seq(baseline, "model_v2")
        orig = r._FORMAL["ridge_std"]
        try:
            r._FORMAL["ridge_std"] = lambda f, v, l, q: np.zeros(len(q))
            after = seq(baseline, "model_v2")
        finally:
            r._FORMAL["ridge_std"] = orig
        assert before == after, baseline


def test_label_free_sequences_are_identical_across_versions():
    """random/diversity must not change when only the acquisition version does."""
    def seq(version):
        out = {}
        for r in _candidates(version):
            if r["queried"] == "1" and r["baseline"] in ("random", "diversity"):
                key = (r["task"], r["baseline"], r["executed_model"], r["repeat"])
                out.setdefault(key, []).append((int(r["n_T"]), r["candidate"]))
        return {k: tuple(sorted(v)) for k, v in out.items()}
    a, b = seq("knn_v1"), seq("model_v2")
    assert len(a) == 320
    assert all(a[k] == b[k] for k in a)


# --------------------------------------------------------------- D7 paired
def test_paired_comparison_covers_every_axis_and_flags_its_own_limits():
    doc = json.loads((RR / "paired_comparison" / "paired_comparison.json")
                     .read_text(encoding="utf-8"))
    assert len(doc["axes"]) == 32
    assert doc["candidate_rows_not_independent"] is True
    assert doc["axes_not_independent"] is True
    assert 12 in doc["excluded_from_verdict"]
    assert doc["focus_band_n_T"] == [4, 5, 6, 7, 8, 9]


def test_paired_verdicts_are_drawn_only_from_the_non_exhausted_band():
    doc = json.loads((RR / "paired_comparison" / "paired_comparison.json")
                     .read_text(encoding="utf-8"))
    for ax in doc["axes"]:
        assert ax["verdict_focus_4_9"] in (
            "model_v2_BETTER", "model_v2_WORSE", "MIXED", "NOT_ESTABLISHED")


def test_query_sequence_metric_detects_order_not_set():
    """Cumulative sequences share their molecule set; only ORDER differs.

    A set-based similarity would return 1.0 for two different orders, which is
    why the metric had to be order-aware.
    """
    m = _load("paired", "scripts/production/analysis/build_wpb5_paired_comparison.py")
    same = m.sequence_divergence(("A", "B", "C"), ("A", "B", "C"))
    diff = m.sequence_divergence(("A", "B", "C"), ("A", "C", "B"))
    assert same["same_order"] is True and same["kendall_tau_b"] == 1.0
    assert diff["same_order"] is False
    assert diff["first_divergence"] == 2
    assert diff["kendall_tau_b"] < 1.0


# --------------------------------------------------------------- D7.1 stop budget
def test_stop_budget_recompute_agrees_with_the_frozen_contract():
    """The duplicate rule must match wp5_replay_contract exactly."""
    doc = json.loads((RR / "task_difficulty" / "stop_budget_recompute.json")
                     .read_text(encoding="utf-8"))
    assert doc["crosscheck_against_frozen"]["ok"] is True
    assert doc["crosscheck_against_frozen"]["problems"] == []


def test_stop_budget_separates_exhaustion_from_efficiency():
    doc = json.loads((RR / "task_difficulty" / "stop_budget_recompute.json")
                     .read_text(encoding="utf-8"))
    assert doc["exhaustion_point"] == 12
    assert "not efficiency evidence" in doc["exhaustion_note"]
    for v, blob in doc["versions"].items():
        sens = blob["sensitivity_min_unqueried"]
        # demanding more remaining candidates can only reduce the count
        vals = [sens[str(k)] for k in (1, 2, 3, 4, 5)]
        assert vals == sorted(vals, reverse=True), (v, vals)


def test_near_exhaustion_pass_is_not_counted_as_efficiency():
    doc = json.loads((RR / "task_difficulty" / "stop_budget_recompute.json")
                     .read_text(encoding="utf-8"))
    for v, blob in doc["versions"].items():
        strict = blob["sensitivity_min_unqueried"]["3"]
        loose = blob["sensitivity_min_unqueried"]["1"]
        assert strict <= loose, v


# --------------------------------------------------------------- D7.3 difficulty
def test_task_b_difficulty_reports_all_six_hypotheses():
    doc = json.loads((RR / "task_difficulty" / "task_b_difficulty.json")
                     .read_text(encoding="utf-8"))
    for key in ("H1_label_learnability", "H2_error_signal_ratio",
                "H3_family_dependence", "H4_acquisition_proxy",
                "H5_pool_size_limit", "H5b_exhaustive_initial_sets",
                "H6_decision_target"):
        assert key in doc, key


def test_h2_does_not_use_model_residuals_as_physical_uncertainty():
    doc = json.loads((RR / "task_difficulty" / "task_b_difficulty.json")
                     .read_text(encoding="utf-8"))
    bases = doc["H2_error_signal_ratio"]["independent_bases_used"]
    assert "residual" in bases["NOT_used"].lower()
    assert "covariance" in doc["H2_error_signal_ratio"]["covariance_warning"].lower()


def test_h6_reports_the_contract_question_instead_of_switching_targets():
    doc = json.loads((RR / "task_difficulty" / "task_b_difficulty.json")
                     .read_text(encoding="utf-8"))
    h6 = doc["H6_decision_target"]
    assert "D_coord" in h6["contract_finding"]["frozen_metric"]
    assert h6["contract_finding"]["conflict"]
    # the two rankings are genuinely different, so this matters
    assert h6["kendall_tau_b"]["D_coord_vs_S_Li"] is not None


# --------------------------------------------------------------- D7.4 cost
def test_cost_identifiability_cancels_shared_prerequisite():
    doc = json.loads((RR / "cost_identifiability" / "cost_identifiability.json")
                     .read_text(encoding="utf-8"))
    case = next(c for c in doc["cases"] if "shared prerequisite cancels" in c["label"])
    cls = case["classification"]
    assert cls["verdict"] == "EXACT_COST_DIFFERENCE"
    # the prerequisite components must have been cancelled, not charged twice
    assert any(k.startswith("TASK_B|PREREQ") for k in cls["cancelled_components"])


def test_unknown_cost_component_is_never_cancelled():
    doc = json.loads((RR / "cost_identifiability" / "cost_identifiability.json")
                     .read_text(encoding="utf-8"))
    case = next(c for c in doc["cases"] if "DEC queried on one side" in c["label"])
    cls = case["classification"]
    assert cls["verdict"] == "UNKNOWN_COST_DIFFERENCE"
    residual = cls["residual_components"]
    assert any("DEC" in k for k in residual), residual


def test_identical_query_sets_yield_an_exact_zero_difference():
    doc = json.loads((RR / "cost_identifiability" / "cost_identifiability.json")
                     .read_text(encoding="utf-8"))
    case = next(c for c in doc["cases"] if "identical query set" in c["label"])
    cls = case["classification"]
    assert cls["verdict"] == "EXACT_COST_DIFFERENCE"
    assert cls["residual_components"] == {}
    assert cls["exact_partial_sum_core_hours"] == 0.0


def test_cost_gate_stays_not_assessable_while_dec_is_incomplete():
    doc = json.loads((RR / "final_acceptance" / "final_acceptance.json")
                     .read_text(encoding="utf-8"))
    g3 = doc["G3_cost_effectiveness"]
    assert g3["complete_absolute_cost"] == "NOT_ASSESSABLE"
    assert g3["full_certification"] == "NOT_CERTIFIED"
    assert "DEC" in g3["reason"]


# --------------------------------------------------------------- D8 layers
def test_three_layers_are_reported_separately():
    doc = json.loads((RR / "final_acceptance" / "final_acceptance.json")
                     .read_text(encoding="utf-8"))
    assert doc["layers_are_independent"] is True
    for key in ("G1_experiment_completeness", "G2_scientific_performance",
                "G3_cost_effectiveness"):
        assert key in doc
    # a passing G1 must not force G3 to pass
    assert doc["G1_experiment_completeness"]["passed"] is True
    assert doc["G3_cost_effectiveness"]["full_certification"] != "PASS"


def test_experiment_completeness_does_not_imply_scientific_advantage():
    doc = json.loads((RR / "final_acceptance" / "final_acceptance.json")
                     .read_text(encoding="utf-8"))
    triggers = doc["triggers"]
    assert triggers["wp5_full_target_pool_evaluated"] is True
    assert "NOT that active learning beat random" in \
        triggers["wp5_full_target_pool_evaluated_means"]


def test_g2_allows_a_negative_result():
    doc = json.loads((RR / "final_acceptance" / "final_acceptance.json")
                     .read_text(encoding="utf-8"))
    verdicts = {t: v["verdict"]
                for t, v in doc["G2_scientific_performance"]["by_task"].items()}
    allowed = {"SUPPORTED_WITHIN_POOL", "MIXED",
               "NO_DEMONSTRATED_ADVANTAGE", "NOT_ESTABLISHED"}
    assert set(verdicts.values()) <= allowed


# --------------------------------------------------------------- regressions
def test_d5_outputs_are_unchanged_by_d6():
    """D6 must not have rewritten the D5 tables."""
    m = _load("pool", "scripts/production/analysis/build_wp5_target_pool.py")
    manifest = json.loads((RR / "WPB5_FULL12_RUN_MANIFEST.json")
                          .read_text(encoding="utf-8"))
    for v in VERSIONS:
        entry = manifest["F_outputs"][v]
        assert entry["status"] == "complete", v
        for name, info in entry["outputs"].items():
            p = RR / info["path"]
            assert p.is_file(), (v, name)
            assert m._sha256(p) == info["sha256"], (v, name)


def test_historical_blind_replay_is_untouched():
    import subprocess
    r = subprocess.run(
        ["git", "log", "--oneline", "0b28886..HEAD", "--",
         "outputs/physics_completion/active_learning/blind_replay",
         "outputs/physics_completion/active_learning/blind_replay_model_v2",
         "outputs/physics_completion/active_learning/wp5_v3"],
        cwd=REPO, capture_output=True, text=True)
    assert r.returncode == 0
    assert r.stdout.strip() == "", r.stdout


def test_a_duplicate_axis_would_be_rejected():
    """Guard the 32-unique-axis rule with a negative case."""
    eps = _endpoints("model_v2")
    keys = [(r["task"], r["baseline"], r["executed_model"]) for r in eps]
    assert len(keys) == len(set(keys))
    # simulating the failure: a duplicated axis makes the counts disagree
    dup = keys + [keys[0]]
    assert len(dup) != len(set(dup))


def test_deleting_one_repeat_would_break_the_grid():
    rows = _rows(RR / "model_v2" / "AB_round_summary.csv")
    grid = set()
    for r in rows:
        grid.add((r["task"], r["baseline"], r["executed_model"],
                  int(r["repeat"]), int(r["n_T"])))
    assert len(grid) == 32 * 20 * 9
    # removing one repeat leaves a detectable hole
    pruned = {g for g in grid if g[3] != 0}
    assert len(pruned) == 32 * 19 * 9
    assert pruned != grid
