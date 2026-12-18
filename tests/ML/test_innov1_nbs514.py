"""Contract tests for the INNOVATION-1 NBS514 benchmark and M0 external check."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs" / "innovation" / "innov1"


def load(name):
    return json.loads((INN1 / name).read_text(encoding="utf-8"))


def test_benchmark_has_73_new_static_molecules():
    s = load("nbs514_independent_benchmark_v1.json")
    assert s["nbs514_structure_candidates_total"] == 215
    assert s["n_core_overlap"] == 121
    assert s["n_new_benchmark_molecules"] == 73
    assert s["benchmark_T_K_range"] == [293.15, 303.15]


def test_consistency_vs_core_is_near_identical():
    s = load("nbs514_independent_benchmark_v1.json")
    c = s["consistency_vs_core"]
    assert c["n_matched_T_within_5K"] >= 100
    assert c["pearson_r"] > 0.999
    assert c["median_abs_diff"] == 0.0


def test_m0_external_check_beats_mean_baseline_with_domain_failures():
    s = load("structure_model_on_nbs514.json")
    assert s["n_test"] == 73
    assert s["MAE"] < s["baseline_train_mean_MAE"]
    # the nitro/halogen chemistry extrapolation produces catastrophic errors
    assert s["worst_10_by_abs_err"][0]["abs_err"] > 50


def test_report_exists():
    assert (INN1 / "INNOV1_NBS514_BENCHMARK_20261216.md").exists()
