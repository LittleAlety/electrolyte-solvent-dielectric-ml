"""OPEN RESEARCH 2.1 WP5: OR-P5 power and confirmation design contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp5_20261217"


def _json():
    return json.loads((D / "wp5_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp5_outputs_and_design_status():
    for name in ("wp5_effect_size.csv", "wp5_bootstrap_stats.csv",
                 "wp5_power_curve.csv", "wp5_sensitivity.csv",
                 "wp5_missingness.csv", "wp5_family_cluster.csv",
                 "wp5_true_r_sensitivity.csv", "wp5_plan_options.csv",
                 "wp5_external_carbonate_candidates.csv",
                 "wp5_summary.json", "wp5_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp5_effect_size.csv")) == 23
    assert len(_rows("wp5_power_curve.csv")) == 8
    assert len(_rows("wp5_plan_options.csv")) == 6
    assert len(_rows("wp5_external_carbonate_candidates.csv")) == 552
    s = _json()
    assert s["status"] == "DESIGN_ONLY_NOT_CONFIRMATORY"
    assert s["n_exploratory"] == 23
    # source OR-P5 document stays EXPLORATORY
    src = (REPO / "outputs/physics_completion/open_research/wp_a5_20261217/orp5_orbital_vs_free.json")
    assert json.loads(src.read_text(encoding="utf-8"))["status"] == "EXPLORATORY_NOT_PREREGISTERED"


def test_wp5_effect_size_and_uncertainty():
    s = _json()
    e = s["effect_size"]
    assert abs(e["pearson"] - 0.38155211595515487) < 1e-9
    assert 0.0 < s["bootstrap_ci"]["pearson"][0] < 0.1
    assert 0.65 < s["bootstrap_ci"]["pearson"][1] < 0.80
    assert 1.25 < e["ratio_of_means"] < 1.45
    # per-molecule ratio instability: negative and > 8
    assert s["ratio_instability"]["per_molecule_ratio_min"] < -5
    assert s["ratio_instability"]["per_molecule_ratio_max"] > 5


def test_wp5_required_sample_sizes_and_plan():
    s = _json()
    rq = s["required_n"]
    assert 50 < rq["E1_two_sided_alpha_0.05_power_0.80"] < 53
    assert 74 < rq["E2_one_sided_rho_lt_0.6_alpha_0.05_power_0.80"] < 79
    assert rq["E4_joint_point_80pct_approx"]["n"] == 80
    assert rq["E4_joint_ci_lower_80pct_approx"]["n"] == 105
    plan = {r["plan"]: r for r in _rows("wp5_plan_options.csv")}
    assert float(plan["diagnostic_12_single"]["power_E2"]) < 0.3
    assert float(plan["full_77_single"]["power_E2"]) > 0.7
    assert int(plan["full_77_single"]["state_conformer_legs"]) == 308
    assert s["cost"]["historical_main_12_ensemble_state_conformer_legs"] == 81
    assert "not_available_in_repo" in s["cost"]["cpu_core_hours"]


def test_wp5_family_and_candidate_gap():
    s = _json()
    assert s["family_dependence"]["n_families"] == 11
    assert s["candidate_pool_198_identity"] == {"neutral": 177, "salt_or_ion_pair": 21}
    assert s["external_new_carbonate_candidates"]["n"] == 552
    assert s["external_new_carbonate_candidates"]["by_source"]["Batt-P30K"] == 549
    assert s["external_new_carbonate_candidates"]["by_source"]["RX-392"] == 3
    text = (D / "wp5_report.md").read_text(encoding="utf-8")
    assert "EXPLORATORY" in text
    assert "52" in text and "77" in text
    assert "碳酸酯" in text
