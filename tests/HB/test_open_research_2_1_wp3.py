"""OPEN RESEARCH 2.1 WP3: charge/polarization/Li origin contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp3_20261217"


def _json():
    return json.loads((D / "wp3_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp3_outputs_and_shapes():
    for name in ("wp3_charge_state_responses.csv", "wp3_charge_state_summary.csv",
                 "wp3_charge_state_comparison.csv", "wp3_born_baseline.csv",
                 "wp3_li_descriptors.csv", "wp3_li_correlations.csv",
                 "wp3_li_group_eta2.csv", "wp3_li_models.csv",
                 "wp3_repo_a_descriptors.csv", "wp3_repo_a_correlations.csv",
                 "wp3_summary.json", "wp3_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp3_charge_state_responses.csv")) == 236
    assert len(_rows("wp3_born_baseline.csv")) == 106
    assert len(_rows("wp3_li_descriptors.csv")) == 156
    assert len(_rows("wp3_repo_a_descriptors.csv")) == 23


def test_wp3_charge_state_contrast():
    s = _json()
    cs = s["charge_state"]
    assert cs["n_valid_neutral_donor_li"] == 156
    summ = cs["summary"]
    assert abs(summ["neutral"]["mean_response_eV"] + 0.05781282) < 1e-6
    assert 4.5 < summ["cation_M_plus"]["mean_response_eV"] < 4.65
    assert 3.3 < summ["LiM_plus"]["mean_response_eV"] < 3.45
    comp = cs["cation_vs_li"]
    assert 0.75 < comp["pearson_cation_li"] < 0.76
    assert 0.69 < comp["spearman_cation_li"] < 0.71
    assert 0.74 < comp["median_li_over_cation"] < 0.76
    # interpretation explicitly refuses the Li-specific attribution
    text = cs["interpretation"]
    assert "largely a charged-state effect" in text
    assert "cannot be isolated" in text


def test_wp3_li_descriptors_and_quality():
    s = _json()
    dq = s["data_quality"]
    assert dq["n_charge_rows"] == 236
    assert dq["n_no_donor_li"] == 60
    assert dq["n_negative_li_q"] == 2
    corr = {(r["target"], r["predictor"]): r for r in _rows("wp3_li_correlations.csv")}
    r = corr[("D_orb_gas_ev", "polarizability_au")]
    assert r["n"] == "69"
    assert abs(float(r["spearman"]) + 0.4677383997) < 1e-9
    models = {r["target"]: r for r in _rows("wp3_li_models.csv")}
    assert 0.15 < float(models["D_orb_gas_ev"]["R2"]) < 0.17
    assert 0.27 < float(models["D_orb_gas_ev"]["residual_family_eta2"]) < 0.28


def test_wp3_born_baseline_does_not_support_direct_homo_use():
    s = _json()
    b = s["born"]
    assert b["n"] == 106
    assert abs(b["mean_d_ip_ev"] + 2.2620651966) < 1e-6
    assert abs(b["mean_Born_q1_ev"] + 3.2799948963) < 1e-6
    assert abs(b["ratio_mean_d_ip_over_Born"] - 0.6896550965) < 1e-6
    assert 0.93 < b["spearman_d_ip_Born"] < 0.95
    assert b["mean_cation_resp_ev"] > 0 and b["mean_li_resp_ev"] > 0
    text = (D / "wp3_report.md").read_text(encoding="utf-8")
    assert "不是 HOMO 轨道能位移模型" in text
    assert "带电态" in text
    assert "donor_atoms=0" in text
