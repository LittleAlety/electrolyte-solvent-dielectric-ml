"""OPEN RESEARCH 2.0 WP3A: dielectric response contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp3a_20261217"


def _json():
    return json.loads((D / "wp3a_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp3a_outputs_and_shapes():
    for name in ("medium_response_per_molecule.csv",
                 "medium_response_model_comparison.csv",
                 "environment_ranking_stability.csv",
                 "li_vs_free_sensitivity.csv", "orbital_vs_ip_response.csv",
                 "wp3a_summary.json", "wp3a_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("medium_response_per_molecule.csv")) == 240 * 3 + 236 * 3
    assert len(_rows("medium_response_model_comparison.csv")) == 6
    assert len(_rows("environment_ranking_stability.csv")) == 6
    assert len(_rows("li_vs_free_sensitivity.csv")) == 3
    assert len(_rows("orbital_vs_ip_response.csv")) == 239


def test_wp3a_verdicts():
    s = _json()
    assert s["n_valid_free"] == 240
    assert s["n_valid_li"] == 236
    assert s["delta_precompute_mismatches"] == 0
    assert s["H3A_1"]["passed"] is True
    assert s["H3A_1"]["n_saturation_better"] == 6
    assert s["H3A_2"]["passed"] is False
    assert s["H3A_3"]["passed"] is False
    assert s["H3A_4"]["passed"] is True
    assert s["H3A_5"]["passed"] is True
    assert abs(s["H3A_5"]["ratio_abs_r_ip_over_r_homo"] - 32.184) < 0.5
    assert s["H3A_5"]["spearman_r_homo_r_ip"] < 0.0


def test_wp3a_free_vs_li_ranking_boundary():
    s = _json()
    rank = s["H3A_3"]["per_state_quantity"]
    for q in ("homo", "lumo", "gap"):
        free = rank[f"free/{q}"]
        li = rank[f"li/{q}"]
        assert free["spearman"] > 0.98, q
        assert free["top_k_changed"] is False, q
        assert li["spearman"] < 0.90, q
        assert li["top_k_changed"] is True, q
    sens = s["H3A_4"]["per_quantity"]
    for q in ("homo", "lumo", "gap"):
        assert sens[q]["median_amplitude_li"] > sens[q]["median_amplitude_free"] * 5, q


def test_wp3a_report_keeps_non_gibbs_boundary():
    text = (D / "wp3a_report.md").read_text(encoding="utf-8")
    assert "不是 Gibbs" in text
    assert "不可互换" in text
    assert "H3A-3 FAIL" in text
    assert "Li 态排名明显改变" in text
