"""OPEN RESEARCH 2.0 WP4: independent external validation contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp4_20261217"


def _json():
    return json.loads((D / "wp4_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp4_outputs_and_shapes():
    for name in ("wp4_validation_filter_summary.csv",
                 "wp4_batt_homo_ip.csv", "wp4_rx_ip_ox.csv",
                 "wp4_rx_ea_red.csv", "wp4_power_analysis.csv",
                 "wp4_li_candidate_pool.csv", "wp4_summary.json",
                 "wp4_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp4_batt_homo_ip.csv")) == 29417
    assert len(_rows("wp4_rx_ip_ox.csv")) == 380
    assert len(_rows("wp4_rx_ea_red.csv")) == 380
    assert len(_rows("wp4_validation_filter_summary.csv")) == 2
    assert len(_rows("wp4_power_analysis.csv")) == 6
    assert len(_rows("wp4_li_candidate_pool.csv")) == 198


def test_wp4_verdicts_and_numbers():
    s = _json()
    assert s["H4_1"]["passed"] is True
    assert s["H4_1"]["n"] == 29417
    assert 0.98 <= s["H4_1"]["spearman_negHOMO_IP"] < 0.99
    assert s["H4_2"]["passed"] is True
    assert s["H4_2"]["n"] == 380
    assert 0.90 < s["H4_2"]["spearman_IP_oxfree"] < 0.96
    assert s["H4_3"]["passed"] is True
    assert s["H4_3"]["n"] == 380
    assert -0.90 < s["H4_3"]["spearman_EA_redfree"] < -0.85
    assert s["H4_4"]["status"] == "NOT_TESTED_ORP5_LI_FREE_ENERGY"
    assert 51.0 < s["power_analysis"]["n_required_approx"] < 52.5
    assert s["candidate_pool_for_future_li_test"]["n"] == 198


def test_wp4_does_not_freeze_underpowered_confirmatory_sample():
    s = _json()
    assert "No confirmatory selection was frozen" in \
        s["candidate_pool_for_future_li_test"]["note"]
    text = (D / "wp4_report.md").read_text(encoding="utf-8")
    assert "NOT_TESTED" in text
    assert "EXPLORATORY" in text
    assert "51.5" in text
    assert "未冻结" in text
