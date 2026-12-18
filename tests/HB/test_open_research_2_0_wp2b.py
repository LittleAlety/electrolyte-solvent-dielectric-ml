"""OPEN RESEARCH 2.0 WP2B: ranking-stability boundary contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp2b_20261217"


def _json():
    return json.loads((D / "wp2b_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp2b_outputs_and_shapes():
    for name in ("method_ranking_stability.csv", "method_pair_gap_flip_rates.csv",
                 "method_family_b1_stratified.csv", "conformer_ranking.csv",
                 "conformer_ranking_stability.csv", "wp2b_summary.json",
                 "wp2b_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("method_ranking_stability.csv")) == 5
    assert len(_rows("method_pair_gap_flip_rates.csv")) == 20
    assert len(_rows("method_family_b1_stratified.csv")) == 40
    assert len(_rows("conformer_ranking.csv")) == 39
    assert len(_rows("conformer_ranking_stability.csv")) == 2


def test_wp2b_verdicts_and_gap_monotonicity():
    s = _json()
    assert s["H2B_1"]["passed"] is True
    assert s["H2B_1"]["n_quantities_met"] == 5
    for q, v in s["H2B_1"]["per_quantity"].items():
        assert v["monotone_nonincreasing"] is True, q
        assert v["b1_gt_2xb4"] is True, q
        rates = [v["bin_rates"][f"bin{i}"]["flip_rate"] for i in range(1, 5)]
        assert rates[0] > rates[3], q
    bins = _rows("method_pair_gap_flip_rates.csv")
    for q in ("homo", "lumo", "gap", "dipole"):
        n = next(int(r["n_pairs"]) for r in bins if r["quantity"] == q and r["bin"] == "bin1")
        total = sum(int(r["n_pairs"]) for r in bins if r["quantity"] == q)
        assert total == 239 * 238 // 2  # 28,441; pairs are not independent
    assert s["H2B_3"]["passed"] is True
    d = s["H2B_3"]["per_quantity"]["dipole"]
    p = s["H2B_3"]["per_quantity"]["polarizability"]
    assert d["top_k_changed"] is True
    assert 0.90 < d["spearman_point"] < 0.99
    assert p["top_k_changed"] is False
    assert p["spearman_point"] > 0.99


def test_wp2b_conformer_shift_descriptive():
    rows = _rows("conformer_ranking.csv")
    assert all(r["n_conformers"] and int(r["n_conformers"]) >= 2 for r in rows)
    s = _json()
    h4 = s["H2B_4_exploratory"]
    assert h4["dipole"]["spearman_shift_vs_dipole_spread"] > 0.7
    assert h4["dipole"]["spearman_shift_vs_energy_range"] < 0.4


def test_wp2b_report_keeps_limits_visible():
    text = (D / "wp2b_report.md").read_text(encoding="utf-8")
    assert "分子对不作为独立样本" in text
    assert "仅 CORE239 与 B704" in text or "CORE239" in text
    assert "H2B-1" in text and "H2B-3" in text
