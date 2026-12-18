"""OPEN RESEARCH 2.0 WP3B: Li+ coordination / same-level test contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp3b_20261217"


def _json():
    return json.loads((D / "wp3b_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp3b_outputs_and_shapes():
    for name in ("li_shift_by_medium.csv", "li_shift_summary_by_medium.csv",
                 "repo_a_cycle_decomposition.csv", "wp3b_summary.json",
                 "wp3b_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("li_shift_by_medium.csv")) == 870
    assert len(_rows("li_shift_summary_by_medium.csv")) == 8
    assert len(_rows("repo_a_cycle_decomposition.csv")) == 23


def test_wp3b_verdicts_and_counts():
    s = _json()
    assert s["samples"]["independent_227"] == 227
    assert s["H3B_1"]["passed"] is True
    g = s["H3B_1"]["gas_independent_227"]
    assert g["n"] == 198
    assert 0.90 <= g["spearman"] < 0.98
    assert 0.0 < g["median_abs_D_orb_minus_D_IP_ev"] < 0.5
    assert g["sign_conflicts"] == 0
    assert s["H3B_2"]["passed"] is True
    assert s["H3B_2"]["media_meeting"] == 4
    assert s["H3B_2"]["by_medium_independent_227"]["water"]["sign_conflicts"] == 11
    assert s["H3B_3"]["passed"] is True
    assert abs(s["H3B_3"]["max_identity_residual_ev"]) < 1e-5
    assert s["H3B_3"]["n_D_coord_positive"] == 22
    assert s["H3B_4"]["status"] == "NOT_TESTED_OR_P5_FREE_ENERGY"


def test_wp3b_keeps_orp5_exploratory_and_non_gibbs_boundary():
    text = (D / "wp3b_report.md").read_text(encoding="utf-8")
    assert "EXPLORATORY" in text
    assert "NOT_TESTED" in text
    assert "不是 Gibbs" in text
    assert "OR-P5" in text
    rows = _rows("repo_a_cycle_decomposition.csv")
    assert max(abs(float(r["identity_residual_ev"])) for r in rows) < 1e-5
    assert sum(1 for r in rows if r["D_coord_positive"] == "1") == 22
