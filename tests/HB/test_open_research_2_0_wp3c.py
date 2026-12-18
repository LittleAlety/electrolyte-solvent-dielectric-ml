"""OPEN RESEARCH 2.0 WP3C: OR-P6 66-pair mechanism contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp3c_20261217"


def _json():
    return json.loads((D / "wp3c_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp3c_outputs_and_shapes():
    for name in ("state_ensemble_accounting.csv", "molecule_ens_summary.csv",
                 "pair_transitions_66.csv", "ranking_summary.csv",
                 "wp3c_summary.json", "wp3c_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("state_ensemble_accounting.csv")) == 12 * 4
    assert len(_rows("molecule_ens_summary.csv")) == 12
    assert len(_rows("pair_transitions_66.csv")) == 66
    assert len(_rows("ranking_summary.csv")) == 3


def test_wp3c_verdicts_and_identity():
    s = _json()
    assert s["orp6_verdict_preserved"] == "FAIL"
    assert s["identity"]["S_to_E_flip_identity_mismatches"] == 0
    assert abs(s["identity"]["max_identity_residual_ev"]) < 1e-4
    assert s["H3C_1"]["passed"] is True
    assert s["H3C_1"]["flip_E_to_S"] == 6
    assert s["H3C_2"]["passed"] is True
    assert s["H3C_2"]["flip_S_to_Ens"] == 8
    assert s["H3C_3"]["passed"] is True
    assert s["H3C_3"]["li_dominant"] == 9
    assert s["H3C_3"]["dominant_state_counts"]["LiM_plus"] == 3
    assert s["H3C_3"]["dominant_state_counts"]["LiM_2plus"] == 6


def test_wp3c_ranking_and_tmp_sl():
    s = _json()
    r = s["ranking"]
    assert abs(r["E_to_S"]["spearman"] - 0.951) < 0.01
    assert abs(r["S_to_Ens"]["spearman"] - 0.839) < 0.01
    assert r["S_to_Ens"]["top6_changed"] is True
    assert r["E_to_S"]["top6_changed"] is False
    pair = s["focus_pair_TMP_SL"][0]
    assert pair["flip_S_to_Ens"] == 1
    assert pair["flip_E_to_S"] == 0
    assert abs(pair["ratio_delta_ens_over_margin_single"] - 1.447) < 0.01
    tmp_li1 = next(r for r in _rows("state_ensemble_accounting.csv")
                   if r["molecule"] == "TMP" and r["state"] == "LiM_plus")
    assert abs(float(tmp_li1["delta_primary_minus_ens_kcal"]) - 8.063) < 0.01
    assert abs(float(tmp_li1["offset_primary_minus_min_kcal"]) - 7.656) < 0.01


def test_wp3c_report_keeps_negative_result_and_no_prediction_claim():
    text = (D / "wp3c_report.md").read_text(encoding="utf-8")
    assert "OR-P6 总判定保持 FAIL" in text
    assert "不是独立预测理论" in text or "不构成预测理论" in text
    assert "TMP" in text and "SL" in text
