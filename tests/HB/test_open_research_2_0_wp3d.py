"""OPEN RESEARCH 2.0 WP3D: explicit local environment contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp3d_20261217"


def _json():
    return json.loads((D / "wp3d_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp3d_outputs_and_shapes():
    for name in ("repo_a_c2_s_lir.csv", "repo_a_c2_pair_comparison.csv",
                 "repo_b_c1_c2_redox_gas.csv",
                 "repo_b_c1_c2_medium_summary.csv",
                 "step0_coordination_competition.csv", "wp3d_summary.json",
                 "wp3d_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("repo_a_c2_s_lir.csv")) == 4
    assert len(_rows("repo_a_c2_pair_comparison.csv")) == 3
    assert len(_rows("repo_b_c1_c2_redox_gas.csv")) == 821
    assert len(_rows("repo_b_c1_c2_medium_summary.csv")) == 4
    assert len(_rows("step0_coordination_competition.csv")) == 1


def test_wp3d_verdicts_and_key_numbers():
    s = _json()
    for k in ("H3D_1", "H3D_2", "H3D_3", "H3D_4", "H3D_5"):
        assert s[k]["passed"] is True, k
    assert abs(s["H3D_1"]["median_abs_delta_ev"] - 0.214) < 0.01
    assert s["H3D_2"]["robust_flips"] == 1
    assert "DME|DOL" in s["H3D_2"]["flip_pairs"]
    assert abs(s["H3D_3"]["gas"]["median_abs_delta_ip_ev"] - 1.369) < 0.01
    assert abs(s["H3D_3"]["gas"]["median_abs_delta_ea_ev"] - 0.893) < 0.01
    assert s["H3D_3"]["gas"]["spearman_ea_c1_c2"] < 0.95
    assert s["H3D_5"]["n_dme_displaces_M"] == 0
    assert s["H3D_5"]["n_legs_ok"] == 36


def test_wp3d_pair_floor_and_provisional_boundary():
    rows = _rows("repo_a_c2_pair_comparison.csv")
    dol_sl = next(r for r in rows if r["pair"] == "DOL|SL")
    assert dol_sl["sign_flip"] == "1"
    assert dol_sl["robust_flip"] == "0"
    assert abs(float(dol_sl["abs_D_S_LiR_ev"]) - 0.042) < 0.005
    text = (D / "wp3d_report.md").read_text(encoding="utf-8")
    assert "PROVISIONAL" in text
    assert "UNSOLVED" in text
    assert "不是溶剂化自由能" in text
