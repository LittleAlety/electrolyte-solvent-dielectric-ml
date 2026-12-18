"""OPEN RESEARCH 2.1 WP4: reference conformer vs statistical ensemble contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp4_20261217"


def _json():
    return json.loads((D / "wp4_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp4_outputs_and_shapes():
    for name in ("wp4_state_decomposition.csv", "wp4_molecule_decomposition.csv",
                 "wp4_conformer_weights.csv", "wp4_min_comparison.csv",
                 "wp4_ranking_recheck.csv", "wp4_pair_flips.csv",
                 "wp4_summary.json", "wp4_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp4_state_decomposition.csv")) == 48
    assert len(_rows("wp4_molecule_decomposition.csv")) == 12
    assert len(_rows("wp4_conformer_weights.csv")) == 81
    assert len(_rows("wp4_min_comparison.csv")) == 48
    assert len(_rows("wp4_ranking_recheck.csv")) == 12
    assert len(_rows("wp4_pair_flips.csv")) == 132


def test_wp4_historical_identity_and_residuals():
    s = _json()
    v = s["validation"]
    assert v["max_primary_vs_historical_single_ev"] < 1e-6
    assert v["max_ensemble_vs_historical_ev"] < 1e-6
    assert v["max_C_total_plus_historical_D_ens_ev"] < 1e-6


def test_wp4_reference_vs_statistical():
    s = _json()
    r = s["reference_vs_statistical"]
    assert r["n_reference_dominates"] == 7
    assert r["n_statistical_dominates"] == 5
    assert r["n_historical_D_ens_magnitude_exceeds_statistical"] == 8
    assert 0.20 < r["max_abs_C_reference_D_ev"] < 0.30
    assert r["max_abs_C_statistical_D_ev"] < 0.05
    st = s["state_level"]
    assert st["n_states_with_abs_C_statistical_lt_0.01_ev"] == 31
    assert st["coverage_status_counts"] == {"not_reviewed": 34, "resolved_by_review": 14}
    assert st["pool_limited_counts"] == {"true": 23, "false": 25}


def test_wp4_tmp_mechanism_and_ranking():
    s = _json()
    tmp = s["TMP"]
    assert abs(tmp["states"]["LiM_plus"]["C_reference_kcal"] + 7.655748784) < 1e-6
    assert abs(tmp["states"]["LiM_plus"]["C_statistical_kcal"] + 0.406999) < 1e-6
    m = tmp["molecule"]
    assert abs(m["C_reference_D_ev"] - 0.252936346) < 1e-6
    assert abs(m["C_statistical_D_ev"] + 0.0106984) < 1e-5
    assert abs(m["historical_D_ens_ev"] + 0.242238) < 1e-6
    rk = s["ranking"]
    assert rk["top6"]["primary"] == ["AN", "DEC", "DME", "DMSO", "GBL", "SL"]
    assert rk["top6"]["ensemble"] == ["AN", "DEC", "DME", "DMSO", "GBL", "TMP"]
    assert abs(rk["top6_jaccard"]["primary_vs_ensemble"] - 0.714285714) < 1e-6
    assert rk["flip_primary_to_ensemble"] == 8
    assert rk["flip_min_to_ensemble"] == 3
