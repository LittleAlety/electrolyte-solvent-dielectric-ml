"""OR-P6: three-term decomposition magnitude ratios (pre-registered)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a2_20261217"


def _load():
    return json.loads((D / "orp6_decomposition_ratios.json").read_text(encoding="utf-8"))


def test_orp6_outputs_exist_and_cover_main_12():
    assert (D / "orp6_decomposition_ratios.csv").is_file()
    d = _load()
    assert d["n_main"] == 12
    assert len(d["rows"]) == 12
    assert d["status"] == "PREREGISTERED_CONFIRMATORY"
    # extension 11 is excluded from the three-term verdict
    assert "Extension 11" in d["extension_11_note"]
    assert all(r["molecule"] not in ("SN", "PS", "TEGDME") for r in d["rows"])


def test_orp6_identities_and_verdict_are_self_consistent():
    d = _load()
    c = d["criteria"]
    for r in d["rows"]:
        closure = abs(r["D_coord_ensemble_ev"]
                      - (r["D_electronic_ev"] + r["D_thermal_ev"]
                         + r["C_ens_ensemble_minus_single_ev"]))
        assert closure < 1e-5, r["molecule"]
        # additive convention: C_ens = -D_ens(repo)
        assert abs(r["C_ens_ensemble_minus_single_ev"]
                   + r["D_ens_single_minus_ensemble_ev"]) < 1e-9
    expected = "PASS" if (c["a_closure"]["passed"] and c["b_magnitude"]["passed"]
                          and c["c_ordering"]["passed"]) else "FAIL"
    assert d["verdict"] == expected
    # the pre-registered magnitude criterion fails (D_ens negligible for most)
    assert c["b_magnitude"]["passed"] is False
    assert c["b_magnitude"]["count_both_ge"] == 2
    # but electronic-only ordering is demonstrably not equivalent
    assert c["c_ordering"]["spearman_rho"] < 0.95
    assert c["c_ordering"]["top_k_same"] is False


def test_orp6_csv_matches_json():
    d = _load()
    with (D / "orp6_decomposition_ratios.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 12
    assert [r["molecule"] for r in rows] == [r["molecule"] for r in d["rows"]]
