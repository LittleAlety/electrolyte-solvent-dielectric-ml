"""OPEN RESEARCH 2.0 WP2A: electronic-level transfer contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp2a_20261217"


def _json():
    return json.loads((D / "wp2a_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp2a_outputs_and_counts():
    for name in ("descriptor_levels_239.csv", "vertical_levels_28.csv",
                 "legality_level_crosscheck.csv", "geometry_vs_method.csv",
                 "wp2a_summary.json", "wp2a_report.md"):
        assert (D / name).is_file(), name
    s = _json()
    assert len(_rows("descriptor_levels_239.csv")) == 239
    assert len(_rows("vertical_levels_28.csv")) == 28
    assert len(_rows("legality_level_crosscheck.csv")) == 22
    assert len(_rows("geometry_vs_method.csv")) == 239
    assert s["sample_counts"]["parse_errors"] == []
    assert s["sample_counts"]["geometry_match_mismatch_count"] == 0
    assert s["sample_counts"]["geometry_match_max_abs_angstrom"] < 1e-6
    assert len(s["sample_counts"]["gfn2_gap_vs_committed_gap_mismatches"]) == 239


def test_wp2a_verdicts_follow_prereg():
    s = _json()
    h = s["hypotheses"]
    assert h["H2A_1"]["passed"] is True
    assert len(h["H2A_1"]["order_pass"]) == 5
    assert len(h["H2A_1"]["magnitude_pass"]) == 4
    assert h["H2A_2"]["passed"] is True
    assert h["H2A_2"]["exp_ip"]["n"] == 20
    assert h["H2A_2"]["exp_ip"]["mae_orca"] < h["H2A_2"]["exp_ip"]["mae_gfn2"]
    assert h["H2A_2"]["ea"]["sign_agreement"] == 9
    assert h["H2A_2"]["ea"]["gfn2_ea_positive"] == 19
    assert h["H2A_2"]["ea"]["orca_ea_positive"] == 1
    assert h["H2A_3"]["passed"] is False
    assert h["H2A_3"]["actual_n"] == 22
    assert h["H2A_3"]["legal"]["kappa"] == 0.0
    assert h["H2A_3"]["ea_positive"]["agreement"] < 0.5
    assert h["H2A_4"]["passed"] is True
    assert s["descriptive"]["H2A_5_repo_a_S_f_vs_orca_ip"]["n_overlap"] == 18


def test_wp2a_orca_gap_is_reparsed_not_xtb():
    rows = _rows("descriptor_levels_239.csv")
    r = next(x for x in rows if x["name"] == "N-methylaniline")
    # ORCA r2SCAN-3c gap from the committed job.out, not the 3.7492 GFN2 gap
    assert abs(float(r["gap_orca_sp_ev"]) - 4.1484) < 1e-3
    assert abs(float(r["gap_gfn2_ev"]) - 3.8055) < 1e-3
    report = (D / "wp2a_report.md").read_text(encoding="utf-8")
    assert "homo_lumo_gap_ev_v7" in report
    assert "239/239" in report
