"""OPEN RESEARCH 2.1 WP7: explicit local environment/method audit contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp7_20261217"


def _json():
    return json.loads((D / "wp7_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp7_outputs_and_shapes():
    for name in ("wp7_explicit_summary.csv", "wp7_method_audit.csv",
                 "wp7_method_pairs.csv", "wp7_c2_layer_summary.csv",
                 "wp7_step0.csv", "wp7_nonadditivity_assessment.csv",
                 "wp7_summary.json", "wp7_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp7_explicit_summary.csv")) == 4
    assert len(_rows("wp7_method_audit.csv")) == 4
    assert len(_rows("wp7_method_pairs.csv")) == 2
    assert len(_rows("wp7_c2_layer_summary.csv")) == 4
    assert len(_rows("wp7_step0.csv")) == 1
    assert len(_rows("wp7_nonadditivity_assessment.csv")) == 6


def test_wp7_decl_and_method_sensitivity():
    s = _json()
    exp = {r["molecule"]: r for r in _rows("wp7_explicit_summary.csv")}
    assert exp["DEC"]["status"] == "MISSING_STATE"
    assert exp["DEC"]["S_LiR_ens_ev"] == ""
    assert abs(float(exp["DME"]["delta_explicit_minus_implicit_ev"]) + 0.213719) < 1e-6
    assert abs(float(exp["DOL"]["delta_explicit_minus_implicit_ev"]) - 0.178207) < 1e-6
    assert abs(float(exp["SL"]["delta_explicit_minus_implicit_ev"]) + 0.707744) < 1e-6
    method = {r["molecule"]: r for r in _rows("wp7_method_audit.csv")}
    assert abs(float(method["DEC"]["h_method_ev"]) - 0.7449) < 1e-4
    assert float(method["DEC"]["D_S4_minus_S2_ev"]) < -1.4
    pairs = {r["leg_pair"]: r for r in _rows("wp7_method_pairs.csv")}
    assert pairs["DEC|SL"]["sign_flip"] == "1"
    assert pairs["DME|DOL"]["sign_flip"] == "0"
    assert "PROVISIONAL" in s["conclusion"]


def test_wp7_repo_b_c2_and_nonadditivity():
    c2 = {r["medium"]: r for r in _rows("wp7_c2_layer_summary.csv")}
    assert abs(float(c2["gas"]["median_abs_delta_ip_ev"]) - 1.3686776) < 1e-6
    assert abs(float(c2["gas"]["median_abs_delta_ea_ev"]) - 0.8934602) < 1e-6
    assert abs(float(c2["gas"]["spearman_ip_c1_c2"]) - 0.9630456) < 1e-6
    step = _rows("wp7_step0.csv")[0]
    assert step["n_dme_displaces_M"] == "0"
    assert step["n_legs_xtb_ok"] == "36"
    nonadd = {r["assessment"]: r for r in _rows("wp7_nonadditivity_assessment.csv")}
    assert nonadd["nonadditive coupling"]["identifiable"] == "no"
    assert nonadd["coordination-number threshold"]["identifiable"] == "no"
    text = (D / "wp7_report.md").read_text(encoding="utf-8")
    assert "MISSING_STATE" in text
    assert "不可识别" in text
    assert "不是 ORCA/Gibbs" in text
