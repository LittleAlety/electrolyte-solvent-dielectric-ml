"""OPEN RESEARCH 2.1 WP2: static vs differential response transfer contract."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs/physics_completion/open_research_2_1/wp2_20261217"


def _json():
    return json.loads((D / "wp2_summary.json").read_text(encoding="utf-8"))


def _rows(name):
    with (D / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp2_outputs_and_shapes():
    for name in ("wp2_pair_summary.csv", "wp2_molecule_responses.csv",
                 "wp2_static_fits.csv", "wp2_family_eta2.csv",
                 "wp2_environment_coefficients.csv",
                 "wp2_residual_correlations.csv", "wp2_method_static.csv",
                 "wp2_summary.json", "wp2_report.md"):
        assert (D / name).is_file(), name
    assert len(_rows("wp2_pair_summary.csv")) == 3
    assert len(_rows("wp2_molecule_responses.csv")) == 241 + 242 + 216
    assert len(_rows("wp2_static_fits.csv")) == 6
    assert len(_rows("wp2_family_eta2.csv")) == 12
    assert len(_rows("wp2_environment_coefficients.csv")) == 12
    assert len(_rows("wp2_method_static.csv")) == 5


def test_wp2_pair_a_counterexample_and_c_control():
    pairs = {r["pair_id"]: r for r in _rows("wp2_pair_summary.csv")}
    a = pairs["A_free_HOMO_IP"]
    assert abs(float(a["rho_static_pearson"]) + 0.98059561666) < 1e-9
    assert abs(float(a["rho_response_pearson"]) + 0.3701816268) < 1e-9
    assert abs(float(a["snr_signed"]) + 0.6423530599) < 1e-9
    assert abs(float(a["residual_response_corr_rdelta"]) - 0.2572764749) < 1e-9
    # algebraic identity check
    pred = float(a["rho_response_pred_from_snr_rdelta"])
    obs = float(a["rho_response_pearson"])
    assert abs(pred - obs) < 1e-9
    c = pairs["C_Li_Dorb_DIP"]
    assert float(c["rho_static_pearson"]) > 0.94
    assert float(c["rho_response_pearson"]) > 0.92
    b = pairs["B_free_LUMO_gap"]
    assert 0.80 < float(b["rho_static_pearson"]) < 0.82
    assert 0.39 < float(b["rho_response_pearson"]) < 0.42


def test_wp2_residual_and_environment_results():
    res = _rows("wp2_residual_correlations.csv")
    def find(pid, rtype, mi, mj):
        for r in res:
            if (r["pair_id"], r["residual_type"], r["medium_i"], r["medium_j"]) == (pid, rtype, mi, mj):
                return r
        raise AssertionError((pid, rtype, mi, mj))
    r = find("A_free_HOMO_IP", "delta_m", "gas", "water")
    assert abs(float(r["pearson"]) - 0.7700762946) < 1e-9
    r2 = find("A_free_HOMO_IP", "ddelta_gas_ref", "thf", "water")
    assert abs(float(r2["pearson"]) - 0.9689740906) < 1e-9
    env = {r["medium"]: r for r in _rows("wp2_environment_coefficients.csv")
           if r["pair_id"] == "A_free_HOMO_IP"}
    assert abs(float(env["gas"]["a_m"]) + 1.0456655158) < 1e-9
    assert abs(float(env["water"]["a_m"]) + 1.0070539239) < 1e-9
    assert abs(float(env["gas"]["b_m"]) - 2.477546696) < 1e-9
    assert abs(float(env["water"]["b_m"]) - 0.594907919) < 1e-9


def test_wp2_method_boundary_and_honest_status():
    method = {r["quantity"]: r for r in _rows("wp2_method_static.csv")}
    assert abs(float(method["HOMO"]["pearson"]) - 0.8644743092) < 1e-9
    assert float(method["HOMO"]["mean_abs_diff"]) > 4.0
    s = _json()
    assert s["schema"] == "open_research_2_1.wp2.transfer_theory/v1"
    assert "algebraic identity" in " ".join(s["notes"])
    text = (D / "wp2_report.md").read_text(encoding="utf-8")
    assert "静态高度相关" in text
    assert "代数恒等式" in text
    assert "统一" in text
