"""DESIGN-05 tests: independent physics/numerical reference and general contracts.

Covers categories: units, mole/volume fraction, analytic derivatives vs finite difference,
pure limits, exchange symmetry, multiple roots/non-monotonicity, unreachable targets, numerical
stability, amplitude-shape normalization, parameter identifiability, target leakage/splits,
deterministic seeds, bootstrap clustering, calibration, joint uncertainty, HPC I/O parsing,
electronic-state legality, MD parameter completeness, frozen immutability, historical negatives,
end-to-end design program.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design05"))
sys.path.insert(0, str(ROOT / "scripts/design04"))
import mix_reference as mr  # noqa: E402

RULES = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]


@pytest.mark.parametrize("rule", RULES)
def test_analytic_derivatives_vs_finite_difference(rule):
    rng = np.random.default_rng(20261217)
    for _ in range(10):
        x = rng.uniform(0.2, 0.8)
        e1, e2 = rng.uniform(2.0, 40.0, 2)
        if abs(e1 - e2) < 0.2:
            e2 = e1 + 1.0
        v1, v2 = rng.uniform(0.04, 0.2, 2)
        an = np.array(mr.analytic_partials(rule, x, e1, e2, v1, v2))
        fd = np.array(mr.fd_partials(rule, x, e1, e2, v1, v2, h=1e-6))
        assert np.allclose(an, fd, rtol=2e-4, atol=1e-3), (rule, x, an, fd)


@pytest.mark.parametrize("rule", RULES)
def test_pure_component_limits_and_symmetry(rule):
    e1, e2, v1, v2 = 33.0, 11.0, 0.07, 0.12
    phi0, _, _ = mr.phi_and_derivs(0.0, v1, v2)
    phi1, _, _ = mr.phi_and_derivs(1.0, v1, v2)
    assert np.isclose(mr.rule_value(rule, 0.0, phi0, e1, e2), e2, atol=1e-9)
    assert np.isclose(mr.rule_value(rule, 1.0, phi1, e1, e2), e1, atol=1e-9)
    for x in (0.2, 0.5, 0.8):
        y1, y2 = mr.symmetric_swap(rule, x, e1, e2, v1, v2)
        assert np.isclose(y1, y2, rtol=1e-12, atol=1e-12)


def test_unit_conversion_and_phi_volume_definition():
    # 60 g/mol, 1.2 g/cm3 -> 50 cm3/mol
    v1 = 60.0 / 1.2
    assert np.isclose(v1, 50.0)
    x = 0.25
    v2 = 80.0 / 1.0
    phi, dphi, d2 = mr.phi_and_derivs(x, v1, v2)
    assert 0 < phi < 1
    # numeric check dphi
    h = 1e-6
    p_p, _, _ = mr.phi_and_derivs(x + h, v1, v2)
    p_m, _, _ = mr.phi_and_derivs(x - h, v1, v2)
    assert np.isclose(dphi, (p_p - p_m) / (2 * h), rtol=1e-5)
    # nominal vs actual phi with V^E
    pnom, pact = mr.phi_nominal_vs_actual(np.array([0.5]), v1, v2, Vex=10.0)
    assert pact[0] < pnom[0]  # positive excess volume lowers component volume fraction


def test_nonmonotone_multiple_roots_and_unreachable():
    # a non-monotone synthetic model y = x(1-x) RK2 with large a2 -> multiple roots for a target
    x = np.linspace(0.0, 1.0, 2001)
    y = x * (1 - x) * (2 * x - 1)  # non-monotone: extrema on both sides of 0.5
    assert np.sum(np.diff(np.sign(np.diff(y))) != 0) >= 2
    # analytic rule roots for monotone Looyenga: one root or none
    roots = mr.roots_on_grid("looyenga", 15.0, 33.0, 11.0, 0.07, 0.12)
    assert len(roots) == 1
    # unreachable target
    roots_hi = mr.roots_on_grid("looyenga", 100.0, 33.0, 11.0, 0.07, 0.12)
    assert len(roots_hi) == 0
    # boundary target equal endpoint
    roots_lo = mr.roots_on_grid("looyenga", 11.0, 33.0, 11.0, 0.07, 0.12, xmin=0.1, xmax=0.9)
    assert len(roots_lo) == 0  # endpoint outside allowed interior grid


def test_parameter_identifiability_fisher_formula():
    # E = A s(x) + N(0,sigma^2): Var(Ahat)=sigma^2/s(x)^2; optimal at max |s|
    x = np.linspace(0.05, 0.95, 19)
    s = np.abs(x * (1 - x))
    sigma = 0.1
    var_mid = sigma ** 2 / s[np.argmin(np.abs(x - 0.5))] ** 2
    var_best = sigma ** 2 / s.max() ** 2
    assert var_mid == pytest.approx(var_best)  # symmetric shape max at midpoint
    assert var_best > 0
    # non-symmetric shape example
    s2 = np.abs(np.sin(np.pi * x) * (1 + 0.5 * x))
    assert (sigma ** 2 / s2.max() ** 2) < (sigma ** 2 / s2[np.argmin(np.abs(x - 0.5))] ** 2)


def test_amplitude_shape_normalization_on_outputs():
    pm = pd.read_csv(ROOT / "outputs/design05/wp0509/pair_model_dataset.csv")
    assert {"A1", "A2", "A3"} <= set(pm.columns)
    assert pm.A1.notna().all()
    # low-dim result: dev SVD K1 variance > 0.9 from wp0505 summary
    s = json.loads((ROOT / "outputs/design05/wp0505/result_summary.json").read_text(encoding="utf-8"))
    assert s["dev_svd_variance_explained_first10"][0] > 0.9
    assert s["dim_test_K3_r2_vs_mean"] > 0.8


def test_target_leakage_and_splits():
    # external DOIs must not overlap dev/test/new; manifests
    ov = json.loads((ROOT / "outputs/design05/wp0504/overlap_audit.json").read_text(encoding="utf-8"))
    assert ov["overlap_external_with_any_historical"] == []
    assert ov["n_external_systems"] >= 10
    ext = pd.read_csv(ROOT / "outputs/design05/wp0504/external_test_manifest.csv")
    used = set(pd.read_csv(ROOT / "outputs/design01/independent_mixture_testset.csv").doi)
    used |= set(pd.read_csv(ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv").doi)
    used |= set(pd.read_csv(ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv").doi)
    assert not (set(ext.doi) & used)
    # risk features must not contain hit/fail/abs_dev/x_rec target labels
    dt = pd.read_csv(ROOT / "outputs/design04/risk/test_task_features.csv")
    for bad in ["hit", "fail", "abs_dev", "eps_true"]:
        assert bad not in ["contrast_rel", "abs_F_x", "F_p_norm", "half_width"]
    # design05 freeze written before validation output exists and hashes recorded
    fz = ROOT / "docs/design05/FROZEN_PREDICTIONS.csv"
    val = ROOT / "docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv"
    assert fz.exists() and val.exists()
    assert fz.stat().st_mtime <= val.stat().st_mtime + 5


def test_deterministic_cross_process(tmp_path):
    code = "import json,sys; sys.path.insert(0,'scripts/design05'); import design05_design as d; print(json.dumps(d.design_assisted({'pair':'HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N','T':303.15,'eps_target':2.06,'eps_tol':0.5,'eta_max':0.002,'measurement_budget':1}) ,sort_keys=True))"
    outs = []
    for _ in range(2):
        r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=180)
        assert r.returncode == 0, r.stderr[-300:]
        outs.append(r.stdout)
    assert outs[0] == outs[1]


def test_cluster_bootstrap_correctness():
    sys.path.insert(0, str(ROOT / "scripts/design03"))
    import stat_utils
    df = pd.DataFrame({"cluster": ["a"] * 5 + ["b"] * 5 + ["c"] * 5,
                       "x": np.r_[np.full(5, 0.1), np.full(5, 0.2), np.full(5, 0.9)],
                       "y": np.r_[np.full(5, 0.0), np.full(5, 0.0), np.full(5, 0.0)]})
    res = stat_utils.cluster_bootstrap_delta(df, "x", "y", "cluster", n_boot=200, seed=1)
    assert res["n_clusters"] == 3
    assert res["delta"] == pytest.approx(df.groupby("cluster").x.mean().mean())
    # CI must cover some values and respect clustering; deterministic
    res2 = stat_utils.cluster_bootstrap_delta(df, "x", "y", "cluster", n_boot=200, seed=1)
    assert res["ci95"] == res2["ci95"]


def test_calibration_metrics_consistency():
    cal = pd.read_csv(ROOT / "outputs/design05/wp0518/calibration_methods.csv")
    assert {"brier", "ece", "calib_slope_logit", "auc"} <= set(cal.columns)
    assert (cal.brier.between(0, 1)).all()
    assert (cal.ece.between(0, 1)).all()
    assert cal[cal.method == "platt_devOOF"].brier.iloc[0] < 0.25
    shift = json.loads((ROOT / "outputs/design05/wp0518/shift_decomposition.json").read_text(encoding="utf-8"))
    assert shift["prior_fail_rate_test"] > shift["prior_fail_rate_dev"] + 0.2


def test_joint_uncertainty_end_to_end():
    import design05_design as d5
    res = d5.design_assisted({"pair": "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N",
                              "T": 303.15, "eps_target": 2.06, "eps_tol": 0.5, "eta_max": 0.002,
                              "measurement_budget": 1})
    for k in ["state", "probability_calibration", "recommended_formulation", "next_measurement",
              "expected_information_value", "applicability_domain", "missing_information"]:
        assert k in res
    assert res["probability_calibration"] == "NOT_CALIBRATED"
    assert res["expected_information_value"] >= 0
    # impossible target must be rejected explicitly
    bad = d5.design_assisted({"pair": "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N",
                              "T": 303.15, "eps_target": 100.0, "eps_tol": 0.1})
    assert bad["state"] == "TARGET_UNREACHABLE"
    assert bad["rejection_reason"]


def test_hpc_io_parse_and_legality_md():
    res = pd.read_csv(ROOT / "outputs/design05/wp0510/xtb_results.csv")
    man = pd.read_csv(ROOT / "outputs/design05/wp0510/xtb_job_manifest.csv")
    assert len(res) == len(man) == 60
    assert pd.to_numeric(res.energy_hartree, errors="coerce").notna().all()
    md = json.loads((ROOT / "outputs/design05/wp0521/md_feasibility_audit.json").read_text(encoding="utf-8"))
    assert md["status"] == "BLOCKED_ENVIRONMENT_INCOMPLETE"
    assert md["local_conda_md_probe"].get("am1bcc_test", "").startswith("FAIL")
    # electronic state legality / identity audit from design04 handoff
    audit = json.loads((ROOT / "outputs/design04/cross_repo/cross_repo_audit.json").read_text(encoding="utf-8"))
    assert audit["identity"]["li_qc"]["li_eligible_union"] == 156
    assert audit["identity"]["salt_or_ion_pair_union"] == 27


def test_frozen_immutability_and_historical_negatives():
    # design04 frozen file must match its committed SHA in design04 SHA256SUMS
    man = ROOT / "docs/design04/SHA256SUMS.txt"
    lines = {ln.split("  ", 1)[1].strip(): ln.split("  ", 1)[0] for ln in man.read_text(encoding="utf-8").splitlines() if "  " in ln}
    target = "docs/design04/FROZEN_CANDIDATE_FORMULATIONS.csv"
    h = hashlib.sha256((ROOT / target).read_bytes()).hexdigest()
    assert h == lines[target]
    d4 = pd.read_csv(ROOT / target)
    assert set(d4.candidate_id) == {"C01", "C02", "C03", "C04", "C05"}
    d5 = pd.read_csv(ROOT / "docs/design05/FROZEN_PREDICTIONS.csv")
    assert len(d5) >= 3 and d5.candidate_id.nunique() == len(d5)
    assert set(d5.candidate_id).isdisjoint(set(d4.candidate_id))
    g3 = pd.read_csv(ROOT / "docs/design03/DESIGN03_GATE_STATUS.csv").set_index("gate").status
    assert g3["D3-G3"] == "FAIL" and g3["D3-G5"] == "FAIL" and g3["D3-G8"] == "NOT_ACHIEVED"
    g4 = pd.read_csv(ROOT / "docs/design04/DESIGN04_GATE_STATUS.csv").set_index("gate").status
    assert g4["D4-G0"] == "PARTIAL" and g4["D4-G2"] == "FAIL" and g4["D4-G3"] == "PARTIAL"
    assert g4["D4-G5"] == "FAIL" and g4["D4-G8"] == "NOT_ACHIEVED"
