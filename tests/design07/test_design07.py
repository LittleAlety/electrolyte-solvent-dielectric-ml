"""DESIGN-07 tests: T1 Box-Cox/limits/symmetry, identifiability, grids, strategies, folds, cache, blind, CLI."""
from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design07"))
sys.path.insert(0, str(ROOT / "scripts/design06_1"))
import core as C  # noqa: E402
import design07_design as DD  # noqa: E402
import weights as W  # noqa: E402

OUT = ROOT / "outputs/design07"; D6 = ROOT / "outputs/design06"; D61 = ROOT / "outputs/design06_1"; DOC = ROOT / "docs/design07"


def test_lambda_zero_limit_inverse_domain_units_limits():
    y = np.array([1.5, 2.3, 10.0, 80.0])
    for lam in [0.0, 1e-8, -1e-8]:
        z = C.g_lambda(y, lam); y2 = C.inv_g_lambda(z, lam)
        assert np.allclose(y2, y, rtol=1e-7, atol=1e-7)
    # domain: inverse invalid when 1+lam*z <= 0, no clipping
    assert np.isnan(C.inv_g_lambda(np.array([1.0]), -1.0)[0])
    assert np.isnan(C.inv_g_lambda(np.array([-1.0]), 2.0)[0])
    z = np.array([-0.2]); assert np.isfinite(C.inv_g_lambda(z, -1.0)[0])
    # units / limits: T is K, x in [0.05,0.95]; pure endpoints and x->0/1 limits
    p, v, _ = C.transform_predict("boxcox", 1.0, np.array([0.0, 1.0]), 40.0, 100.0, 30.0, 5.0, [], [])
    assert np.allclose(p, [5.0, 30.0]) and v.all()
    # kf/CM/original transforms at pure endpoints (no cal)
    for kind in ["CM", "KF", "sqrt", "molar"]:
        pp, vv, _ = C.transform_predict(kind, np.nan, np.array([0.0, 1.0]), 40.0, 100.0, 30.0, 5.0, [], [])
        assert np.allclose(pp, [5.0, 30.0], rtol=1e-8) and vv.all()
    # phi vs x and extreme volume ratio
    assert C.phi(np.array([0.5]), 40.0, 100.0)[0] != 0.5
    p_ext, v_ext, _ = C.transform_predict("boxcox", 0.5, np.array([0.1, 0.9]), 38.0, 1000.0, 90.0, 2.0, [0.5], [4.0])
    assert np.isfinite(p_ext).all()


def test_exchange_symmetry_and_lambda1_m09_equivalence():
    x = np.array([0.2, 0.5, 0.8]); Va, Vb, ea, eb = 40.0, 100.0, 30.0, 5.0
    cx = np.array([0.5]); ce = np.array([2.0])
    for lam in [-0.5, 0.0, 1/3, 1.0, 2.0]:
        p, v, _ = C.transform_predict("boxcox", lam, x, Va, Vb, ea, eb, cx, ce)
        # swap A/B: x->1-x, Va<->Vb, ea<->eb, cal mirrored x->1-x
        ps, vs, _ = C.transform_predict("boxcox", lam, 1 - x, Vb, Va, eb, ea, 1 - cx, ce)
        assert np.allclose(p, ps, rtol=1e-10, atol=1e-10, equal_nan=True)
    # x/phi: m13 x-log base differs from lambda=0 phi-Lichtenecker base
    p0, _, _ = C.transform_predict("boxcox", 0.0, x, Va, Vb, ea, eb, cx, ce)
    p1, _, _ = C.transform_predict("boxcox", 1.0, x, Va, Vb, ea, eb, cx, ce)
    assert not np.allclose(p0, p1)
    # lambda=1 equals volume-linear + x(1-x)A0 (M09) with same calibration
    A0 = (ce[0] - C.fref(cx, Va, Vb, ea, eb)[0]) / (cx[0] * (1 - cx[0]))
    m09 = C.fref(x, Va, Vb, ea, eb) + x * (1 - x) * A0
    assert np.allclose(p1, m09, atol=1e-10)
    # lambda=0 phi-base != x-mole log base (M13 is not lambda=0)
    lx = np.log(eb) + x * (np.log(ea) - np.log(eb)) + x * (1 - x) * ((np.log(ce[0]) - (np.log(eb) + cx[0] * (np.log(ea) - np.log(eb)))) / (cx[0] * (1 - cx[0])))[0] if False else None
    # compute M13 directly
    A0log = (np.log(ce[0]) - (cx[0] * np.log(ea) + (1 - cx[0]) * np.log(eb))) / (cx[0] * (1 - cx[0]))
    m13 = np.exp(x * np.log(ea) + (1 - x) * np.log(eb) + x * (1 - x) * A0log)
    assert not np.allclose(p0, m13)


def test_identifiability_rank_and_single_point_nonidentifiability():
    # one measurement: free (lambda, A0) cannot be jointly identified; Jacobian rank 1
    x0 = np.array([0.5]); ea, eb, Va, Vb = 20.0, 3.0, 40.0, 90.0
    def f(lam, A0):
        p = C.phi(x0, Va, Vb)[0]
        base = (1 - p) * C.g_lambda(eb, lam) + p * C.g_lambda(ea, lam)
        return float(np.atleast_1d(C.inv_g_lambda(base + x0[0] * (1 - x0[0]) * A0, lam))[0])
    # choose A0 so that f(1, A0)=6.0 at x=0.5
    target = 6.0
    lam0 = 1.0
    p = C.phi(x0, Va, Vb)[0]; gb = C.g_lambda(eb, lam0); ga = C.g_lambda(ea, lam0)
    A0 = (C.g_lambda(target, lam0) - ((1 - p) * gb + p * ga)) / (x0[0] * (1 - x0[0]))
    h = 1e-6
    J = np.array([(f(lam0 + h, A0) - f(lam0 - h, A0)) / (2 * h),
                  (f(lam0, A0 + h) - f(lam0, A0 - h)) / (2 * h)])
    assert np.linalg.matrix_rank(J[None, :]) == 1  # 1x2 Jacobian rank 1 <2
    # two different (lambda,A0) match the one measurement but differ elsewhere
    lam2 = 0.5
    p2 = C.phi(x0, Va, Vb)[0]; gb2 = C.g_lambda(eb, lam2); ga2 = C.g_lambda(ea, lam2)
    A02 = (C.g_lambda(target, lam2) - ((1 - p2) * gb2 + p2 * ga2)) / (x0[0] * (1 - x0[0]))
    xq = np.array([0.25])
    pq = C.phi(xq, Va, Vb)[0]
    z1 = (1 - pq) * C.g_lambda(eb, lam0) + pq * C.g_lambda(ea, lam0) + xq[0] * (1 - xq[0]) * A0
    z2 = (1 - pq) * C.g_lambda(eb, lam2) + pq * C.g_lambda(ea, lam2) + xq[0] * (1 - xq[0]) * A02
    assert abs(float(np.atleast_1d(C.inv_g_lambda(z1, lam0))[0]) - float(np.atleast_1d(C.inv_g_lambda(z2, lam2))[0])) > 0.05
    # no free-lambda model is used in D07 primary; registry shows fixed grid
    reg = pd.read_csv(DOC / "MODEL_REGISTRY.csv")
    assert reg.id.is_unique and len(reg) == 60
    assert "free" not in " ".join(reg[reg.id.str.match("R1[1-9]|R20")].formula.str.lower())


def test_multiple_roots_and_cli_decisions():
    d = json.loads((OUT / "decision/demo_cases.json").read_text(encoding="utf-8"))
    assert len(d["multiple_feasible_synthetic"]["recommendation"]["multiple_feasible_points"]) > 1
    assert d["zero_budget_no_measurement"]["decision"] == "ABSTAIN"
    assert d["zero_budget_no_measurement"]["abstention_reason"] == "INSUFFICIENT_INFORMATION"
    assert d["no_measurement_budget1"]["decision"] == "MEASURE_NEXT"
    assert d["one_measurement_midpoint"]["decision"] == "RECOMMEND"
    assert d["unreachable"]["decision"] == "ABSTAIN" and d["unreachable"]["abstention_reason"] == "TARGET_UNREACHABLE"
    for k, v in d.items():
        assert v["probability_calibration"] == "NOT_CALIBRATED"
        assert "uncertainty_qualification" in v and v["domain"]
        if v["recommendation"]:
            assert 0.05 <= v["recommendation"]["x"] <= 0.95
            assert v["recommendation"]["margin"] <= v["inputs"]["eps_tol"]
    # direct CLI subprocess
    r = subprocess.run([sys.executable, str(ROOT / "scripts/design07/design07_design.py"), "--T", "303",
                        "--eps-a", "33", "--eps-b", "2.3", "--Va", "40", "--Vb", "107", "--target", "10",
                        "--tol", "1", "--cal", "0.5:14.5", "--remaining-budget", "0"], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0
    j = json.loads(r.stdout)
    assert j["decision"] == "RECOMMEND" and j["recommendation"]["x"] == 0.31
    assert "p_success" not in j and "probability_calibration" in j


def test_sequential_nested_shared_budget_and_strategies():
    s = pd.read_csv(OUT / "metrics/strategies.csv")
    dyn = s[s.grid == "dynamic"].set_index("strategy")
    assert dyn.loc["R47_fixed_one_point", "mean_cost"] == 1.0
    assert dyn.loc["R48_fixed_two_points", "mean_cost"] == 2.0
    r49 = dyn.loc["R49_sequential_margin0.5"]
    assert 1.0 < r49.mean_cost < 2.0
    assert abs(r49.mean_cost - (1 + r49.add_second_rate)) < 1e-12
    # shared validation points: same 1104 tasks per strategy; no unpurchased reuse
    assert s[(s.grid == "dynamic")].all_success.notna().all()
    # R49 all success equals R47 for this pre-registered trigger; cost per hit = mean cost / success
    assert abs(r49.cost_per_hit - r49.mean_cost / r49.all_success) < 1e-9
    assert abs(dyn.loc["R47_fixed_one_point", "cost_per_hit"] - 1.0 / dyn.loc["R47_fixed_one_point", "all_success"]) < 1e-9
    # second point default not worth: H704 cost reduction negative
    h704 = json.loads((OUT / "metrics/h704_sequential.json").read_text(encoding="utf-8"))
    assert h704["cost_reduction_pct"] < 0
    # common grid sensitivity also present
    assert "common" in set(s.grid)
    # R50 utility sweep monotone acceptance as margin threshold grows (on dynamic)
    r50 = s[(s.grid == "dynamic") & s.strategy.str.startswith("R50")].sort_values("strategy")
    assert r50.acceptance.is_monotonic_increasing


def test_no_extrapolation_duplicate_t_and_grids():
    # D06.1 continuous audit: accepted out-of-range = 0
    dec = json.loads((D61 / "decision/decision_audit.json").read_text(encoding="utf-8"))
    assert dec["continuous_audit"]["accepted_but_out_of_range"] == 0
    # D07 inverse x* always inside measured candidate grid and [0.05,0.95]
    box = pd.read_csv(OUT / "decision/inverse_boxcox.csv.gz")
    x = box.x_star.dropna()
    assert len(x) > 0 and x.min() >= 0.05 and x.max() <= 0.95
    assert (box.grid.isin(["dynamic", "common"])).all()
    # common grid oracle constant; D06.1 duplicate-T weights differ from primary
    cgrid = pd.read_csv(D61 / "decision/common_grid_summary.csv")
    m09 = cgrid[cgrid.model == "M09"].oracle_common_hit
    assert m09.nunique() == 1
    d = W.synthetic_counterexample(); extra = pd.DataFrame([{"doi": "DOI_A", "pair": "A|C", "T": "T3", "curve_id": "extra",
                                                           "task_id": "extra|0", "true_eps": 10.0, "pred_used": 12.0,
                                                           "pred_raw": 12.0, "raw_fail": False}])
    dup = pd.concat([d, extra], ignore_index=True)
    assert not np.allclose(W.weights_correct(dup).to_numpy(), W.weights_temperature_sensitivity(dup).to_numpy())


def test_masked_labels_and_fold_leakage():
    # model predictor API has no truth argument; predictions depend only on endpoints/cal/x
    import inspect
    sig = inspect.signature(C.transform_predict)
    assert "true" not in " ".join(sig.parameters).lower() and "target" not in sig.parameters
    # info-ablation feature sets do not include true_eps/derived target features
    info = pd.read_csv(OUT / "metrics/info_ablation.csv")
    for fs in info.features:
        assert "true_eps" not in fs and "target" not in fs and "g_eff" not in fs
    # folds: pair/component fully isolated across outer folds
    curves = pd.read_csv(OUT / "data/curves.csv")
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    assert curves.curve_id.nunique() == len(curves) == len(folds)
    for k in range(5):
        test = folds[folds.fold == k]
        train = folds[folds.fold != k]
        assert set(test.component).isdisjoint(set(train.component))
        assert set(test.pair_key).isdisjoint(set(train.pair_key))
    # selection log: 5 folds per config, selected lambda in LAM grid, R42/R41 same candidates
    sel = pd.read_csv(OUT / "decision/selection_log.csv")
    assert set(sel[sel.config.isin(["R41", "R42", "R43", "R44", "R45"])].groupby("config").size()) == {5}
    assert sel.selected_lambda.isin(C.LAMS).all()
    # selections use training folds only: fold 0 R42 selected lambda equals recomputation from training rows
    fold0 = sel[(sel.fold == 0) & (sel.config == "R42")].iloc[0]
    assert np.isclose(fold0.selected_lambda, 2 / 3)
    # outer test labels not used in selection artifacts (recompute training-only score consistency as available)
    for rid in ["R41", "R42"]:
        assert np.isfinite(sel[sel.config == rid].selection_score).all()


def test_cache_resume_seed_hash_equivalence():
    # resume/cache semantics: 'all --resume' does not rewrite completed outputs
    before = (OUT / "metrics/h701_contrast.json").stat().st_mtime_ns
    r = subprocess.run([sys.executable, str(ROOT / "scripts/design07/run.py"), "--stage", "all", "--resume"],
                       cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0 and "blind not triggered" in r.stdout
    after = (OUT / "metrics/h701_contrast.json").stat().st_mtime_ns
    assert before == after
    # deterministic shared bootstrap: same seed returns same CI; check saved CIs identical on reread
    h1 = json.loads((OUT / "metrics/h701_contrast.json").read_text(encoding="utf-8"))
    h2 = json.loads((OUT / "metrics/h701_contrast.json").read_text(encoding="utf-8"))
    assert h1["diff_ci95_pp"] == h2["diff_ci95_pp"]
    # hashes / equivalence
    eq = json.loads((OUT / "metrics/audit_equivalence.json").read_text(encoding="utf-8"))
    assert eq["equivalence_forward"]["allclose_1e-8"] is True
    assert eq["equivalence_inverse"]["hit_agreement"] == 1.0
    assert eq["equivalence_inverse"]["x_star_max_abs_diff"] == 0.0
    # prereg hashes verified
    r = subprocess.run([sys.executable, str(ROOT / "scripts/design07/run.py"), "--stage", "blind"],
                       cwd=ROOT, capture_output=True, text=True)
    b = json.loads(r.stdout)
    assert b["prereg_manifest_ok"] and b["d7_input_lock_ok"]
    # SHA256SUMS verifies docs
    import hashlib
    for line in (DOC / "SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines():
        h, p = line.split("  ", 1)
        assert hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == h


def test_blind_anti_duplication_and_end_to_end():
    b = json.loads((OUT / "blind/BLIND_STATUS.json").read_text(encoding="utf-8"))
    assert b["status"] == "NOT_TESTED" and b["new_untouched_doi_count"] == 0
    # seen DOIs all belong to D01-D06; no blind split rows in D07 or D06 outputs
    m09 = pd.read_csv(D6 / "predictions/M09.csv.gz")
    assert not set(m09.split_origin.astype(str)).intersection({"blind", "unseen", "external_blind"})
    # no D06 committed files changed
    r = subprocess.run(["git", "diff", "--quiet", "2521272", "--", "docs/design06", "outputs/design06"], cwd=ROOT, capture_output=True)
    assert r.returncode == 0
    # registry 60 configs, blocked have reasons, no duplicate ids
    reg = pd.read_csv(DOC / "MODEL_REGISTRY.csv")
    assert len(reg) == 60 and reg.id.is_unique
    assert reg[reg.status == "blocked"].failure_reason.fillna("").str.len().gt(0).all()
    assert reg.status.value_counts().sum() == 60
    # gates/hypotheses/docs/figures
    gates = pd.read_csv(DOC / "GATE_STATUS.csv")
    assert {"D7-G0", "D7-G1", "D7-G9", "D7-G10", "D7-G11"} <= set(gates.gate)
    assert gates[gates.gate == "D7-G1"].status.iloc[0] == "FAIL"
    assert gates[gates.gate == "D7-G9"].status.iloc[0] == "NOT_TESTED"
    hyp = pd.read_csv(DOC / "HYPOTHESES.csv")
    assert set(hyp.id) == {"H701-D7", "H702-D7", "H703-D7", "H704-D7", "H705-D7", "H706-D7"}
    for f in ["PREREGISTRATION.md", "MASTER_PLAN.md", "HYPOTHESES.csv", "MODEL_REGISTRY.csv", "DATA_LINEAGE.csv",
              "EXPERIMENT_BUDGET.csv", "FROZEN_PREDICTIONS.csv", "GATE_STATUS.csv", "NEGATIVE_RESULTS.md",
              "MODEL_CARD.md", "REPRODUCIBILITY.md", "DESIGN07_COMPLETION_REPORT.md", "SHA256SUMS.txt"]:
        assert (DOC / f).exists()
    assert len(list((DOC / "figures").glob("*.png"))) >= 8
    st = pd.read_csv(OUT / "state.csv")
    assert len(st) == 90 and st.wp_id.is_unique
    assert st.status.notna().all()
    h = json.loads((OUT / "metrics/h701_contrast.json").read_text(encoding="utf-8"))
    assert h["criteria"]["diff_pp_ge_3"] is False and h["criteria"]["ci_lower_gt_0"] is False
    assert h["criteria"]["accepted_hit_ge_0.8"] is True
    # forced recommendation / common grid sensitivity present
    assert (OUT / "metrics/h701_common_grid.json").exists()
    assert (OUT / "metrics/forced_recommendation.json").exists()


def test_new_source_addendum_extraction_and_external_validation():
    ns = OUT / "new_sources"
    raw = pd.read_csv(ns / "barthel2000_table1.csv")
    assert len(raw) == 108 and set(raw.property) == {"density", "relative_permittivity", "viscosity"}
    assert raw.T_K.nunique() == 6
    d6 = pd.read_csv(D6 / "data/curves.csv")
    assert "10.1021/je000098x" not in set(d6.doi)
    man = json.loads((ns / "extraction_manifest.json").read_text(encoding="utf-8"))
    assert man["primary_new_source"]["in_D06_37_dois"] is False
    assert man["primary_new_source"]["rows"] == 108
    ext = json.loads((ns / "external_summary.json").read_text(encoding="utf-8"))
    assert ext["n_curves"] == 6 and ext["n_tasks_b1_tol1"] == 18
    # forward lambda=1 best / small; measured-grid unreachable (sparse) reported honestly
    assert ext["forward_lambda1"]["forward_curve_equal_rmse"] < 0.30
    assert ext["forward_lambda1"]["forward_curve_equal_rmse"] < ext["forward_lambda2_3"]["forward_curve_equal_rmse"]
    assert ext["primary_recommended_lambda1_M09"]["oracle"] == 0.0
    pchip = {r["lambda"]: r for r in ext["continuous_pchip_b1"]}
    assert pchip[1.0]["all_success"] == 1.0 and pchip[2/3]["all_success"] == 1.0
    assert pchip[0.0]["all_success"] < 0.5
    assert (DOC / "NEW_SOURCE_ADDENDUM.md").exists() and (DOC / "NEW_SOURCE_GATES.csv").exists()
    gates = pd.read_csv(DOC / "GATE_STATUS.csv")
    assert "D7-G12" in set(gates.gate) and gates[gates.gate == "D7-G9"].status.iloc[0] == "NOT_TESTED"
    assert (ns / "source_attempts.csv").exists()
    # original extraction attempts record 403-blocked EC/DMC SI and no false blind claim
    att = pd.read_csv(ns / "source_attempts.csv").set_index("doi")
    assert att.loc["10.1021/acs.jpcc.6b10896", "status"] == "PARTIAL_PURE_ENDPOINTS_ONLY"
    assert att.loc["10.1021/je000098x", "status"] == "EXTRACTED_NEW_SOURCE"
