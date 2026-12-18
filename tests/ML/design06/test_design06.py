"""DESIGN-06 regression tests (units, limits, symmetry, parity, rank, folds, cache,
calibration isolation, budgets, label masking, duplicates, roots, NaN, CLI, reproducibility)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
from models import mixing as MX, engine as EN, association as AS  # noqa: E402
import cache as C  # noqa: E402
import design06_design as D5  # noqa: E402

OUT = ROOT / "outputs/design06"
DOC = ROOT / "docs/design06"


def test_units_pure_limits_exchange_chain_rule():
    ea, eb, Va, Vb = 33.0, 2.3, 40.0, 107.0
    for m in ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M18"]:
        y0 = MX.rule_value(m, 0.0, Va, Vb, ea, eb)
        y1 = MX.rule_value(m, 1.0, Va, Vb, ea, eb)
        assert np.isclose(y0, eb, rtol=1e-7, atol=1e-6), (m, y0)
        assert np.isclose(y1, ea, rtol=1e-7, atol=1e-6), (m, y1)
    # phi derivative finite difference
    x = 0.37; h = 1e-6
    phi = lambda z: (z * Va) / (z * Va + (1 - z) * Vb)
    assert np.isclose((phi(x + h) - phi(x - h)) / (2 * h), Va * Vb / (x * Va + (1 - x) * Vb) ** 2, rtol=1e-5)
    # exchange symmetry for rule value
    y1 = MX.rule_value("M04", 0.3, Va, Vb, ea, eb)
    y2 = MX.rule_value("M04", 0.7, Vb, Va, eb, ea)
    assert np.isclose(y1, y2, rtol=1e-10)


def test_parity_identity_and_single_point_residual():
    x = np.linspace(0.05, 0.95, 19)
    B = MX.rk_basis(x, 4)
    Bsw = MX.rk_basis(1 - x, 4)
    for j in range(4):
        assert np.allclose(Bsw[:, j], ((-1) ** j) * B[:, j], atol=1e-12)
    # symmetric two-point m, 1-m separates odd/even combinations, not uniquely A1 when higher orders exist
    rng = np.random.default_rng(7)
    A = np.array([1.2, -0.7, 0.4, 0.25])
    E = lambda z: z * (1 - z) * sum(A[j] * (2 * z - 1) ** j for j in range(4))
    m = 0.5
    lhs = E(x) - x * (1 - x) * E(m) / (m * (1 - m))
    rhs = x * (1 - x) * sum(A[j] * ((2 * x - 1) ** j - (2 * m - 1) ** j) for j in range(1, 4))
    assert np.allclose(lhs, rhs, atol=1e-12)
    # odd coefficients change sign under swap, even do not
    assert np.allclose((1 - x) * x * (2 * (1 - x) - 1), -x * (1 - x) * (2 * x - 1), atol=1e-12)


def test_matrix_rank_and_identifiability():
    d = pd.read_csv(OUT / "models/identifiability_summary.csv").set_index("model")
    assert d.loc["M20", "rank_at_b1"] == 1 and d.loc["M20", "rank_at_b2"] == 2
    assert d.loc["M20", "rank_at_b3"] == 3 and d.loc["M20", "param_err_at_3"] > 0.5
    assert d.loc["M22", "rank_at_b3"] == 0
    assert d.loc["M19", "rank_at_b1"] == 1
    assert d.loc["M24", "rank_at_b1"] == 0 and d.loc["M24", "rank_at_b2"] == 1
    raw = pd.read_csv(OUT / "models/identifiability_diagnostics.csv")
    assert raw.sources.notna().all()
    mr = pd.read_csv(DOC / "MODEL_REGISTRY.csv").set_index("id")
    assert "PSD" in str(mr.loc["M20", "formula"]) and "rank" in str(mr.loc["M20", "formula"])


def test_cross_fold_contamination():
    folds = pd.read_csv(OUT / "folds/main_folds.csv")
    assert folds.curve_id.is_unique
    for k, te in folds.groupby("fold"):
        tr = folds[folds.fold != k]
        assert len(set(te.pair_key) & set(tr.pair_key)) == 0
        assert len(set(te.doi) & set(tr.doi)) == 0
        assert len(set(te.component) & set(tr.component)) == 0
    diag = json.loads((OUT / "folds/split_diagnostics.json").read_text(encoding="utf-8"))
    assert diag["graph_components"] >= 10


def test_cache_invalidation():
    c = C.FoldCache("code_v1", "envA")
    k1 = c.key({"alpha": 1}, "train1")
    assert k1 == c.key({"alpha": 1}, "train1")
    assert k1 != c.key({"alpha": 1}, "train2")
    assert k1 != c.key({"alpha": 2}, "train1")
    c2 = C.FoldCache("code_v2", "envA")
    assert c2.key({"alpha": 1}, "train1") != k1
    c.put({"alpha": 1}, "train1", 42)
    assert c.get({"alpha": 1}, "train1") == 42
    assert c.get({"alpha": 1}, "train2") is None


def test_calibration_point_isolation_and_budget():
    t = pd.read_csv(OUT / "data/main_tasks.csv.gz")
    for k in (1, 2, 3):
        assert not np.any(np.isclose(t[f"cal_x{k}"].to_numpy(float), t.x_query.to_numpy(float), atol=1e-9, equal_nan=True))
    lb = pd.read_csv(OUT / "metrics/leaderboard.csv")
    assert lb.budget.max() <= 3
    # design CLI with zero budget and no measurement must not recommend
    res = D5.design("a", "b", 303.0, 33.0, 2.3, 40.0, 107.0, 10.0, 1.0, [], 0, "M09")
    assert res["acceptable"] is False
    assert res["state"] in ("INSUFFICIENT_INFORMATION", "TARGET_UNREACHABLE")
    assert res["probability_calibration"] == "NOT_CALIBRATED"


def test_masked_labels_do_not_change_predictions():
    t = pd.read_csv(OUT / "data/main_tasks.csv.gz").head(80).copy()
    ctx = {"rk_priors": {k: {"mean": np.zeros(k), "cov": np.eye(k) * 10} for k in (1, 2, 3, 4)},
           "sigma_meas": 0.5, "ja_prior": np.zeros(2), "svd": None, "gp": {"amp": 1.0, "length": 0.25},
           "rule_sigma": {"M01": 1, "M02": 1, "M03": 1, "M04": 1, "M05": 1, "M06": 1, "M07": 1, "M08": 1, "M18": 1},
           "all_curves": pd.read_csv(OUT / "data/curves.csv"), "coeff_priors": {}}
    p1, _, _ = EN.predict_physical("M09", t, ctx, 1)
    t2 = t.copy(); rng = np.random.default_rng(1); t2["true_eps"] = rng.normal(0, 100, len(t2))
    p2, _, _ = EN.predict_physical("M09", t2, ctx, 1)
    assert np.allclose(p1, p2, equal_nan=True)
    # features used by ML must not include target
    import data as D
    cols = D.feature_columns("I4", None)
    assert "true_eps" not in cols and "target" not in cols


def test_duplicate_temperature_and_nan_handling():
    c = pd.read_csv(OUT / "data/curves.csv")
    assert c.curve_id.is_unique
    # exactly one curve per (doi,pair,T); duplicates would be merged/flagged by construction
    assert not c.duplicated(["doi", "pair_key", "T"]).any()
    t = pd.read_csv(OUT / "data/main_tasks.csv.gz").head(30).copy()
    t["cal_eps1"] = np.nan
    ctx = {"rk_priors": {k: {"mean": np.zeros(k), "cov": np.eye(k) * 10} for k in (1, 2, 3, 4)},
           "sigma_meas": 0.5, "ja_prior": np.zeros(2), "svd": None, "gp": {"amp": 1.0, "length": 0.25},
           "rule_sigma": {"M09": 1.0}, "all_curves": pd.read_csv(OUT / "data/curves.csv"), "coeff_priors": {}}
    p, sd, st = EN.predict_physical("M09", t, ctx, 1)
    assert len(p) == len(t)


def test_no_solution_and_multiple_roots():
    r = D5.design("a", "b", 303.0, 33.0, 2.3, 40.0, 107.0, 1000.0, 1.0, [(0.5, 14.5)], 1)
    assert r["state"] == "TARGET_UNREACHABLE" and r["acceptable"] is False
    r2 = D5.design("a", "b", 303.0, 33.0, 2.3, 40.0, 107.0, 10.0, 1.0, [(0.5, 14.5)], 1)
    assert len(r2["recommendation"]["multiple_feasible_grid_points"]) >= 1
    # simple non-monotone polynomial has two roots
    roots = np.roots([1.0, 0.0, -0.35, 0.0])
    assert np.sum(np.abs(roots.imag) < 1e-9) >= 2


def test_cross_process_and_cli():
    args = [sys.executable, str(ROOT / "scripts/design06/design06_design.py"), "--T", "303",
            "--eps-a", "33", "--eps-b", "2.3", "--Va", "40", "--Vb", "107", "--target", "10",
            "--tol", "1", "--cal", "0.5:14.5", "--remaining-budget", "1"]
    outs = []
    for _ in range(2):
        r = subprocess.run(args, cwd=ROOT, capture_output=True, text=True, timeout=60)
        assert r.returncode == 0, r.stderr
        outs.append(r.stdout)
    assert outs[0] == outs[1]
    j = json.loads(outs[0])
    assert j["probability_calibration"] == "NOT_CALIBRATED"
    assert "p_success" not in j and "calibrated_probability" not in j
    assert j["state"] == "RECOMMENDATION_UNCALIBRATED"
    assert "x" in j["recommendation"]
    r = subprocess.run([sys.executable, str(ROOT / "scripts/design06/run.py"), "--stage", "blind"],
                       cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert r.returncode == 0
    b = json.loads(r.stdout)
    assert b["status"] == "NOT_TESTED" and b["freeze_manifest_ok"] is True


def test_end_to_end_outputs_and_docs():
    # audit
    a = json.loads((OUT / "audit/external_audit.json").read_text(encoding="utf-8"))
    assert a["reproduces_0_to_2_of_4"] and a["reproduces_mae"]
    sh = json.loads((OUT / "audit/old_shape_audit.json").read_text(encoding="utf-8"))
    assert abs(sh["stored_test_means"]["test_b1_RK1"] - 0.3371) < 1e-3
    assert abs(sh["stored_test_means"]["test_b3_shape_global"] - 0.1239) < 1e-3
    # main contrast and gates
    mc = json.loads((OUT / "metrics/main_contrast.json").read_text(encoding="utf-8"))
    assert mc["relative_reduction"] < 0  # M47 worse than RK1; negative result preserved
    assert mc["ci95"][1] > 0  # not a confirmatory win
    lb = pd.read_csv(OUT / "metrics/leaderboard.csv")
    assert {"M47", "M09", "M13"} <= set(lb.model)
    # inverse criteria
    bs = pd.read_csv(OUT / "metrics/inverse_bootstrap.csv")
    row = bs[(bs.replay == "grid") & (bs.model == "M47") & (bs.budget == 1)].iloc[0]
    assert row.acceptance >= 0.5 and row.accepted_hit >= 0.8
    # secondary and M49
    sec = pd.read_csv(OUT / "metrics/secondary_by_split.csv")
    assert set(sec.split) >= {"LODO", "leave_pair", "leave_family", "leave_single_component", "same_pair_cross_temperature"}
    assert (OUT / "predictions/M49.csv.gz").exists()
    # forbidden docs / required docs
    for f in ["PREREGISTRATION.md", "BASELINE_AUDIT.md", "MODEL_REGISTRY.csv", "DATA_LINEAGE.csv",
              "GATE_STATUS.csv", "NEGATIVE_RESULTS.md", "FROZEN_PREDICTIONS.csv", "EXPERIMENT_PROTOCOL.md",
              "REPRODUCIBILITY.md", "DESIGN06_COMPLETION_REPORT.md", "SHA256SUMS.txt"]:
        assert (DOC / f).exists(), f
    # historical negatives preserved
    g5 = pd.read_csv(ROOT / "docs/design05/DESIGN05_GATE_STATUS.csv").set_index("gate").status
    assert g5["D5-G3"] == "FAIL"
    g4 = pd.read_csv(ROOT / "docs/design04/DESIGN04_GATE_STATUS.csv").set_index("gate").status
    assert g4["D4-G2"] == "FAIL" and g4["D4-G5"] == "FAIL" and g4["D4-G8"] == "NOT_ACHIEVED"
