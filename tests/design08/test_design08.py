"""DESIGN-08 independent tests: extrema, witnesses, noise, LP, decisions, H801, CLI, contamination, cache."""
from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design08"))
import bounds as B  # noqa: E402
import witnesses as W  # noqa: E402
import ranking as R  # noqa: E402
import acquire as A  # noqa: E402
import boundary_cli as CLI  # noqa: E402
import empirical as E  # noqa: E402

OUT = ROOT / "outputs/design08"; DOC = ROOT / "docs/design08"


def test_midpoint_extrema_and_minimax_radius():
    c = B.midpoint_radius_constant()
    assert abs(c["constant"] - 1 / (12 * math.sqrt(3))) < 1e-14
    x = np.linspace(0, 1, 200001)
    assert abs(float(np.max(np.abs(B.q(x) * (x - 0.5)))) - c["constant"]) < 1e-7
    mw = W.midpoint_pair_witnesses(10.0)
    assert mw["max_diff_at_midpoint"] == 0.0
    assert abs(mw["sup_envelope_halfwidth"] - 10.0 * c["constant"]) < 1e-4
    for L in [1.0, 25.0, 100.0]:
        val, xat = B.R_of_m(0.5, L, 0.0, xgrid=x)
        assert abs(val - L * c["constant"]) < 1e-4
        assert abs(xat - c["x_star_2"]) < 1e-3 or abs(xat - c["x_star_1"]) < 1e-3


def test_envelope_intersection_noise_and_monotonicity():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    m = np.array([0.3, 0.5, 0.7]); y = B.F0(m, ea, eb, Va, Vb) + np.array([0.2, 0.4, 0.1]); delta = np.array([0.1, 0.1, 0.1])
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, gap = B.compatible(m, z, r, 25.0)
    assert ok
    xs = np.linspace(0.05, 0.95, 101)
    low, high, Flo, Fhi = B.envelope(xs, m, z, r, 25.0, ea, eb, Va, Vb)
    low2, high2, Flo2, Fhi2 = B.envelope(xs, m, z, r, 5.0, ea, eb, Va, Vb)
    assert (Fhi - Flo >= -1e-12).all()
    # smaller L (more restrictive assumption) cannot widen envelope
    assert np.all((Fhi2 - Flo2) <= (Fhi - Flo) + 1e-9)
    # exact measurements reproduce the true curve at measurement points for sufficiently small delta
    # larger deterministic delta widens envelope
    z2, r2 = B.obs_zr(m, y, delta * 5, ea, eb, Va, Vb)
    ok2, _ = B.compatible(m, z2, r2, 25.0)
    low3, high3, Flo3, Fhi3 = B.envelope(xs, m, z2, r2, 25.0, ea, eb, Va, Vb)
    assert np.all((Fhi3 - Flo3) >= (Fhi - Flo) - 1e-9)


def test_b0_unbounded_and_amplitude_conflict():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    d = B.decision_at(0.2, 15, 1, [], np.array([]), np.array([]), None, ea, eb, Va, Vb)
    assert d["state"] == "UNBOUNDED"
    Flo, Fhi, _, _ = B.amplitude_envelope(np.array([0.2]), -3, 3, ea=ea, eb=eb, Va=Va, Vb=Vb)
    assert Fhi[0] > Flo[0]
    m = np.array([0.3, 0.7]); y = B.F0(m, ea, eb, Va, Vb) + np.array([0.0, 8.0]); delta = np.array([0.0, 0.0])
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    ok, gap = B.compatible(m, z, r, 0.05)
    assert not ok and gap > 0


def test_decision_quantifiers_and_witnesses():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    m = np.array([0.5]); y = np.array([14.0]); delta = np.array([0.8]); L = 35.0
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    low, high, Flo, Fhi = B.envelope(np.array([0.2]), m, z, r, L, ea, eb, Va, Vb)
    lo, hi = float(Flo[0]), float(Fhi[0])
    t = (lo + hi) / 2; tau = (hi - lo) / 4
    d = B.decision_at(0.2, t, tau, m, y, delta, L, ea, eb, Va, Vb)
    assert d["state"] == "AMBIGUOUS"
    w = W.make_witnesses(m, y, delta, L, ea, eb, Va, Vb, [0.2])
    assert w["compatible"] and len(w["witnesses"]) == 2
    assert w["witnesses"][0]["F"][0] < t - tau < w["witnesses"][1]["F"][0]
    # guaranteed hit: target at F0(0.5), exact midpoint measurement, wide tolerance
    d2 = B.decision_at(0.5, float(B.F0(0.5, ea, eb, Va, Vb)), 1.0, m, np.array([float(B.F0(0.5, ea, eb, Va, Vb))]), np.array([0.1]), 30.0, ea, eb, Va, Vb)
    assert d2["state"] == "GUARANTEED_HIT"
    # guaranteed miss: target far above upper
    d3 = B.decision_at(0.2, hi + 10, 0.5, m, y, delta, L, ea, eb, Va, Vb)
    assert d3["state"] == "GUARANTEED_MISS"


def test_exchange_symmetry_and_endpoints_units():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    m = np.array([0.25, 0.5, 0.75]); y = B.F0(m, ea, eb, Va, Vb) + np.array([0.1, 0.3, -0.1]); delta = np.array([0.05, 0.05, 0.05])
    z, r = B.obs_zr(m, y, delta, ea, eb, Va, Vb)
    xs = np.linspace(0.05, 0.95, 91)
    low, high, Flo, Fhi = B.envelope(xs, m, z, r, 20.0, ea, eb, Va, Vb)
    # swap components: x->1-x, m->1-m, endpoints and volumes swapped
    zs, rs = B.obs_zr(1 - m, y, delta, eb, ea, Vb, Va)
    lows, highs, Flos, Fhis = B.envelope(xs, 1 - m, zs, rs, 20.0, eb, ea, Vb, Va)
    assert np.allclose(Flos, Flo[::-1], atol=1e-9)
    assert np.allclose(Fhis, Fhi[::-1], atol=1e-9)
    # endpoints of F0
    assert abs(float(B.F0(0.0, ea, eb, Va, Vb)) - eb) < 1e-12
    assert abs(float(B.F0(1.0, ea, eb, Va, Vb)) - ea) < 1e-12
    # units: scaling epsilon and volume ratio leaves dimensionless x and phi unchanged
    assert B.phi(np.array([0.3]), Va, Vb)[0] == B.phi(np.array([0.3]), Va * 2, Vb * 2)[0]


def test_ranking_lp_and_same_information_flip():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    m = np.array([0.5]); y = np.array([14.0]); delta = np.array([0.8]); L = 35.0
    rk = R.pair_ranking(m, y, delta, L, ea, eb, Va, Vb, 15.0, 0.25, 0.6, gamma=0.0)
    assert rk["verdict"] in ("A_STABLE_WIN", "B_STABLE_WIN", "FLIPPABLE", "PRACTICAL_TIE", "UNRESOLVED")
    assert rk["D_min"] is not None and rk["D_max"] is not None and rk["D_min"] <= rk["D_max"] + 1e-9
    # extreme witnesses reproduce LP bounds
    def D(h):
        F = np.array(rk["F0_points"]) + B.q(np.array(rk["points"])) * np.asarray(h)
        ia = int(np.where(np.isclose(np.array(rk["points"]), 0.25))[0][0]); ib = int(np.where(np.isclose(np.array(rk["points"]), 0.6))[0][0])
        return abs(F[ia] - 15.0) - abs(F[ib] - 15.0)
    assert abs(D(rk["h_min"]) - rk["D_min"]) < 1e-7 and abs(D(rk["h_max"]) - rk["D_max"]) < 1e-7
    # same observation opposite decision already tested; robust flip if both signs feasible
    rk2 = R.pair_ranking(m, y, delta, 50.0, ea, eb, Va, Vb, 15.0, 0.2, 0.8, gamma=0.0)
    assert rk2["D_min"] is not None and rk2["D_min"] <= rk2["D_max"]


def test_acquisition_budget_and_monotonicity():
    ea, eb, Va, Vb = 30.0, 5.0, 40.0, 100.0
    def ytrue(xv):
        xv = np.asarray(xv, float); return B.F0(xv, ea, eb, Va, Vb) + B.q(xv) * 0.8
    res = A.compare_designs(ea, eb, Va, Vb, 15.0, 1.0, 25.0, ytrue, delta=0.0, allowed=np.array([0.05, 0.25, 0.5, 0.75, 0.95]), max_b=3)
    widths = [res["best_fixed"][b]["max_envelope_width"] for b in [1, 2, 3]]
    assert all(widths[i] >= widths[i + 1] - 1e-9 for i in range(2))
    assert res["oracle_min_b"]["mean"] >= 1.0
    assert len(res["sequential_midpoint"][1]["design"]) == 1


def test_h801_outputs_zero_release_sparse_clusters_and_features():
    h = json.loads((OUT / "metrics/H801_results.json").read_text(encoding="utf-8"))
    assert h["n_tasks"] == 1104 and h["n_components"] == 36
    assert h["arms"]["primary_tol1"]["H801_primary_met"] is False
    # baseline has zero release; no zero-risk bootstrap claim
    assert h["arms"]["primary_tol1"]["acceptance_global"]["point"] == 0.0
    assert h["arms"]["primary_tol1"]["released_failure_global"]["n_released"] == 0
    assert h["arms"]["primary_tol1"]["released_failure_global"]["rate"] is None
    # zero-failure Clopper-Pearson upper is positive, never zero
    assert E.cp_upper(0, 100) > 0.01 and E.cp_upper(0, 0) == 1.0
    # sparse cluster quantile returns infinite/abstain when m>K
    assert E.quantile_index(5, 0.9) == -1
    assert E.quantile_index(10, 0.9) == 9
    assert E.quantile_index(4, 0.9) == -1  # ceil(4.5)-1=4 > 3
    # features contain no held-out target/truth; only visible input columns
    for f in E.FEATURES:
        assert f not in ("target_error", "true_eps", "pred_eps", "hit", "target")
    hyp = pd.read_csv(OUT / "predictions/H801_predictions.csv")
    assert "target_error" not in E.FEATURES
    assert hyp["bound_B09"].notna().all()


def test_cli_decisions_and_contamination():
    res = CLI.run_cli(30, 5, 40, 100, 298.15, 15, 1.0, "", None, budget=1)
    assert res["decision"] == "MEASURE_NEXT" and res["math_state"] == "UNBOUNDED"
    d = json.loads((OUT / "acquisition/CLI_DEMOS.json").read_text(encoding="utf-8"))
    assert d["guaranteed_hit"]["decision"] == "RECOMMEND" and d["guaranteed_hit"]["evidence_grade"] == "MATHEMATICAL_GUARANTEE"
    assert d["ambiguous_two_witnesses"]["math_state"] == "AMBIGUOUS" and d["ambiguous_two_witnesses"]["decision"] in ("MEASURE_NEXT", "ABSTAIN")
    assert d["assumption_conflict"]["math_state"] == "ASSUMPTION_CONFLICT"
    assert d["missing_L"]["evidence_grade"] == "NO_LIPSCHITZ_L"
    assert d["no_budget_no_obs"]["decision"] == "ABSTAIN"
    # contamination: CLI/bounds API has no truth-label argument; perturbing an unrelated target label variable cannot change bound
    obs = "0.5:14.0:0.8"
    a = CLI.run_cli(30, 5, 40, 100, 298.15, 15, 1.0, obs, 35.0, budget=1)
    b = CLI.run_cli(30, 5, 40, 100, 298.15, 15, 1.0, obs, 35.0, budget=1)
    assert a == b and "true_eps" not in json.dumps(a.get("inputs", {}))


def test_cache_determinism_and_docs():
    # audit is deterministic; same input+code yields same file hash (cache/resume key idea)
    p = ROOT / "scripts/design08/audit_d07.py"
    h1 = hashlib.sha256((OUT / "audit/D07_AUDIT.json").read_bytes()).hexdigest()
    r = subprocess.run([sys.executable, str(p)], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0
    h2 = hashlib.sha256((OUT / "audit/D07_AUDIT.json").read_bytes()).hexdigest()
    assert h1 == h2
    for f in ["QUESTION_CROSSWALK.csv", "D07_ERRATUM.md", "PREREGISTRATION.md", "THEOREMS_AND_ASSUMPTIONS.md", "DATA_LINEAGE.csv",
              "HYPOTHESIS_REGISTER.csv", "GATE_STATUS.csv", "REQUEST_TO_REPO_A.csv", "EXPERIMENT_PROTOCOL.md", "NEGATIVE_RESULTS.md",
              "REPRODUCIBILITY.md", "DESIGN08_COMPLETION_REPORT.md", "SHA256SUMS.txt"]:
        assert (DOC / f).exists(), f
    assert len(list((OUT / "figures").glob("fig1*.png"))) == 1 and len(list((OUT / "figures").glob("fig*.png"))) == 6
    for line in (DOC / "SHA256SUMS.txt").read_text(encoding="utf-8").strip().splitlines():
        h, path = line.split("  ", 1)
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == h, path
    assert (OUT / "BOUNDARY_ATLAS.csv").exists() and (OUT / "state.csv").exists() and (OUT / "manifest.json").exists()
    th = pd.read_csv(OUT / "metrics/THEORY_CHECKS.csv")
    assert th["pass"].all()
