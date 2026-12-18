"""WP5 v3 invariants: independence, frozen thresholds, split leakage, acquisition.

These tests pin the claims the WP5 report makes, so a future edit cannot quietly
re-introduce the estimator circularity (sigma derived from the two models being
compared) or the acquisition defect (uncertainty acquisition that never reads the
executed model).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "scripts" / "production" / "analysis"))

import build_wp5_delta_learning as dl  # noqa: E402
import build_wp5_uncertainty as uq  # noqa: E402

PC = REPO / "outputs" / "physics_completion"
OUT = PC / "active_learning" / "wp5_v3"


def _rows(name):
    import csv
    path = OUT / name
    if not path.is_file():
        pytest.skip("run build_wp5_*.py first (%s missing)" % name)
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_delta_is_frozen_and_not_the_legacy_sigma():
    """The resolution floor is the declared 0.05 eV, NOT the frozen 0.2065 eV."""
    assert uq.DELTA_EV == pytest.approx(0.05)
    assert uq.DELTA_EV != pytest.approx(0.2065211416815125)


def test_interval_is_the_sum_of_the_reported_sources():
    """h_<model> must equal the sum of the per-source half-widths actually used.

    This is what makes the interval auditable: no hidden term, no quadrature.
    """
    pairs = _rows("independent_uncertainty_pairs.csv")
    sources = _rows("independent_uncertainty_sources.csv")
    by_key = {}
    for s in sources:
        key = (s["analysis"], s["i"], s["j"], s["model"])
        by_key[key] = by_key.get(key, 0.0) + float(s["half_width_pair_ev"])
    checked = 0
    for p in pairs:
        for model in uq.ANALYSIS[p["analysis"]]["models"]:
            key = (p["analysis"], p["i"], p["j"], model)
            expected = by_key.get(key, 0.0)
            got = p["h_%s" % model]
            assert got != "", key
            assert float(got) == pytest.approx(expected, abs=1e-5), key
            checked += 1
    assert checked >= 200


def test_interval_does_not_read_the_other_model(monkeypatch):
    """Independence: perturbing model B must not move model A's interval.

    The legacy convention fails exactly this: sigma_ij is a function of
    dP_A - dP_B, so changing one model changes the other's error bar.
    """
    anfreq = uq.load_anfreq()
    method_pairs = uq.load_method_pairs()
    external = uq.load_external_ip()
    ens = uq.load_ensembles()
    sf_method, geometry = uq.load_recheck_method()
    names, rung = uq.load_rung()
    a = {m: rung[m]["P1v"] for m in names}
    b = {m: rung[m]["P1a"] for m in names}
    base, _ = uq.analyse("A1_rung", names, a, b, method_pairs, geometry, anfreq,
                         external, ens, sf_method)
    shaken = {m: b[m] + (0.5 if i % 2 else -0.5) for i, m in enumerate(names)}
    alt, _ = uq.analyse("A1_rung", names, a, shaken, method_pairs, geometry,
                        anfreq, external, ens, sf_method)
    for p, q in zip(base, alt):
        assert p["h_P1v"] == pytest.approx(q["h_P1v"]), (p["i"], p["j"])
        assert p["h_P1a"] == pytest.approx(q["h_P1a"]), (p["i"], p["j"])


def test_a_pair_without_basis_is_never_certified():
    """No method/numerical evidence => NOT_CERTIFIABLE, never STABLE."""
    pairs = _rows("independent_uncertainty_pairs.csv")
    for p in pairs:
        if p["basis_both"] != "True":
            assert p["three_state_certified"] in ("NOT_CERTIFIABLE", "VETOED"), p
        if p["three_state_certified"] == "STABLE":
            assert p["basis_both"] == "True"


def test_veto_outranks_resolution():
    """A sign conflict produced by an independent source beats any narrow interval."""
    pairs = _rows("independent_uncertainty_pairs.csv")
    vetoed = [p for p in pairs if p["three_state_provisional"] == "VETOED"]
    assert vetoed, "expected the production-geometry veto on EMC|GBL and EMC|SL"
    for p in vetoed:
        assert "geometry" in p["missing_P1a"] or "production_geometry" in \
            p["conflicts_P1a"] or "method" in p["conflicts_P1v"]


def test_no_pair_is_certified_as_a_robust_inversion():
    """The headline: the current evidence certifies ZERO robust inversions."""
    metrics = _rows("ranking_metrics.csv")
    for r in metrics:
        if r["metric"] == "n_certified_robust_inversion":
            assert int(r["value"]) == 0, r


def test_same_molecule_never_straddles_two_test_folds():
    """Both label arms of a molecule live in one row, so the folds cannot split
    a molecule's states.  Check the fold definitions themselves."""
    rows = dl.load_pool("all12")
    for split in ("group_scaffold", "lofo"):
        seen = {}
        for label, train, test in dl.fold_list(rows, split):
            assert not set(train) & set(test)
            for i in test:
                assert i not in seen, "molecule %d tested twice in %s" % (i, split)
                seen[i] = label
        assert set(seen) == set(range(len(rows)))


def test_acquisition_defect_and_fix_are_both_measured():
    """knn_v1: the queried sequence is model-independent (the defect);
    model_v2: uncertainty/ranking_aware follow the executed model."""
    rows = _rows("acquisition_check.csv")
    got = {(r["acquisition_version"], r["baseline"]): r for r in rows}
    assert got[("knn_v1", "uncertainty")]["verdict"] == \
        "DEFECT_CONFIRMED_ACQUISITION_IGNORES_MODEL"
    assert got[("knn_v1", "ranking_aware")]["verdict"] == \
        "DEFECT_CONFIRMED_ACQUISITION_IGNORES_MODEL"
    assert got[("model_v2", "uncertainty")]["verdict"] == "USES_EXECUTED_MODEL"
    assert got[("model_v2", "ranking_aware")]["verdict"] == "USES_EXECUTED_MODEL"
    # label-free baselines must stay model-independent in BOTH versions
    for version in ("knn_v1", "model_v2"):
        for baseline in ("random", "diversity"):
            assert got[(version, baseline)]["verdict"] == "label_free_by_design"


def test_top_k_boundary_count_is_the_combinatorial_value():
    """Regression: the boundary set must be counted in NAMES, not indices.

    A 12-molecule cohort has k*(n-k) pairs crossing the top-k boundary
    (k=2 -> 20, k=3 -> 27, k=4 -> 32).  An index/name mix-up silently yields 0
    and would report "no boundary" for every cohort.
    """
    metrics = _rows("ranking_metrics.csv")
    got = {}
    for r in metrics:
        if r["metric"].startswith("top_k_boundary_pairs_"):
            got[(r["analysis"], int(r["metric"].rsplit("_", 1)[1]))] = int(r["value"])
    for analysis in ("A1_rung", "A2_li"):
        for k, want in ((2, 20), (3, 27), (4, 32)):
            assert got[(analysis, k)] == want, (analysis, k, got[(analysis, k)])


def test_replay_thresholds_are_frozen():
    assert dl.__doc__  # module documents its frozen decisions
    import analyze_wp5_replay as rp
    assert rp.O3_THRESHOLD == pytest.approx(2.0 / 3.0)
    assert rp.R3_THRESHOLD_EV == pytest.approx(0.10)
    assert rp.TAU_AUX_THRESHOLD == pytest.approx(0.80)
    assert rp.MIN_SUCCESS == 16 and rp.REPEATS == 20
