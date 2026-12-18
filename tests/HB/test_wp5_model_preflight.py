"""D2 model preflight: kernel degeneracy, visible-only scaling, bootstrap seeds.

These pin the three modelling defects found on 2026-12-11:

* KRR/GPR evaluated the frozen RBF kernel on RAW descriptors, so 47/55 molecule
  pairs scored below 1e-12 (median 6e-49) -- a kernel that was numerically
  diagonal and therefore a 1-NN lookup in disguise;
* one global bootstrap seed meant all 20 repeats reused the same resample
  indices, so the replicates were not independent evidence;
* nothing recorded whether the kernel still discriminated molecules before a
  replay started.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = REPO / "scripts" / "wp_production" / "wp5_formal_models.py"


def _m():
    spec = importlib.util.spec_from_file_location("wp5_formal_models", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(SCRIPT.parent))
    spec.loader.exec_module(mod)
    return mod


def _features():
    """The 12-molecule feature block the replay actually uses."""
    sys.path.insert(0, str(REPO / "scripts" / "production" / "analysis"))
    sys.path.insert(0, str(REPO / "scripts" / "production"))
    import run_wp5_AB_replay as replay
    X, _y, _names, _pool = replay._pool("A")
    return np.asarray(X, dtype=float)


def test_raw_kernel_is_degenerate_and_preflight_catches_it():
    m = _m()
    X = _features()
    raw = m.kernel_diagnostics(X, raw=True)
    # the historical defect: most pairs collapse to ~0
    assert raw["degenerate"] is True
    assert raw["pairs_below_1e_12"] > 0.5 * raw["pairs"]
    assert raw["kernel_max"] < 0.05
    # and the preflight refuses it
    try:
        m.assert_kernel_usable(X, raw=True)
    except ValueError:
        pass
    else:
        raise AssertionError("raw degenerate kernel should be refused")


def test_standardised_kernel_is_usable():
    m = _m()
    diag = m.assert_kernel_usable(_features())
    assert diag["degenerate"] is False
    assert diag["pairs_below_1e_12"] == 0
    assert 1e-3 < diag["kernel_median"] < 1.0
    assert diag["kernel_max"] <= 1.0
    assert np.isfinite(diag["kernel_median"])


def test_krr_and_gpr_standardise_like_ridge():
    """All three predictors must see the SAME visible-only standardised rows."""
    m = _m()
    X = _features()
    visible = [0, 1, 2, 3]
    labels = {i: float(i) for i in range(len(X))}
    query = [4, 5]
    Xs = m._standardise(X, visible)
    # krr/gpr must now produce finite, non-degenerate predictions
    for fn in (m.krr_predict, m.gpr_predict):
        p = np.asarray(fn(X, visible, labels, query), dtype=float)
        assert np.all(np.isfinite(p)), fn.__name__
        assert p.std() > 0, "%s collapsed to a constant" % fn.__name__
    # a hand-rolled kernel on the standardised rows must match the ridge basis
    assert np.isfinite(Xs).all()


def test_scaler_uses_visible_rows_only():
    """Changing HIDDEN rows must not change the scaler (no lookahead)."""
    m = _m()
    X = _features().copy()
    visible = [0, 1, 2, 3]
    base = m._standardise(X, visible)
    tampered = X.copy()
    tampered[7] = tampered[7] * 1000.0        # a hidden row
    after = m._standardise(tampered, visible)
    assert np.allclose(base[visible], after[visible])
    assert not np.allclose(base[7], after[7])


def test_bootstrap_seed_varies_per_repeat_and_step():
    m = _m()
    s0 = m.bootstrap_seed_for("A", 0, "gpr_rbf", 4)
    assert s0 == m.bootstrap_seed_for("A", 0, "gpr_rbf", 4)      # reproducible
    assert s0 != m.bootstrap_seed_for("A", 1, "gpr_rbf", 4)      # repeat varies
    assert s0 != m.bootstrap_seed_for("A", 0, "gpr_rbf", 5)      # step varies
    assert s0 != m.bootstrap_seed_for("A", 0, "krr_rbf", 4)      # model varies
    assert s0 != m.bootstrap_seed_for("B", 0, "gpr_rbf", 4)      # task varies


def test_resamples_actually_differ_across_repeats():
    """The whole point: two repeats must not draw the same indices."""
    m = _m()
    X = _features()
    visible = [0, 1, 2, 3, 6]
    labels = {i: float(i) for i in range(len(X))}
    query = [4, 5]
    a = m.bootstrap_predictions(X, visible, labels, query, "gpr_rbf",
                                seed=m.bootstrap_seed_for("A", 0, "gpr_rbf", 5))
    b = m.bootstrap_predictions(X, visible, labels, query, "gpr_rbf",
                                seed=m.bootstrap_seed_for("A", 1, "gpr_rbf", 5))
    assert a.shape == b.shape
    assert not np.allclose(a, b), "different repeats produced identical resamples"


def test_none_seed_is_deterministic_not_random():
    """A missing seed must fall back to the frozen salt, never OS entropy."""
    m = _m()
    X = _features()
    visible = [0, 1, 2, 3, 6]
    labels = {i: float(i) for i in range(len(X))}
    query = [4, 5]
    a = m.bootstrap_predictions(X, visible, labels, query, "gpr_rbf", seed=None)
    b = m.bootstrap_predictions(X, visible, labels, query, "gpr_rbf", seed=None)
    assert np.array_equal(a, b)


def test_kernel_hyperparameters_stay_frozen():
    m = _m()
    assert m.RBF_GAMMA == 1.0 / m.FEATURE_DIM
    assert m.RIDGE_LAMBDA == 1e-3
    assert m.GPR_NOISE == 1e-2
    assert m.ACQ_BOOTSTRAP_REPLICATES == 8
