"""A/B acceptance replay: paired seeds, measured costs, honest stop budgets."""
import csv
import importlib.util
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = REPO / "scripts" / "wp_production" / "run_wp5_AB_replay.py"
POOL = REPO / "outputs" / "physics_completion" / "active_learning" / "blind_replay" / "target_pool_AB.csv"


def _m():
    spec = importlib.util.spec_from_file_location("run_wp5_AB_replay", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(SCRIPT.parent))
    spec.loader.exec_module(module)
    return module


def test_acceptance_pools_are_the_qc_complete_subset():
    """v3.0 §13.2: confirmatory pools hold ONLY qc-complete pairs (A=6, B=5
    today); the restricted rows stay in target_pool_AB.csv, never here."""
    m = _m()
    XA, yA, nA, _ = m._pool("A")
    XB, yB, nB, _ = m._pool("B")
    # pools grow as recovery turns states accepted; only the
    # containment and non-emptiness are invariant
    assert len(yA) >= 6 and len(yB) >= 5
    assert yB <= yA, "B must be a subset of A"


def test_task_b_carries_the_free_label_cost():
    """B's free-label cost is paid ONCE as a full-pool prerequisite.

    Plan item 6: "B若事先拥有全池12分子的free标签，就必须支付这12个free标签的
    前置成本；不能只给后来查询的Li候选附带free成本."  So:
      * the prerequisite covers all 12 molecules x (M_tzvpd + M_plus);
      * a B query adds only its Li legs (A query = its free pair).

    (2026-12-11) ``prereq`` is now ``None`` while any free leg is ``incomplete``
    (DEC M_plus / LiM_plus have only the HPC segment measured).  The LEG COUNT is
    still 24 and the MISSING status is the honest answer -- the old assertion
    ``prereq > 0`` only held because the code silently used the partial value.
    """
    m = _m()
    legs, prereq = m.prerequisite_cost("B")
    assert legs == 24
    basis_b, cost_b = m._query_cost("B", "EC")
    li = m._leg_cost("EC", "LiM_plus") + m._leg_cost("EC", "LiM_2plus")
    assert abs(cost_b - li) < 1e-6          # no free legs recharged per query
    # the prerequisite is what makes B expensive -- not the per-query markup
    names = {r["name"] for r in m._read(m.POOL) if r.get("task") == "B"}
    free_costs = [m._leg_cost(n, "M_tzvpd") for n in names] + \
                 [m._leg_cost(n, "M_plus") for n in names]
    if any(c is None for c in free_costs):
        assert prereq is None, "incomplete free legs must keep the total MISSING"
    else:
        assert prereq is not None and abs(prereq - sum(free_costs)) < 1e-6


def test_cost_is_measured_never_assumed():
    """No ASSUMED_CONSTANT may leak into the A/B tables."""
    m = _m()
    if m.OUT_SUM.is_file():
        rows = list(csv.DictReader(m.OUT_SUM.open(encoding="utf-8")))
        assert rows
        assert all(r["cumulative_cost_status"].startswith("measured_cost_ledger")
                   for r in rows)
        assert all(float(r["cumulative_core_hours_measured"]) >= 0 for r in rows)


def test_paired_initial_set_shared_by_all_four_baselines():
    m = _m()
    X, y, names, _ = m._pool("A")
    from wp5_replay_contract import initial_visible
    vis = initial_visible("AB|A", 0, 12, 4)
    assert len(vis) == 4 and vis == tuple(sorted(vis))
    # the same set comes back for every strategy at the same task+repeat
    for _ in range(4):
        assert initial_visible("AB|A", 0, 12, 4) == vis


def test_stop_budget_is_joint_and_honest():
    """v3.0 §13.4: >=16 repeats must succeed at BOTH consecutive points
    (intersection), and a pool too small for two non-exhausted points is
    blocked_target_pool -- a different honest statement from not_reached."""
    m = _m()
    if not m.OUT_END.is_file():
        return
    for r in csv.DictReader(m.OUT_END.open(encoding="utf-8")):
        assert r["pool_label"] == "wp5_AB_acceptance_replay"
        assert r["mean_is"] == "descriptive_statistic_not_stop_budget"
        if r["stop_budget_n_T"]:
            assert r["stop_budget_status"] == "computed"
            assert r["stop_budget_n_T"].isdigit()
        else:
            assert r["stop_budget_status"] in ("not_reached_within_pool",
                                              "blocked_target_pool")


def test_acquirer_blindness_negative_test():
    """Injecting the hidden labels must trip the structural assert."""
    m = _m()
    import random as _rnd
    feats = [[0.0], [1.0], [2.0], [3.0], [4.0]]
    acq = m.Acquirer(feats, [0, 1], [10.0, 11.0], "random", _rnd.Random(0))
    acq.y_all = [10.0, 11.0, 12.0, 13.0, 14.0]
    try:
        acq._assert_blind()
        raised = False
    except AssertionError:
        raised = True
    assert raised


def test_check_is_read_only_and_detects_drift(tmp_path, monkeypatch):
    """``--check`` must never write, and must REFUSE a stale run.

    (2026-12-11, audit F-A3) This used to tamper with the REAL committed
    blind_replay/AB_round_summary.csv and restore it in a finally block.  Bytes
    were restored but the mtime was not -- the test broke the very read-only
    guarantee it asserts.  All work now happens on tmp copies.
    """
    m = _m()
    real = m.output_paths("knn_v1")
    if not real["summary"].is_file():
        return
    tmp = tmp_path / "knn_v1"
    tmp.mkdir()
    for key in ("candidates", "summary", "endpoints", "index"):
        src = real[key]
        if src.is_file():
            (tmp / src.name).write_bytes(src.read_bytes())
    monkeypatch.setattr(m, "output_paths",
                        lambda acq_version=None, run_root=None: {
                            "dir": tmp,
                            "candidates": tmp / "AB_candidate_rounds.csv",
                            "summary": tmp / "AB_round_summary.csv",
                            "endpoints": tmp / "AB_axis_endpoint.csv",
                            "index": tmp / "AB_index.json"})
    summary = tmp / "AB_round_summary.csv"
    before = summary.read_bytes()
    rc = m.check(20, "knn_v1")
    assert summary.read_bytes() == before, "--check must never write"
    summary.write_bytes(before + b"tampered\n")
    try:
        assert m.check(20, "knn_v1") == 1
        assert summary.read_bytes() == before + b"tampered\n"
    finally:
        summary.write_bytes(before)
    if rc == 0:
        assert m.check(20, "knn_v1") == 0
