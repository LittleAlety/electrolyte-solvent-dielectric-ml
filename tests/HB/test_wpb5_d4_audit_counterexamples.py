"""Member C / t47 counterexample tests for WPB5 D3.1 + D4.

Six classes of failure the D4 layout must catch, written as independent
counterexamples rather than restatements of the producers' own claims:

1. HISTORICAL ISOLATION -- a new run root must never resolve onto, or write
   into, the historical ``blind_replay/`` or ``blind_replay_model_v2/``.
2. MANIFEST -- a changed input, a hash mismatch, or a missing model/protocol
   field must all make the check FAIL (a silent pass is the failure mode).
3. READ-ONLY -- ``--check`` / ``--check-run`` must leave bytes, mtime, size and
   file count exactly unchanged.
4. DATA ISOLATION -- ``learner_view/`` must carry no truth column, and the
   Acquirer must be structurally unable to hold the full label vector.
5. COST PROPAGATION -- DEC's incomplete legs keep the total MISSING; the HPC
   partial lives in its own field; task B's 24 prerequisite legs are paid once.
6. VERSION ISOLATION -- knn_v1 and model_v2 manifests differ, share the target
   pool hash, and resolve to independent output directories.

Every test operates on a tmp copy (or pure functions); none writes to
``outputs/``.  Run with the system python (the venv lacks scipy/yaml):

    python -m pytest -q tests/test_wpb5_d4_audit_counterexamples.py
"""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PROD = REPO / "scripts" / "production" / "analysis"
RUN_ROOT = (REPO / "outputs" / "physics_completion" / "active_learning"
            / "wpb5_full12_20261211")
BLIND = REPO / "outputs" / "physics_completion" / "active_learning" / "blind_replay"
BLIND_V2 = (REPO / "outputs" / "physics_completion" / "active_learning"
            / "blind_replay_model_v2")


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, PROD / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(PROD))
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def replay():
    return _load("ab_audit", "run_wp5_AB_replay.py")


@pytest.fixture(scope="module")
def pool_mod():
    return _load("pool_audit", "build_wp5_target_pool.py")


@pytest.fixture
def run_root_copy(tmp_path):
    """A private copy of the D4 run root; the real one is never touched."""
    dst = tmp_path / "run_root"
    shutil.copytree(RUN_ROOT, dst)
    return dst


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _snapshot(root: Path) -> dict:
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            st = p.stat()
            out[p.relative_to(root).as_posix()] = (st.st_size, st.st_mtime_ns,
                                                   _sha(p))
    return out


def _manifest(root: Path) -> dict:
    return json.loads((root / "WPB5_FULL12_RUN_MANIFEST.json").read_text(encoding="utf-8"))


def _write_manifest(root: Path, doc: dict) -> None:
    (root / "WPB5_FULL12_RUN_MANIFEST.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- 1. isolation
def test_new_run_root_never_resolves_onto_the_historical_directories(replay):
    """A D4/D5/D6 run root must be disjoint from the two historical dirs."""
    for version in ("knn_v1", "model_v2"):
        paths = replay.output_paths(version, RUN_ROOT)
        d = paths["dir"]
        assert d == RUN_ROOT / version, d
        assert BLIND not in [d, *d.parents], (version, d)
        assert BLIND_V2 not in [d, *d.parents], (version, d)
        for key in ("candidates", "summary", "endpoints", "index"):
            assert paths[key].parent == d


def test_historical_tables_are_byte_identical_to_the_committed_blobs():
    """The control tables must not have been rewritten by any D3.1/D4 work."""
    import subprocess
    for rel in ("AB_round_summary.csv", "AB_candidate_rounds.csv",
                "AB_axis_endpoint.csv"):
        path = BLIND / rel
        tracked = subprocess.run(
            ["git", "show", "HEAD:outputs/physics_completion/active_learning/"
             "blind_replay/%s" % rel],
            cwd=REPO, capture_output=True)
        assert tracked.returncode == 0, rel
        assert _sha(path) == hashlib.sha256(tracked.stdout).hexdigest(), (
            "%s changed on disk relative to HEAD" % rel)


# ----------------------------------------------------------------- 2. manifest
def test_a_changed_input_makes_the_check_fail(pool_mod, run_root_copy):
    """Mutating a pinned input's bytes must be reported, not averaged away."""
    doc = _manifest(run_root_copy)
    # point one C_inputs entry at a private file, then change that file
    local = run_root_copy / "target_pool" / "target_pool_AB.csv"
    doc["C_inputs"][str(local)] = _sha(local)
    _write_manifest(run_root_copy, doc)
    ok = pool_mod.validate_run_root(run_root_copy)
    assert ok["overall"] == "PASS", ok["problems"]

    local.write_bytes(local.read_bytes() + b"# tampered\n")
    bad = pool_mod.validate_run_root(run_root_copy)
    assert bad["overall"] == "FAIL"
    assert any(c["id"] == "input_hashes" and not c["ok"] for c in bad["checks"])


def test_a_hash_mismatch_in_the_manifest_fails(pool_mod, run_root_copy):
    doc = _manifest(run_root_copy)
    first = sorted(doc["C_inputs"])[0]
    doc["C_inputs"][first] = "0" * 64
    _write_manifest(run_root_copy, doc)
    res = pool_mod.validate_run_root(run_root_copy)
    assert res["overall"] == "FAIL"
    assert any("input_hashes" in p for p in res["problems"])


@pytest.mark.parametrize("missing", ["E_protocol", "executed_models",
                                     "hyperparameters"])
def test_a_missing_model_field_fails(pool_mod, run_root_copy, missing):
    doc = _manifest(run_root_copy)
    if missing == "executed_models":
        doc["E_protocol"].pop("executed_models")
    elif missing == "hyperparameters":
        doc["E_protocol"].pop("hyperparameters")
    else:
        doc.pop("E_protocol")
    _write_manifest(run_root_copy, doc)
    res = pool_mod.validate_run_root(run_root_copy)
    assert res["overall"] == "FAIL"
    assert any("protocol_frozen" in p for p in res["problems"]), res["problems"]


def test_check_run_reports_failure_on_a_drifted_version_protocol(replay, tmp_path):
    """--check-run must refuse a version manifest whose protocol drifted."""
    d = tmp_path / "rr" / "knn_v1"
    d.mkdir(parents=True)
    (d / "AB_index.json").write_text(json.dumps({
        "outputs": {"acquisition_version": "knn_v1", "is_control_directory": False},
        "protocol": {"rbf_gamma": 0.5},
        "inputs": {},
        "rows": {},
    }), encoding="utf-8")
    assert replay.run_manifest_problems("knn_v1", run_root=str(tmp_path / "rr"))


# ----------------------------------------------------------------- 3. read-only
def test_check_is_read_only_and_byte_identical(replay):
    """The historical --check must not write: bytes+mtime+size+count unchanged."""
    before = _snapshot(BLIND)
    rc = replay.check(replay.REPEATS)
    after = _snapshot(BLIND)
    assert rc in (0, 1)
    assert before == after, "check() wrote to the historical directory"


def test_check_run_is_read_only_on_a_private_copy(replay, run_root_copy):
    before = _snapshot(run_root_copy)
    rc = replay.check_run("knn_v1", run_root=str(run_root_copy))
    after = _snapshot(run_root_copy)
    assert rc in (0, 1)
    assert set(before) == set(after), "file count changed"
    assert before == after, "bytes/mtime/size changed"


def test_pool_check_is_read_only_on_a_private_copy(pool_mod, run_root_copy):
    before = _snapshot(run_root_copy)
    pool_mod.check(run_root=str(run_root_copy))
    assert before == _snapshot(run_root_copy)


# -------------------------------------------------------------- 4. isolation of truth
def test_learner_view_carries_no_truth_column():
    banned = {"true_ev", "true_label_ev", "label_S_f_ev", "label_S_Li_ev",
              "label_D_coord_ev"}
    for task in ("A", "B"):
        path = RUN_ROOT / "learner_view" / ("%s_features.csv" % task)
        header = path.read_text(encoding="utf-8").splitlines()[0].split(",")
        assert not (banned & set(header)), (task, header)
        assert header[0] == "name"
        assert len(header) == 13, header  # name + 12 label-free features


def test_truth_lives_only_in_evaluator_truth():
    for task in ("A", "B"):
        path = RUN_ROOT / "evaluator_truth" / ("%s_truth.csv" % task)
        header = path.read_text(encoding="utf-8").splitlines()[0].split(",")
        assert "true_label_ev" in header, (task, header)
        rows = list(csv.DictReader(path.open(encoding="utf-8")))
        assert len(rows) == 12
        assert all(r["true_label_ev"].strip() for r in rows)


def test_the_acquirer_cannot_hold_the_full_label_vector(replay):
    """Setting a full-label attribute must trip the structural guard."""
    import random as _random
    features = [[float(i), float(i % 3)] for i in range(6)]
    visible = [0, 1, 2]
    y_vis = [1.0, 2.0, 3.0]
    acq = replay.Acquirer(features, visible, y_vis, "random", _random.Random(0))
    assert len(acq.y_vis) == len(visible)
    with pytest.raises(AssertionError):
        acq.y_all = [0.0] * 6
        acq._assert_blind()
    # and a truncated visible label list is refused at construction
    with pytest.raises(AssertionError):
        replay.Acquirer(features, visible, y_vis[:2], "random", _random.Random(0))


def test_unqueried_candidates_carry_no_truth_value(replay, tmp_path):
    """In a run-root replay, unqueried candidates must have an EMPTY true_ev.

    ``isolate_truth`` is set by ``build()`` whenever ``run_root`` is given; this
    test exercises ``replay_one`` directly on a private run-root copy so the
    assertion is on actual rows, not on the source text.
    """
    root = tmp_path / "rr"
    shutil.copytree(RUN_ROOT, root)
    cand, _ = replay.replay_one(
        "A", "random", 0, replay.LEGACY_MODEL, "knn_v1",
        run_root=str(root), isolate_truth=True)
    assert cand, "the replay must produce candidate rows"
    queried = [r for r in cand if r["queried"] == "1"]
    unqueried = [r for r in cand if r["queried"] == "0"]
    assert queried and unqueried
    assert all(r["true_ev"].strip() for r in queried)
    assert all(r["true_ev"] == "" for r in unqueried), (
        "an unqueried candidate leaked its truth value")
    # and the non-isolated historical mode is genuinely different (control)
    cand_hist, _ = replay.replay_one("A", "random", 0, replay.LEGACY_MODEL,
                                     "knn_v1", isolate_truth=False)
    assert all(r["true_ev"].strip() for r in cand_hist
               if r["queried"] == "0")


# ----------------------------------------------------------------- 5. cost rules
def test_dec_incomplete_keeps_the_prerequisite_total_missing(replay):
    assert replay._leg_cost("DEC", "M_plus") is None
    assert replay._leg_cost("DEC", "LiM_plus") is None
    legs, hours = replay.prerequisite_cost("B")
    assert legs == 24, legs
    assert hours is None, "an incomplete leg must not be summed into a total"


def test_task_a_has_no_prerequisite(replay):
    assert replay.prerequisite_cost("A") == (0, 0.0)


def test_hpc_partial_stays_in_its_own_field():
    # (2026-12-11, audit F-A2) This summary was renamed from
    # dec_cost_reconciliation.csv to dec_cost_coverage_rows.csv so it no longer
    # shares a name with Member A's 15-column per-stage forensics table.
    rows = list(csv.DictReader(
        (RUN_ROOT / "cost_provenance" / "dec_cost_coverage_rows.csv")
        .open(encoding="utf-8")))
    dec = [r for r in rows if r["name"] == "DEC"]
    assert {r["state"] for r in dec} == {"M_plus", "LiM_plus"}
    for r in dec:
        assert r["cost_status"] == "incomplete"
        assert r["complete_total_core_hours"] == "", r
        assert r["known_hpc_partial_core_hours"].strip(), r
        assert r["reconciliation_note"] == "MISSING_COMPLETE_TOTAL"

    cov = json.loads((RUN_ROOT / "cost_provenance" / "cost_coverage.json")
                     .read_text(encoding="utf-8"))
    assert cov["b_prerequisite"]["total_core_hours"] == "MISSING"
    assert cov["b_prerequisite"]["legs"] == 24
    assert set(cov["missing_complete_total"]) == {"DEC|M_plus", "DEC|LiM_plus"}


def test_a_complete_ledger_still_yields_a_number(replay, tmp_path, monkeypatch):
    """Control: the same code returns a number when every leg is complete."""
    ledger = tmp_path / "ledger.csv"
    with (REPO / "outputs/physics_completion/cost/production_cost_ledger.csv"
          ).open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    fields = list(rows[0])
    for r in rows:
        r["cost_status"] = "complete"
        if not r["core_hours"].strip():
            r["core_hours"] = "1.0"
    with ledger.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    monkeypatch.setattr(replay, "COST", ledger)
    if hasattr(replay._leg_cost, "_cache"):
        del replay._leg_cost._cache
    legs, hours = replay.prerequisite_cost("B")
    assert legs == 24
    assert hours is not None and hours > 0


# --------------------------------------------------------------- 6. version split
def test_the_two_versions_have_distinct_manifests_but_one_pool(replay):
    knn = json.loads((BLIND / "AB_index.json").read_text(encoding="utf-8"))
    v2 = json.loads((BLIND_V2 / "AB_index.json").read_text(encoding="utf-8"))
    assert knn["outputs"]["acquisition_version"] == "knn_v1"
    assert v2["outputs"]["acquisition_version"] == "model_v2"
    # the same target pool feeding both is what makes the comparison valid
    def pool_hash(doc):
        hits = [h for k, h in doc["inputs"].items() if "target_pool_AB" in k]
        assert len(hits) == 1, hits
        return hits[0]
    assert pool_hash(knn) == pool_hash(v2)
    # but the output locations are disjoint
    assert replay.output_paths("knn_v1")["dir"] != replay.output_paths("model_v2")["dir"]
    assert replay.output_paths("knn_v1")["dir"] == BLIND
    assert replay.output_paths("model_v2")["dir"] == BLIND_V2


def test_unknown_acquisition_version_is_refused(replay):
    with pytest.raises(ValueError):
        replay.output_paths("model_v3")
