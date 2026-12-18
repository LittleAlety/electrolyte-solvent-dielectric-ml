"""A/B target pool: 12 molecules per task, final labels, honest provenance."""
import csv
import importlib.util
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = REPO / "scripts" / "wp_production" / "build_wp5_target_pool.py"


def _m():
    spec = importlib.util.spec_from_file_location("build_wp5_target_pool", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(SCRIPT.parent))
    spec.loader.exec_module(module)
    return module


def test_both_tasks_have_twelve_molecule_rows():
    m = _m()
    rows = m.build_rows()
    per = {}
    for r in rows:
        per.setdefault(r["task"], []).append(r["name"])
    assert sorted(per) == ["A", "B"]
    assert len(per["A"]) == 12 and len(set(per["A"])) == 12
    assert len(per["B"]) == 12 and len(set(per["B"])) == 12


def test_labels_come_from_the_final_production_ledger():
    m = _m()
    rows = m.build_rows()
    # cross-check one row against the labels CSV directly
    labels = list(csv.DictReader(m.LABELS.open(encoding="utf-8")))
    by = {(r["name"], r["state"]): r for r in labels}
    row = next(r for r in rows if r["task"] == "A" and r["name"] == "EC")
    g_hi = float(by[("EC", "M_plus")]["g_ensemble_eh"])
    g_lo = float(by[("EC", "M")]["g_ensemble_eh"])
    expect = (g_hi - g_lo) * m.EH_TO_EV
    got = float(row["label_S_f_ev"])
    assert abs(got - expect) < 1e-9


def test_acceptance_provenance_is_kept_never_dropped(monkeypatch, tmp_path):
    """Non-accepted rows stay in the pool with their status visible.

    The real ledger now reads 48/48 accepted, so there is no longer a natural
    non-complete row to inspect.  The rule still has to hold, so it is pinned on
    a SYNTHETIC ledger: one free leg turned ``limited`` must produce a kept row
    whose ``qc_complete_pair`` is False and whose admission columns show it.
    """
    m = _m()
    labels = list(csv.DictReader(m.LABELS.open(encoding="utf-8")))
    for r in labels:
        if r["name"] == "DMC" and r["state"] == "M":
            r["acceptance_status"] = "limited"
    synth = tmp_path / "labels.csv"
    with synth.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(labels[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(labels)
    monkeypatch.setattr(m, "LABELS", synth)

    rows = m.build_rows()
    kept = [r for r in rows if r["name"] == "DMC"]
    assert kept, "the affected molecule must NOT be dropped from the pool"
    b_row = next(r for r in rows if r["task"] == "B" and r["name"] == "DMC")
    assert b_row["qc_complete_pair"] == "False"
    assert "M=limited" in b_row["admission_statuses"]


def test_B_admission_requires_all_four_states(monkeypatch, tmp_path):
    """Li legs accepted but a free leg limited -> B must NOT be confirmatory."""
    m = _m()
    labels = list(csv.DictReader(m.LABELS.open(encoding="utf-8")))
    for r in labels:
        if r["name"] == "EC" and r["state"] == "M_plus":
            r["acceptance_status"] = "limited"
    synth = tmp_path / "labels.csv"
    with synth.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(labels[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(labels)
    monkeypatch.setattr(m, "LABELS", synth)

    rows = m.build_rows()
    a_row = next(r for r in rows if r["task"] == "A" and r["name"] == "EC")
    b_row = next(r for r in rows if r["task"] == "B" and r["name"] == "EC")
    assert a_row["qc_complete_pair"] == "False"
    assert b_row["qc_complete_pair"] == "False"
    # the Li-only view would have called B complete -- prove it is not used
    assert b_row["hi_acceptance"] == "accepted"
    assert b_row["lo_acceptance"] == "accepted"


def test_malformed_ledger_fails_closed(monkeypatch, tmp_path):
    """Duplicate rows / NaN / missing state must refuse, never emit a pool."""
    m = _m()
    good = list(csv.DictReader(m.LABELS.open(encoding="utf-8")))
    fields = list(good[0].keys())

    cases = {
        "duplicate": good + [dict(good[0])],
        "nan": [{**r, "g_ensemble_eh": "nan"} if i == 0 else r
                for i, r in enumerate(good)],
        "missing_state": [r for r in good
                          if not (r["name"] == "AN" and r["state"] == "M_plus")],
    }
    for label, rows in cases.items():
        synth = tmp_path / ("%s.csv" % label)
        with synth.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        monkeypatch.setattr(m, "LABELS", synth)
        try:
            m.build_rows()
        except SystemExit:
            continue
        raise AssertionError("%s ledger should have been refused" % label)


def test_pool_label_is_not_the_legacy_demo():
    m = _m()
    rows = m.build_rows()
    assert all(r["pool_label"] == "wp5_AB_target_pool_v2" for r in rows)
    # and the two pools must never be confused:
    assert m.OUT_CSV.name == "target_pool_AB.csv"


def test_check_is_read_only_and_detects_drift(tmp_path, monkeypatch):
    """``--check`` must never write, and must refuse a tampered pool.

    (2026-12-11, audit F-A3) This used to tamper with the REAL committed
    blind_replay/target_pool_AB.csv and restore it in a finally block.  The bytes
    came back identical, but the file's mtime was altered -- i.e. the read-only
    guarantee was broken at the metadata level by the very test that asserts it.
    Work on a tmp copy instead; the real artifact is never opened for writing.
    """
    m = _m()
    if not m.DEFAULT_OUT_CSV.is_file():
        return
    copy = tmp_path / "target_pool_AB.csv"
    idx = tmp_path / "target_pool_AB_index.json"
    copy.write_bytes(m.DEFAULT_OUT_CSV.read_bytes())
    if m.DEFAULT_OUT_INDEX.is_file():
        idx.write_bytes(m.DEFAULT_OUT_INDEX.read_bytes())
    monkeypatch.setattr(m, "target_pool_paths",
                        lambda run_root=None: {"dir": tmp_path, "csv": copy,
                                               "index": idx})
    before = copy.read_bytes()
    assert m.main(["--check"]) == 0
    assert copy.read_bytes() == before
    copy.write_bytes(before + b"tampered\n")
    assert m.main(["--check"]) == 1
    copy.write_bytes(before)
    assert m.main(["--check"]) == 0
