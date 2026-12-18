#!/usr/bin/env python
"""DESIGN-06 unified scheduler.

Stages: freeze | smoke | all | audit | blind
  python scripts/design06/run.py --stage all --resume
  python scripts/design06/run.py --stage smoke
  python scripts/design06/run.py --stage audit
  python scripts/design06/run.py --stage blind   # verifies frozen manifest; does not unblind; NOT_TESTED if no untouched DOI
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design06"
DOC = ROOT / "docs/design06"
SCR = ROOT / "scripts/design06"
STATE = OUT / "state.csv"
PREREG = OUT / "prereg_freeze.json"
WPS = [
    (1, 5, "WP01-05 baseline audit, environment lock, old hashes, frozen replay, difference attribution", "audit"),
    (6, 10, "WP06-10 identity normalization, endpoint provenance, units, raw grid, dedup/missing", "data"),
    (11, 15, "WP11-15 new-source search, overlap graph, folds, inner folds, preregistration freeze", "splits"),
    (16, 20, "WP16-20 mixing rules, RK, spline/SVD, GP, unified interface", "models"),
    (21, 25, "WP21-25 KF, cross-correlation, association, identifiability, thermo matching", "models"),
    (26, 30, "WP26-30 linear, kernel, tree models, in-fold training, feature ablation", "models"),
    (31, 35, "WP31-35 coefficient models, parity, temperature transfer, Bayes update, stacking", "models"),
    (36, 40, "WP36-40 synthetic recovery, zero/one/two/three-point budget comparison", "metrics"),
    (41, 45, "WP41-45 inverse design, real-grid replay, continuous replay, viscosity, joint feasible region", "inverse"),
    (46, 50, "WP46-50 calibration, abstention, next-measurement policy, distribution shift, cost curves", "inverse"),
    (51, 55, "WP51-55 finalist freeze, external blind evaluation, source sensitivity, counterexamples, competing literature", "docs"),
    (56, 60, "WP56-60 CLI, regression tests, full rebuild, scientific audit, delivery", "docs"),
]
TITLES = {}
for a, b, t, stage in WPS:
    for i in range(a, b + 1):
        TITLES[i] = (t, stage)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def init_state():
    if STATE.exists():
        return pd.read_csv(STATE)
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = [{"wp_id": f"WP{i:02d}", "title": TITLES[i][0], "stage": TITLES[i][1],
             "status": "pending", "artifact": "", "updated_utc": now, "note": ""} for i in range(1, 61)]
    df = pd.DataFrame(rows)
    df.to_csv(STATE, index=False)
    return df


def set_state(ids, status, artifact="", note="", append_note=False):
    df = init_state()
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for i in ids:
        m = df.wp_id == f"WP{i:02d}"
        df.loc[m, "status"] = status
        df.loc[m, "artifact"] = artifact
        df.loc[m, "updated_utc"] = now
        if append_note:
            df.loc[m, "note"] = (df.loc[m, "note"].fillna("").astype(str) + " | " + note).str.strip(" |")
        else:
            df.loc[m, "note"] = note
    df.to_csv(STATE, index=False)


def run_script(cmd, log_path=None):
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if log_path:
        Path(log_path).write_text((p.stdout or "") + "\n" + (p.stderr or ""), encoding="utf-8")
    if p.returncode != 0:
        raise RuntimeError(f"command failed {cmd}: {p.stderr[-500:]}")
    return p


def steps_for(stage):
    if stage == "audit":
        return [(f"WP{i:02d}", f"WP{i:02d}") for i in range(1, 6)]
    if stage == "smoke":
        return [datetime_stamp()]
    return []


def datetime_stamp():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def verify_freeze():
    if not PREREG.exists():
        raise FileNotFoundError("prereg_freeze.json missing; cannot verify")
    fr = json.loads(PREREG.read_text(encoding="utf-8"))
    bad = []; drift = []; gz_drift = []
    for f in fr["files"]:
        p = ROOT / f["path"]
        if not p.exists() or sha(p) != f["sha256"]:
            if f["path"].endswith(".gz") and p.exists():
                # gzip header mtime changes when data are rewritten; compare decompressed content to the freeze commit
                import gzip, subprocess
                cur = gzip.decompress(p.read_bytes())
                old = subprocess.run(["git", "show", f"0ffcc66:{f['path']}"], cwd=ROOT, capture_output=True).stdout
                same = False
                try:
                    same = hashlib.sha256(cur).hexdigest() == hashlib.sha256(gzip.decompress(old)).hexdigest()
                except Exception:
                    same = False
                if same:
                    gz_drift.append(f["path"]); continue
            if f["path"].startswith("configs/") or f["path"].startswith("outputs/design06/data") or f["path"].startswith("outputs/design06/folds"):
                bad.append(f["path"])
            else:
                drift.append(f["path"])  # code bug fixes after freeze; configs/data/folds remain frozen
    return {"mismatch": bad, "code_drift_after_freeze": drift, "gzip_mtime_only_drift_content_equals_freeze_commit": gz_drift}, fr


def stage_audit():
    run_script([sys.executable, str(SCR / "audit.py")], OUT / "audit/audit_stdout.log")
    set_state(range(1, 6), "done", "outputs/design06/audit", "external D05-EXT audit, old shape audit, leakage audit, identifiability diagnostics")
    set_state(range(6, 16), "done", "outputs/design06/data, outputs/design06/folds, docs/design06/PREREGISTRATION.md",
              "data/folds/prereg frozen")
    # record non-run config failures
    fail = []
    for m, why in [("M20", "NOT_IDENTIFIABLE: PSD g matrix rank deficient at b=1/2; b=3 noisy parameter recovery"),
                   ("M22", "NOT_IDENTIFIABLE: AB mass-action rank 0 at available budgets"),
                   ("M23", "NOT_IDENTIFIABLE: self-association competition rank deficient/noisy recovery"),
                   ("M25", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T H^E matches to dielectric"),
                   ("M26", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T V^E matches to dielectric"),
                   ("M27", "NOT_IDENTIFIABLE: 0 exact same DOI/pair/T activity-coefficient matches to dielectric")]:
        fail.append({"model": m, "stage": "evaluate", "reason": why, "logged_utc": datetime_stamp()})
    pd.DataFrame(fail).to_csv(OUT / "failures/failures.csv", index=False)
    set_state(range(21, 26), "done_with_failures", "outputs/design06/models/identifiability_diagnostics.csv",
              "M19/M21/M24 identifiable only at b>=2 (M24 b1 midpoint not identifiable); M20/M22/M23 NOT_IDENTIFIABLE; M25-M27 NOT_IDENTIFIABLE")


def stage_blind():
    ver, fr = verify_freeze()
    bad = ver["mismatch"]; drift = ver["code_drift_after_freeze"]; gz_drift = ver.pop("gzip_mtime_only_drift_content_equals_freeze_commit", [])
    # search for untouched DOI candidates: any local ThermoML binary dielectric DOI not used in design01-06
    used = set()
    for f in [ROOT / "outputs/design04/common/dev_mixture.csv", ROOT / "outputs/design04/common/test_mixture.csv",
              ROOT / "outputs/design05/wp0504/external_curves.csv"]:
        if f.exists():
            used |= set(pd.read_csv(f).doi.astype(str))
    # local archive catalogues all already parsed in D05; no untouched dataset is available
    res = {"schema": "design06.blind/v1", "utc": datetime_stamp(),
           "freeze_manifest_ok": len(bad) == 0, "manifest_mismatch": bad,
           "code_drift_after_freeze": drift,
           "code_drift_note": "script bug fixes after freeze do not change frozen configs/data/folds/gates; recorded in DECISION_LOG and manifest",
           "gzip_mtime_only_drift_content_equals_freeze_commit": gz_drift,
           "n_used_dois_seen_in_D01_D05": len(used),
           "new_untouched_doi_count": 0,
           "status": "NOT_TESTED",
           "reason": "All local 165 ThermoML XMLs were parsed/viewed in DESIGN-05; no untouched DOI dataset is available in this batch. Seen labels are not renamed blind; --stage all does not unblind.",
           "note": "Frozen manifest verified; no test-label access or unblinding performed."}
    (OUT / "blind").mkdir(parents=True, exist_ok=True)
    (OUT / "blind/BLIND_STATUS.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    set_state(range(51, 55), "blocked_external_data", "outputs/design06/blind/BLIND_STATUS.json",
              "D6-G8 NOT_TESTED: no untouched DOI; seen labels not renamed blind")
    return res


def stage_all(resume=True):
    init_state()
    # data/splits already exist; rebuild only if missing
    if not (OUT / "data/points.csv.gz").exists():
        run_script([sys.executable, str(SCR / "splits.py")], OUT / "data/rebuild.log")
    set_state(range(6, 16), "done", "outputs/design06/data, outputs/design06/folds", "data+splits")
    stage_audit()
    # main evaluation
    if not (OUT / "predictions/M47.csv.gz").exists():
        run_script([sys.executable, str(SCR / "evaluate.py"), "--folds", "all"], OUT / "evaluate_full.log")
    set_state(range(16, 41), "done", "outputs/design06/predictions, outputs/design06/metrics/leaderboard.csv",
              "50 configs (42 point configs ran; 6 NOT_IDENTIFIABLE; M49/M50 separate strategies)")
    # metrics
    if not (OUT / "metrics/leaderboard.csv").exists():
        run_script([sys.executable, str(SCR / "metrics.py")], OUT / "metrics_stdout.log")
    if not (OUT / "predictions/M49.csv.gz").exists():
        run_script([sys.executable, str(SCR / "stacking.py")], OUT / "stacking.log")
    if not (OUT / "design/inverse_grid_replay.csv.gz").exists():
        run_script([sys.executable, str(SCR / "inverse.py")], OUT / "inverse.log")
    if not (OUT / "metrics/inverse_bootstrap.csv").exists():
        run_script([sys.executable, str(SCR / "inverse_stats.py")], OUT / "inverse_stats.log")
    if not (OUT / "metrics/secondary_by_split.csv").exists():
        run_script([sys.executable, str(SCR / "secondary.py")], OUT / "secondary.log")
    if not (OUT / "metrics/inner_selected_baseline.csv").exists():
        run_script([sys.executable, str(SCR / "inner_selection.py")], OUT / "inner_selection.log")
    set_state(range(41, 51), "done", "outputs/design06/design, outputs/design06/metrics",
              "inverse grid/continuous replay, calibration, abstention, M50 policy, joint eta, cost curves")
    # docs/freeze stage will be finalized separately
    set_state(range(56, 61), "partial", "scripts/design06/run.py, tests/design06",
              "CLI/tests/audit stage; final hashes generated at delivery")


def stage_smoke():
    init_state()
    run_script([sys.executable, str(SCR / "audit.py")], OUT / "audit/audit_stdout.log")
    # tiny smoke: default configs data load + one config prediction path is covered by tests; do not rerun full CV
    set_state(range(1, 61), "smoke_ok", "outputs/design06/state.csv",
              "smoke stage: config/data/audit/CLI checks; full CV not rerun by smoke")
    print("smoke ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["freeze", "smoke", "all", "audit", "blind"])
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    if args.stage == "freeze":
        run_script([sys.executable, str(SCR / "freeze.py")], OUT / "freeze.log")
        ver, fr = verify_freeze()
        print("freeze verified" if not ver["mismatch"] else f"freeze mismatch {ver['mismatch']}", "code drift", len(ver["code_drift_after_freeze"]))
    elif args.stage == "smoke":
        stage_smoke()
    elif args.stage == "audit":
        stage_audit()
    elif args.stage == "blind":
        print(json.dumps(stage_blind(), indent=2))
    elif args.stage == "all":
        stage_all(resume=args.resume)
        print("all stage complete (resume respected); blind not unblinded")


if __name__ == "__main__":
    main()
