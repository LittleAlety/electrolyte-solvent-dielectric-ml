#!/usr/bin/env python
"""DESIGN-07 unified scheduler: smoke | prepare | fit | inverse | audit | all | blind (+ --resume)."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design07"
PY = sys.executable
SCR = ROOT / "scripts/design07"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def run(cmd):
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"failed {cmd}: {p.stderr[-800:]}")
    return p.stdout


def verify_prereg():
    fr = json.loads((OUT / "prereg_freeze.json").read_text(encoding="utf-8"))
    bad = [f["path"] for f in fr["files"] if not (ROOT / f["path"]).exists() or sha(ROOT / f["path"]) != f["sha256"]]
    return bad, fr


def stage_smoke():
    sys.path.insert(0, str(SCR))
    import core as C
    curves, pts, folds = C.load()
    z = C.g_lambda([2.0, 10.0], 0.0); y = C.inv_g_lambda(z, 0.0)
    assert abs(y[0] - 2.0) < 1e-12 and abs(y[1] - 10.0) < 1e-12
    print("smoke ok", len(curves), len(pts), curves.fold.value_counts().to_dict())


def stage_prepare():
    run([PY, str(SCR / "pipeline.py"), "--stage", "prepare"])


def stage_fit():
    run([PY, str(SCR / "pipeline.py"), "--stage", "fit"])


def stage_inverse():
    run([PY, str(SCR / "pipeline.py"), "--stage", "inverse"])


def stage_audit():
    run([PY, str(SCR / "audit.py")])


def stage_blind():
    bad, fr = verify_prereg()
    # no unblinding; only verify manifest and count seen DOIs
    seen = 0
    for f in ["outputs/design04/common/dev_mixture.csv", "outputs/design04/common/test_mixture.csv",
              "outputs/design05/wp0504/external_curves.csv"]:
        p = ROOT / f
        if p.exists():
            seen += pd.read_csv(p).doi.nunique()
    lock = json.loads((ROOT / "outputs/design06_1/D7_INPUT_LOCK.json").read_text(encoding="utf-8"))
    bad_lock = [f["path"] for f in lock["files"] if not (ROOT / f["path"]).exists() or sha(ROOT / f["path"]) != f["sha256_bytes"]]
    res = {"schema": "design07.blind/v1", "utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "prereg_manifest_ok": len(bad) == 0, "manifest_mismatch": bad,
           "d7_input_lock_ok": len(bad_lock) == 0, "input_lock_mismatch": bad_lock,
           "new_untouched_doi_count": 0, "status": "NOT_TESTED",
           "reason": "all D01-D06 DOIs already viewed; no new untouched DOI in this batch; no prospective experiment; seen labels not renamed blind",
           "note": "--stage blind verifies registration/hashes and does not unblind; --stage all never calls blind"}
    (OUT / "blind").mkdir(parents=True, exist_ok=True)
    (OUT / "blind/BLIND_STATUS.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=2))


def stage_all(resume=True):
    need = lambda p: (not resume) or (not (OUT / p).exists())
    if need("data/prepare_summary.json"):
        stage_prepare()
    if need("predictions/forward_boxcox.csv.gz"):
        stage_fit()
    if need("metrics/h701_contrast.json"):
        stage_inverse()
    if need("metrics/audit_equivalence.json"):
        stage_audit()
    print("all stage complete (resume respected); blind not triggered")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["smoke", "prepare", "fit", "inverse", "audit", "all", "blind"])
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    if args.stage == "smoke": stage_smoke()
    elif args.stage == "prepare": stage_prepare()
    elif args.stage == "fit": stage_fit()
    elif args.stage == "inverse": stage_inverse()
    elif args.stage == "audit": stage_audit()
    elif args.stage == "blind": stage_blind()
    elif args.stage == "all": stage_all(resume=args.resume)


if __name__ == "__main__":
    main()
