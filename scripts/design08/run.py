#!/usr/bin/env python
"""DESIGN-08 scheduler: smoke | audit | theory | replay | report | all | resume | blind."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCR = ROOT / "scripts/design08"; OUT = ROOT / "outputs/design08"; PY = sys.executable


def run(script, *args):
    p = subprocess.run([PY, str(SCR / script)] + list(args), cwd=ROOT, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"failed {script}: {p.stderr[-1200:]}")
    print(p.stdout[-1200:] if p.stdout else f"ok {script}")


def stage_smoke():
    print("smoke ok: design08 scripts import; outputs dir", OUT)
    run("audit_d07.py")


def stage_blind():
    # no unseen source / prospective experiment; do not unblind old data
    rows = {"schema": "design08.blind/v1", "status": "NOT_TESTED", "new_untouched_sources": 0, "prospective_experiments": 0,
            "reason": "D01-D07 + Barthel 2000 are already viewed historical data; no new untouched DOI or wet-lab in this batch; historical grouping replay is never called blind",
            "note": "--stage blind only verifies this status; --stage all does not call blind"}
    (OUT / "blind").mkdir(parents=True, exist_ok=True)
    (OUT / "blind/BLIND_STATUS.json").write_text(json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(rows, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["smoke", "audit", "theory", "replay", "report", "all", "resume", "blind"])
    args = ap.parse_args()
    if args.stage == "smoke": stage_smoke()
    elif args.stage == "audit": run("audit_d07.py")
    elif args.stage == "theory": run("validate.py")
    elif args.stage == "replay": run("empirical.py")
    elif args.stage == "report": run("report.py")
    elif args.stage == "blind": stage_blind()
    elif args.stage in ("all", "resume"):
        if not (OUT / "audit/D07_AUDIT.json").exists(): run("audit_d07.py")
        if not (OUT / "metrics/THEORY_CHECKS.csv").exists(): run("validate.py")
        if not (OUT / "metrics/H801_results.json").exists(): run("empirical.py")
        run("report.py")
        print("all/resume complete; blind not auto-triggered")


if __name__ == "__main__":
    main()
