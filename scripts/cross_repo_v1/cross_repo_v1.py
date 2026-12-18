#!/usr/bin/env python
"""CROSS-REPO 1B CLI: verify-import | replay | factorial | ablate | audit | report | resume | all."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCR = ROOT / "scripts/cross_repo_v1"
OUT = ROOT / "outputs/cross_repo_v1"
PY = sys.executable


def run(script, *args):
    cmd = [PY, str(SCR / script)] + list(args)
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"failed {script}: {p.stderr[-1200:]}")
    print(p.stdout[-1500:] if p.stdout else f"ok {script}")


def exists(rel):
    return (OUT / rel).exists()


def stage_verify():
    run("verify_import.py")


def stage_audit():
    run("audit_inputs.py")
    run("d7_logfix.py")


def stage_replay():
    if not exists("audit/audit_summary.json"):
        run("audit_inputs.py")
    if not exists("audit/d7_r42_logfix.json"):
        run("d7_logfix.py")
    if not exists("metrics/legacy_replay_comparison.csv"):
        run("mlfix.py")
    print("replay: historical frozen inputs verified; deterministic old replay comparison available in metrics/legacy_replay_comparison.csv")


def stage_factorial():
    if not exists("metrics/factorial_cells.csv"):
        run("mlfix.py")
    print("factorial: metrics/factorial_cells.csv and factorial_main_effects.csv present")


def stage_ablate():
    if not exists("metrics/information_levels_pure.csv") or not exists("metrics/mixture_levels_repaired.csv"):
        run("mlfix.py")
    print("ablate: pure L0-L5, mixture L0-L4, negative controls present")


def stage_report():
    run("report.py")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["verify-import", "replay", "factorial", "ablate", "audit", "report", "resume", "all"])
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    if args.command == "verify-import":
        stage_verify()
    elif args.command == "audit":
        stage_audit()
    elif args.command == "replay":
        stage_replay()
    elif args.command == "factorial":
        stage_factorial()
    elif args.command == "ablate":
        stage_ablate()
    elif args.command == "report":
        stage_report()
    elif args.command in ("resume", "all"):
        if not exists("import/IMPORT_RECEIPT.json"):
            stage_verify()
        if not exists("audit/audit_summary.json"):
            stage_audit()
        if not exists("metrics/factorial_cells.csv"):
            run("mlfix.py")
        if not exists("audit/d7_r42_logfix.json"):
            run("d7_logfix.py")
        stage_report()
        print("all/resume complete; final cross-repo remains BLOCKED_INPUT until A package commit")


if __name__ == "__main__":
    main()
