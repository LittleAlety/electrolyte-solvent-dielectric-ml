#!/usr/bin/env python3
"""UER027: unified ORCA calculation-state import (zero new compute).

Reads the 178-row HPC resource ledger + the job.out files under
07_runs/01_量子化学/HB and writes a unified calculation-state table into
07_runs/00_作业索引/ with explicit acceptance fields:

  calculation_id, job_dir, engine, method, nprocs, walltime_s,
  core_hours, ledger_status, normal_termination, scf_converged,
  target_state_qc, output_sha256, input_sha256, source_path

The scientific QC status is separated from process exit status.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from pathlib import Path

WS = Path(os.environ.get("UER_WORKSPACE_ROOT", Path(__file__).resolve().parents[4])).resolve()
LEDGER = WS / "00_project_management/02_当前执行计划/HB/HPC_RESOURCE_LEDGER.csv"
BASE = WS / "07_runs/01_量子化学/HB"
OUT = WS / "07_runs/00_作业索引"
OUT.mkdir(parents=True, exist_ok=True)
EVID = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    rows = list(csv.DictReader(LEDGER.open(encoding="utf-8")))
    out_rows = []
    for i, r in enumerate(rows):
        job_out = BASE / r["job_out"].replace("\\", "/")
        job_inp = BASE / r["job_inp"].replace("\\", "/")
        text = job_out.read_text(encoding="utf-8", errors="ignore") if job_out.exists() else ""
        normal = "ORCA TERMINATED NORMALLY" in text
        scf_ok = ("SCF CONVERGED AFTER" in text) and ("SCF NOT CONVERGED" not in text)
        if "stability analysis shows that the wavefunction is stable" in text:
            stab = "stable"
        elif "unstable" in text:
            stab = "unstable"
        else:
            stab = "not_assessed"
        out_rows.append({
            "calculation_id": f"CALC-{i + 1:06d}",
            "job_dir": r["job_dir"],
            "engine": r["engine"], "method": r["method"],
            "nprocs": r["nprocs"], "walltime_s": r["walltime_s"],
            "core_hours": r["cpu_core_hours_est"],
            "ledger_status": r["status"],
            "normal_termination": str(normal).lower(),
            "scf_converged": str(scf_ok).lower(),
            "wavefunction_stability": stab,
            "scientific_qc_status": ("qc_pass" if (normal and scf_ok) else "qc_fail"),
            "output_sha256": sha(job_out) if job_out.exists() else "",
            "input_sha256": sha(job_inp) if job_inp.exists() else "",
            "source_path": str(job_out.relative_to(WS)).replace("\\", "/"),
        })
    out = OUT / "CALCULATION_STATE_ORCA.csv"
    with out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    facts = {
        "schema": "uer.calculation_state_import/1.0",
        "ledger_rows": len(rows),
        "imported": len(out_rows),
        "normal_termination_true": sum(1 for r in out_rows if r["normal_termination"] == "true"),
        "scf_converged_true": sum(1 for r in out_rows if r["scf_converged"] == "true"),
        "qc_pass": sum(1 for r in out_rows if r["scientific_qc_status"] == "qc_pass"),
        "qc_fail": sum(1 for r in out_rows if r["scientific_qc_status"] == "qc_fail"),
        "stability": {s: sum(1 for r in out_rows if r["wavefunction_stability"] == s)
                      for s in ("stable", "unstable", "not_assessed")},
        "output_file": str(out.relative_to(WS)).replace("\\", "/"),
        "sha256": sha(out),
        "note": ("HPC ledger is the historical authority; scientific QC separated from "
                 "process exit status; no new calculation"),
    }
    (EVID / "UER027_ORCA_STATE_IMPORT.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
