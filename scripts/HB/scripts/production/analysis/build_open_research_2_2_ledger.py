#!/usr/bin/env python3
"""OPEN RESEARCH 2.2: HPC/ORCA resource ledger for first-batch jobs."""
from __future__ import annotations

import csv
import glob
import json
import re
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "HPC_RESOURCE_LEDGER.csv"
WORK = REPO / "work/or_2_2"


def _row(jd: Path, method: str) -> dict:
    text = jd.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"TOTAL RUN TIME:\s*(\d+) days (\d+) hours (\d+) minutes (\d+) seconds (\d+) msec", text)
    sec = None
    if m:
        sec = int(m.group(1)) * 86400 + int(m.group(2)) * 3600 + int(m.group(3)) * 60 + int(m.group(4)) + int(m.group(5)) / 1000
    inp = (jd.parent / "job.inp").read_text(encoding="utf-8", errors="ignore")
    nprocs = 4
    mm = re.search(r"nprocs\s+(\d+)", inp)
    if mm:
        nprocs = int(mm.group(1))
    return {
        "job_dir": str(jd.parent.relative_to(REPO)),
        "engine": "ORCA 6.1.1",
        "method": method,
        "nprocs": nprocs,
        "walltime_s": sec,
        "cpu_core_hours_est": round(sec * nprocs / 3600.0, 4) if sec is not None else None,
        "status": "ok" if "ORCA TERMINATED NORMALLY" in text else "failed",
        "job_inp": str((jd.parent / "job.inp").relative_to(REPO)),
        "job_out": str(jd.relative_to(REPO)),
    }


def main() -> int:
    rows = [_row(jd, "r2SCAN-3c TightSCF") for jd in sorted(WORK.glob("batch1/*/*_*/job.out"))]
    for jd in sorted(WORK.glob("wp5diag/*/job.out")):
        rows.append(_row(jd, "wB97X-D4/ma-def2-TZVPP (STAB)"))
    if (WORK / "stabtest/job.out").exists():
        rows.append(_row(WORK / "stabtest/job.out", "wB97X-D4/ma-def2-TZVPP STAB"))
    W23 = REPO / "work/or_2_3"
    for jd in sorted(W23.glob("wp2305_ghost/*/*/job.out")):
        rows.append(_row(jd, "r2SCAN-3c TightSCF SMD(water) ghost-Li"))
    for jd in sorted(W23.glob("wp2309/*/job.out")):
        rows.append(_row(jd, "wB97X-D4/def2-TZVPD TightSCF"))
    for jd in sorted(W23.glob("wp2311/*/*/job.out")):
        rows.append(_row(jd, "r2SCAN-3c TightSCF Li distance scan"))
    for jd in sorted(W23.glob("wp2312/*/job.out")):
        rows.append(_row(jd, "r2SCAN-3c TightSCF EField"))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"ledger rows={len(rows)} status_ok={sum(1 for r in rows if r['status']=='ok')} "
          f"total_wall_s={sum(r['walltime_s'] for r in rows if r['walltime_s'])} "
          f"total_core_h={sum(r['cpu_core_hours_est'] for r in rows if r['cpu_core_hours_est'])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
