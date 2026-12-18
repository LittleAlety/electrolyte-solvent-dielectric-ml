#!/usr/bin/env python3
"""OPEN RESEARCH 2.4: append the 2.4 ORCA jobs to HPC_RESOURCE_LEDGER.csv.

Idempotent: rows whose job_dir is already in the ledger are skipped.  Wall time
and core-hours are parsed from each job.out, as for the 2.2/2.3 rows.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
LEDGER = REPO / "HPC_RESOURCE_LEDGER.csv"
BASE = REPO / "work/or_2_4"


def _job_dirs():
    dirs = []
    p = BASE / "capability/polar"
    if (p / "job.inp").exists():
        dirs.append(p)
    for mol in ("DMC", "DME"):
        for med in ("gas", "water"):
            dirs.append(BASE / f"wp2412/{mol}_{med}")
    for tag in ("0", "x1", "x-1", "y1", "y-1", "z1", "z-1"):
        dirs.append(BASE / f"wp2422/{tag}")
    for mol in ("DMC", "DME", "AN", "DMF", "TMP", "HEX"):
        for med in ("gas", "water"):
            dirs.append(BASE / f"wp2423/{mol}/{med}")
    for mol in ("DMC", "DME"):
        for med in ("gas", "water"):
            dirs.append(BASE / f"wp2433/{mol}_cluster/{med}")
    for tag in ("plus", "minus", "freq", "sp_wb97x"):
        dirs.append(BASE / f"wp2446/{tag}")
    for mol in ("DMC", "AN", "DME"):
        dirs.append(BASE / f"wp2450/{mol}_anion_water")
    return [d for d in dirs if (d / "job.inp").exists()]


def _method(inp: Path) -> str:
    first = inp.read_text(encoding="utf-8", errors="ignore").splitlines()[0]
    meth = first.lstrip("!").strip()
    txt = inp.read_text(encoding="utf-8", errors="ignore")
    if "%elprop Polar 1" in txt and "Polar 1" not in meth:
        meth += " Polar 1"
    return meth


def _wall(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"TOTAL RUN TIME:\s*(\d+)\s*days\s*(\d+)\s*hours\s*(\d+)\s*minutes\s*(\d+)\s*seconds\s*(\d+)\s*msec", t)
    if not m:
        return None
    d, h, mi, s, ms = (int(x) for x in m.groups())
    return d * 86400 + h * 3600 + mi * 60 + s + ms / 1000.0


def main() -> int:
    with LEDGER.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
        fields = list(rows[0].keys())
    have = {r["job_dir"] for r in rows}
    added = 0
    for d in _job_dirs():
        rel = str(d.relative_to(REPO))
        if rel in have:
            continue
        out = d / "job.out"
        if not out.exists():
            continue
        t = out.read_text(encoding="utf-8", errors="ignore")
        status = "ok" if "ORCA TERMINATED NORMALLY" in t else "failed"
        w = _wall(out)
        nprocs = 4
        rows.append({
            "job_dir": rel,
            "engine": "ORCA 6.1.1",
            "method": _method(d / "job.inp"),
            "nprocs": nprocs,
            "walltime_s": round(w, 3) if w is not None else "",
            "cpu_core_hours_est": round(w * nprocs / 3600, 4) if w is not None else "",
            "status": status,
            "job_inp": str((d / "job.inp").relative_to(REPO)),
            "job_out": str(out.relative_to(REPO)),
        })
        added += 1
    with LEDGER.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    n24 = sum(1 for r in rows if "or_2_4" in r["job_dir"])
    ok24 = sum(1 for r in rows if "or_2_4" in r["job_dir"] and r["status"] == "ok")
    print(f"ledger rows={len(rows)} added={added} 2.4_jobs={n24} 2.4_ok={ok24} "
          f"total_ok={sum(1 for r in rows if r['status']=='ok')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
