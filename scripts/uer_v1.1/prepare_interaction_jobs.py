#!/usr/bin/env python3
"""U11-C09: create ORCA job directories for solvent monomers and dimers.

Reads the DIMER_GEOMETRY_MANIFEST.json created by build_solvent_dimers.py and
writes one directory per ORCA job (xyz + job.inp + run.sbatch).
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

WS = Path(__file__).resolve().parents[4]
RUN = WS / "07_runs" / "06_分子间相互作用" / "u11_interaction_energies"
MAN = RUN / "DIMER_GEOMETRY_MANIFEST.json"
JOBS = RUN / "orca_jobs"

METHOD = "r2SCAN-3c"
NPROCS_DIMER = 8
NPROCS_MONOMER = 4
TIME_DIMER = "08:00:00"
TIME_MONOMER = "02:00:00"

SBATCH_TEMPLATE = """#!/bin/bash
#SBATCH --partition=hpxg
#SBATCH --job-name={jobname}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={nprocs}
#SBATCH --time={time}
#SBATCH --output=%x-%j.out

module load openmpi/5.0
source $HOME/project/soft/orca7/env.sh
cd "$SLURM_SUBMIT_DIR" || exit 1

export TMPDIR="$SLURM_SUBMIT_DIR/tmp-${{SLURM_JOB_ID}}"
mkdir -p "$TMPDIR"
export TMP="$TMPDIR" TEMP="$TMPDIR"

"$ORCA_DIR/orca" job.inp > job.out 2>&1
echo "orca exit=$?"

grep -E "FINAL SINGLE POINT ENERGY|TERMINATED NORMALLY|HURRAY" job.out | tail -3
rm -rf "$TMPDIR"
"""

INP_TEMPLATE = """! r2SCAN-3c TightSCF Opt
%maxcore 2000
%pal nprocs {nprocs} end
%geom MaxIter 250 end
* xyzfile 0 1 {xyz}
"""


def write_job(job_name: str, xyz_src: Path, nprocs: int, walltime: str) -> None:
    d = JOBS / job_name
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy2(xyz_src, d / "job.xyz")
    (d / "job.inp").write_text(INP_TEMPLATE.format(nprocs=nprocs, xyz="job.xyz"), encoding="utf-8")
    (d / "run.sbatch").write_text(
        SBATCH_TEMPLATE.format(jobname=job_name, nprocs=nprocs, time=walltime), encoding="utf-8")


def main() -> int:
    man = json.loads(MAN.read_text(encoding="utf-8"))
    for name, info in man["monomers"].items():
        xyz = WS / info["xyz"]
        write_job(f"monomer_{name}", xyz, NPROCS_MONOMER, TIME_MONOMER)
    for d in man["dimers"]:
        xyz = WS / d["xyz"]
        write_job(f"dimer_{d['name']}", xyz, NPROCS_DIMER, TIME_DIMER)
    print("wrote", len(man["monomers"]) + len(man["dimers"]), "job dirs to", JOBS)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
