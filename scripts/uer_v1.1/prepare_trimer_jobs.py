#!/usr/bin/env python3
"""Create ORCA job dirs for the 16 trimers (stage 1: trimer optimisation only)."""
from __future__ import annotations
import json, shutil
from pathlib import Path
RUN = Path(__file__).resolve().parents[4]/"07_runs/06_分子间相互作用/u11_interaction_energies"
J = RUN/"orca_jobs"

def main() -> int:
    man = json.loads((RUN/"trimers/TRIMER_MANIFEST.json").read_text(encoding="utf-8"))
    n = 0
    for t in man["trimers"]:
        d = J/f"tri_{t['name']}"; d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(Path(RUN.parents[2])/t["xyz"], d/"job.xyz")
        (d/"job.inp").write_text(
            "! r2SCAN-3c TightSCF Opt\n%maxcore 2000\n%pal nprocs 8 end\n"
            "%geom MaxIter 250 end\n* xyzfile 0 1 job.xyz\n", encoding="utf-8")
        (d/"run.sbatch").write_text(f"""#!/bin/bash
#SBATCH --partition=hpxg
#SBATCH --job-name=tri_{t['name']}
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --time=12:00:00
#SBATCH --output=%x-%j.out
module load openmpi/5.0
source $HOME/project/soft/orca7/env.sh
cd "$SLURM_SUBMIT_DIR" || exit 1
export TMPDIR="$SLURM_SUBMIT_DIR/tmp-${{SLURM_JOB_ID}}"; mkdir -p "$TMPDIR"
export TMP="$TMPDIR" TEMP="$TMPDIR"
"$ORCA_DIR/orca" job.inp > job.out 2>&1
echo "orca exit=$?"
grep -E "FINAL SINGLE POINT ENERGY|TERMINATED NORMALLY|HURRAY" job.out | tail -3
rm -rf "$TMPDIR"
""", encoding="utf-8")
        n += 1
    print("wrote", n, "trimer job dirs")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
