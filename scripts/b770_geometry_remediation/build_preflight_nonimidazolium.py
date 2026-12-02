#!/usr/bin/env python
"""B772 Stage-A preflight: package the 4 non-imidazolium salts for ORCA.

v7.6's central scientific gap is that the experimental and computed ionic space is
almost entirely imidazolium (18/22 explicit-ion salts). The cheapest experiment
that attacks it is to recompute the 4 non-imidazolium salts with correct geometry
before spending the cluster on the remaining 14 imidazolium ones.

This builder produces a self-contained package with LF line endings (a CRLF
joblist silently breaks every Slurm `cd`, which already cost one 12-hour timeout).
"""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
B770 = REPO_ROOT / "outputs" / "b770_geometry_remediation"
SRC = B770 / "optimization_inputs"
PKG = B770 / "preflight_nonimidazolium"
REG = B770 / "ionic_identity_registry.csv"

# 4 non-imidazolium explicit-ion salts (2 pyrrolidinium + 2 acyclic ammonium)
TARGETS = [
    "LBHLGZNUPKUZJC-UHFFFAOYSA-N",   # 1-butyl-1-methylpyrrolidinium dicyanamide
    "LZJIBRSVPKKOSI-UHFFFAOYSA-O",   # ethanolammonium nitrate
    "ALYCOCULEAWWJO-UHFFFAOYSA-N",   # triethylpentylammonium NTf2
    "UODQEMVTULZGKO-UHFFFAOYSA-N",   # 1-pentyl-1-methylpyrrolidinium triflate
]

SBATCH = """#!/bin/bash
#-------------------------------------------------------------------------------
# B772 Stage-A preflight: non-imidazolium ion pairs (4 salts x 3 orientations).
# ORCA spawns its own mpirun, so Slurm must hand it N TASK slots.
#-------------------------------------------------------------------------------
#SBATCH --job-name=b772_preflight
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --output=slurm-%A_%a.out

set -u
module load openmpi/5.0
source $HOME/project/soft/orca/env.sh

PKG_DIR="${{SLURM_SUBMIT_DIR}}"
CHUNK=4
FIRST=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK + 1 ))
LAST=$(( SLURM_ARRAY_TASK_ID * CHUNK ))

for IDX in $(seq $FIRST $LAST); do
  JOB_DIR=$(sed -n "${{IDX}}p" "$PKG_DIR/joblist.txt")
  [ -z "$JOB_DIR" ] && continue
  WORK="$PKG_DIR/$JOB_DIR"
  [ -f "$WORK/job.out" ] && grep -q "ORCA TERMINATED NORMALLY" "$WORK/job.out" && continue
  cd "$WORK" || continue
  $ORCA_DIR/orca job.inp > job.out 2>&1
  RC=$?
  OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)
  echo "task=${{SLURM_ARRAY_TASK_ID}} idx=$IDX dir=$JOB_DIR exit=$RC ok=$OK"
  cd "$PKG_DIR" || exit 1
done
echo "chunk ${{SLURM_ARRAY_TASK_ID}} finished"
"""


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    reg = {r["inchikey"]: r for r in csv.DictReader(
        open(REG, encoding="utf-8", newline=""))}
    man = json.load(open(SRC / "manifest.json", encoding="utf-8"))
    jobs = [j for j in man["jobs"] if j["inchikey"] in TARGETS]
    print(f"preflight jobs: {len(jobs)} for {len({j['inchikey'] for j in jobs})} salts")

    PKG.mkdir(parents=True, exist_ok=True)
    entries = []
    for j in sorted(jobs, key=lambda x: x["run"]):
        src = SRC / j["run"]
        dst = PKG / "jobs" / j["run"]
        dst.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src / "geom.xyz", dst / "geom.xyz")
        shutil.copy2(src / "job.inp", dst / "job.inp")
        entries.append({
            "run": j["run"],
            "inchikey": j["inchikey"],
            "name": reg.get(j["inchikey"], {}).get("name", ""),
            "cation_family": reg.get(j["inchikey"], {}).get("cation_family", ""),
            "n_atoms": j["n_atoms"],
            "min_interionic_A": j["min_interionic_A"],
            "geom_sha256": sha256(dst / "geom.xyz"),
            "inp_sha256": sha256(dst / "job.inp"),
        })

    # LF-only joblist (byte write, never text mode)
    (PKG / "joblist.txt").write_bytes(
        ("\n".join(f"jobs/{e['run']}" for e in entries) + "\n").encode("utf-8"))
    n_tasks = max(1, (len(entries) + 3) // 4)
    (PKG / "run_batch.sbatch").write_bytes(
        SBATCH.format().encode("utf-8"))

    manifest = {
        "schema": "b772.preflight/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": "build_preflight_nonimidazolium/1.0.0",
        "rationale": ("v7.6 computed space is 18/22 imidazolium; the 4 non-imidazolium "
                      "salts are the only untested chemical families, so they are the "
                      "highest-value preflight before scaling to the remaining 14"),
        "n_jobs": len(entries),
        "n_salts": len({e["inchikey"] for e in entries}),
        "n_array_tasks": n_tasks,
        "chunk": 4,
        "min_interionic_A_all": min(e["min_interionic_A"] for e in entries),
        "jobs": entries,
        "status": "STAGED_NOT_SUBMITTED",
        "acceptance_before_scale_up": [
            "job.out contains 'ORCA TERMINATED NORMALLY'",
            "source-graph bond integrity: no intra-fragment bond breaks",
            "cation/anion fragment identity preserved",
            "dipole and polarizability extracted",
        ],
    }
    (PKG / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"package at {PKG}  ({n_tasks} array tasks, chunk 4)")
    print("joblist bytes have CR:", b"\r" in (PKG / "joblist.txt").read_bytes())


if __name__ == "__main__":
    main()
