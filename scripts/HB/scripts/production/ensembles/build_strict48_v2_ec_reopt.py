#!/usr/bin/env python3
"""Build the WP2-STRICT-48 EC reopt package (schema-2, HOLD, submitted=false).

Remedy, not a new candidate
---------------------------
``member_next_action.next_action`` routes both EC legs to
``reopt_from_own_converged_geometry`` (failure_class ``strict_reopt_required``,
exactly 1 real attempt each, budget MAX_REAL_ATTEMPTS=2).  So the START is the
leg's OWN converged final geometry from its snapshot -- a "new perturbed start"
would be a different remedy and would not clear the existing unresolved member.

Why this package cannot be submitted under the 2026-10-29 authorisation
----------------------------------------------------------------------
That campaign was ``max_submitted_elements: 2`` and both packages already carry a
submission journal entry (jobs 3853042 and 3885000).  The element budget is
therefore 2/2 consumed, and these reopt attempts are a THIRD submission that needs
new explicit authorisation.  This builder keeps ``submission_gate: HOLD``.
"""
from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "production"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
PKG_NAME = "hpc_strict48_v2_ec_reopt_20261210"
PKG = REPO / "work" / PKG_NAME

CORES = 4
WALL_H = 4

#: (leaf, package dir holding the snapshot, snapshot job id)
LEGS = [
    ("ec_v2_p4", "work/hpc_ec_recovery_v2_p4_authorized_20261029", "3853042"),
    ("ec_v2_p7", "work/hpc_ec_recovery_v2_p7_authorized_20261029", "3885000"),
]

JOB_INP = """! wB97X-D4 def2-TZVPD Opt AnFreq SMD(acetonitrile) VeryTightOpt TightSCF SlowConv
%maxcore 2000
%pal nprocs {cores} end
%scf MaxIter 300 end
* xyzfile 2 2 geom.xyz
"""

SBATCH = """#!/bin/bash
#SBATCH --job-name=strict48_v2_ec_reopt
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={cores}
#SBATCH --time={wall}:00:00
#SBATCH --array=0-{last}
#SBATCH --output=strict48-ec-reopt-%A_%a.out
set -euo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
test "${{SLURM_NTASKS}}" = {cores}
cd "${{SLURM_SUBMIT_DIR}}"
task=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" tasks.txt)
test -n "$task"
cd "$task"
sha256sum -c inputs.sha256
mkdir -p attempts
run_dir="attempts/${{SLURM_ARRAY_JOB_ID}}_${{SLURM_ARRAY_TASK_ID}}_${{SLURM_RESTART_COUNT:-0}}"
mkdir "$run_dir"
cp geom.xyz job.inp "$run_dir/"
cd "$run_dir"
mkdir mpi_tmp
export TMPDIR="$PWD/mpi_tmp"
export PRTE_MCA_prte_tmpdir_base="$TMPDIR"
export PMIX_MCA_pmix_tmpdir_base="$TMPDIR"
date -u +%FT%TZ > started.utc
"$ORCA_DIR/orca" job.inp > job.log 2> job.stderr
date -u +%FT%TZ > finished.utc
if grep -q "ORCA TERMINATED NORMALLY" job.log; then
  date -u +%FT%TZ > normal_termination.utc
fi
"""


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_lf(path: Path, text: str) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def main() -> int:
    if PKG.exists():
        print(f"REFUSING: {PKG} already exists; never overwrite an attempt package")
        return 2
    PKG.mkdir(parents=True)
    (PKG / "tasks").mkdir()

    members, tasks, lines = [], [], []
    for leaf, pkgdir, jobid in LEGS:
        prior = REPO / pkgdir
        cand_path = prior / "tasks" / "EC" / f"LiM_2plus__{leaf}" / "candidate.json"
        if not cand_path.is_file():
            print(f"REFUSING: missing prior candidate.json {cand_path}")
            return 2
        cand = json.loads(cand_path.read_text(encoding="utf-8"))
        snap = prior / "tasks" / "EC" / f"LiM_2plus__{leaf}" / "snapshots" / f"{jobid}_0" / "job.xyz"
        if not snap.is_file():
            print(f"REFUSING: missing converged geometry {snap}")
            return 2

        tdir = PKG / "tasks" / "EC" / f"LiM_2plus__{leaf}"
        tdir.mkdir(parents=True)
        (tdir / "geom.xyz").write_bytes(snap.read_bytes())
        write_lf(tdir / "job.inp", JOB_INP.format(cores=CORES))
        write_lf(tdir / "inputs.sha256",
                 sha256(tdir / "geom.xyz") + "  geom.xyz\n" +
                 sha256(tdir / "job.inp") + "  job.inp\n")
        write_lf(tdir / "candidate.json", json.dumps({
            "state_key": "EC|LiM_2plus",
            "candidate_id": leaf,
            "leaf": leaf,
            "kind": cand.get("kind", ""),
            "label": cand.get("label", ""),
            "amplitude_a": cand.get("amplitude_a"),
            "charge": 2,
            "multiplicity": 2,
            "geometry_sha256": sha256(tdir / "geom.xyz"),
            "source_geometry": str(snap.relative_to(REPO)).replace("\\", "/"),
            "source_geometry_sha256": sha256(snap),
            "source_kind": "strict48_v2_start",
            "member_role": "recovery_v1_start",
            "attempt": 1,
            "reopt_of_job": jobid,
            "remedy": "reopt_from_own_converged_geometry",
            "start_geometry_policy": "own_converged_geometry",
            "purpose": "clear the existing unresolved_qc_failure (strict_reopt_required)",
        }, indent=2, ensure_ascii=False) + "\n")

        trel = f"tasks/EC/LiM_2plus__{leaf}"
        tasks.append(trel)
        lines.append(trel)
        members.append({
            "state_key": "EC|LiM_2plus",
            "member_key": f"EC__LiM_2plus",
            "candidate_id": leaf, "leaf": leaf,
            "kind": cand.get("kind", ""), "label": cand.get("label", ""),
            "charge": 2, "multiplicity": 2,
            "attempt": 1, "reopt_of_job": jobid,
            "geometry_sha256": sha256(tdir / "geom.xyz"),
            "source_kind": "strict48_v2_start",
            "member_role": "recovery_v1_start",
        })

    write_lf(PKG / "tasks.txt", "\n".join(lines) + "\n")
    write_lf(PKG / "batch_1.txt", "\n".join(lines) + "\n")
    write_lf(PKG / "batch_1.sbatch",
             SBATCH.format(cores=CORES, wall=WALL_H, last=len(tasks) - 1))
    (PKG / "batch_1.sbatch").chmod(0o755)

    manifest = {
        "schema_version": 2.0,
        "package": PKG_NAME,
        "campaign": "wp2_strict48_v2",
        "purpose": ("EC LiM_2plus reopt attempts (attempt 1) -- the sanctioned "
                    "remedy for the two unresolved strict_reopt_required members"),
        "remedy": "reopt_from_own_converged_geometry",
        "resource_profile": "orca_production_4h_v1",
        "engine": "orca",
        "cores_per_task": CORES,
        "wall_hours_per_task": WALL_H,
        "time_limit": "%02d:00:00" % WALL_H,
        "task_count": len(tasks),
        "reserved_core_hours": len(tasks) * CORES * WALL_H,
        "paid_from": "wp2_strict48_v2",
        "batches": [{"batch": 1, "count": len(tasks)}],
        "tasks": tasks,
        "members": members,
        "start_geometry_policy": "own_converged_geometry",
        "submission_gate": "HOLD",
        "submitted": False,
        "blocked_reason": (
            "the 2026-10-29 EC campaign authorised max_submitted_elements=2 and "
            "both elements were already submitted (jobs 3853042, 3885000); these "
            "reopt attempts are a THIRD submission and need new explicit "
            "authorisation"),
        "prior_authorization": {
            "campaign_cap_core_hours": 32,
            "max_submitted_elements": 2,
            "elements_consumed": 2,
            "prior_jobs": ["3853042", "3885000"],
        },
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "generator": "scripts/wp_production/build_strict48_v2_ec_reopt.py",
        "excludes": ["DOL|LiM_2plus (already accepted)"],
    }
    write_lf(PKG / "manifest.json",
             json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")

    print(f"built {PKG_NAME}: {len(tasks)} tasks, gate=HOLD, submitted=false")
    for t in tasks:
        print("  ", t)
    return 0


if __name__ == "__main__":
    sys.exit(main())
