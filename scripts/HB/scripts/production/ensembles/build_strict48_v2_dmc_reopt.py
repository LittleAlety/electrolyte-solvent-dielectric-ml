#!/usr/bin/env python3
"""Build the WP2-STRICT-48 DMC reopt package (attempt 1).

每条腿在 attempt 0 里已经收敛（HURRAY、0 虚频、频率/热化学完整），
只差一条冻结几何判据（TolE 6.1e-7>2e-7 或 max_step 2.39e-4>2e-4）。
按 `member_next_action` 的 `reopt_from_own_converged_geometry`，
从该腿**自己的收敛几何**重启即可（first-point convergence 诚实满足冻结判据）——
这正是 DOL 先例。

起点用本地已取回的 run/job.xyz（= 该腿收敛几何），不是原始扰动起点。
"""
from __future__ import annotations

import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "production"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
SRC_PKG = REPO / "work" / "hpc_strict48_v2_dmc_repro_20261210"
PKG_NAME = "hpc_strict48_v2_dmc_reopt_20261210"
PKG = REPO / "work" / PKG_NAME

CORES = 4
WALL_H = 4

JOB_INP = (
    "! wB97X-D4 def2-TZVPD Opt AnFreq SMD(acetonitrile) VeryTightOpt TightSCF SlowConv\n"
    "%maxcore 2000\n"
    "%pal nprocs %d end\n"
    "%scf MaxIter 300 end\n"
    "* xyzfile {charge} {mult} geom.xyz\n"
)

SBATCH = """#!/bin/bash
#SBATCH --job-name=strict48_v2_dmc_reopt
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks-per-node={cores}
#SBATCH --time={wall}:00:00
#SBATCH --array=0-{last}
#SBATCH --output=strict48-dmc-reopt-%A_%a.out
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


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_lf(p: Path, t: str) -> None:
    with p.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(t)


def main() -> int:
    if PKG.exists():
        print(f"REFUSING: {PKG} exists")
        return 2
    tasks_txt = [l.strip() for l in (SRC_PKG / "tasks.txt").read_text(encoding="utf-8").splitlines() if l.strip()]
    PKG.mkdir(parents=True)
    members, tasks = [], []
    for t in tasks_txt:
        src_task = SRC_PKG / t
        cj = json.loads((src_task / "candidate.json").read_text(encoding="utf-8"))
        run = src_task / "run"
        job_xyz = run / "job.xyz"
        if not job_xyz.is_file():
            print(f"REFUSING: {t} has no run/job.xyz (converged geometry)")
            return 2
        name, slot = cj["state_key"].split("|")
        leaf = cj["leaf"]
        tdir = PKG / "tasks" / name / f"{slot}__{leaf}"
        tdir.mkdir(parents=True)
        (tdir / "geom.xyz").write_bytes(job_xyz.read_bytes())
        write_lf(tdir / "job.inp",
                 JOB_INP.replace("%d", str(CORES)).format(charge=cj["charge"], mult=cj["multiplicity"]))
        write_lf(tdir / "inputs.sha256",
                 sha(tdir / "geom.xyz") + "  geom.xyz\n" + sha(tdir / "job.inp") + "  job.inp\n")
        write_lf(tdir / "candidate.json", json.dumps({
            "state_key": cj["state_key"], "candidate_id": leaf, "leaf": leaf,
            "kind": cj.get("kind", ""), "label": cj.get("label", ""),
            "charge": cj["charge"], "multiplicity": cj["multiplicity"],
            "geometry_sha256": sha(tdir / "geom.xyz"),
            "source_geometry": f"work/hpc_strict48_v2_dmc_repro_20261210/{t}/run/job.xyz",
            "source_geometry_sha256": sha(job_xyz),
            "source_kind": "strict48_v2_start", "member_role": "recovery_v1_start",
            "remedy": "reopt_from_own_converged_geometry",
            "start_geometry_policy": "own_converged_geometry",
        }, indent=2, ensure_ascii=False) + "\n")
        tasks.append(f"tasks/{name}/{slot}__{leaf}")
        members.append({"state_key": cj["state_key"], "leaf": leaf,
                        "charge": cj["charge"], "multiplicity": cj["multiplicity"],
                        "geometry_sha256": sha(tdir / "geom.xyz")})

    write_lf(PKG / "tasks.txt", "\n".join(tasks) + "\n")
    write_lf(PKG / "batch_1.txt", "\n".join(tasks) + "\n")
    write_lf(PKG / "batch_1.sbatch", SBATCH.format(cores=CORES, wall=WALL_H, last=len(tasks) - 1))
    (PKG / "batch_1.sbatch").chmod(0o755)

    auth = {
        "authorized_at_utc": datetime.now(timezone.utc).isoformat(),
        "user_request_verbatim": "继续之前的目标",
        "scope_interpretation": "WP2-STRICT-48 remedy legs: reopt from own converged geometry",
        "campaign": "wp2_strict48_v2",
        "reserved_core_hours": len(tasks) * CORES * WALL_H,
        "basis": "member_next_action -> reopt_from_own_converged_geometry (DOL precedent)",
        "constraints": ["frozen protocol only", "no QC threshold relaxation",
                        "DOL not recomputed", "history preserved"],
    }
    write_lf(PKG / "AUTHORIZATION.json", json.dumps(auth, indent=2, ensure_ascii=False) + "\n")
    manifest = {
        "schema_version": 2.0, "package": PKG_NAME, "campaign": "wp2_strict48_v2",
        "purpose": "DMC M_plus / LiM_2plus strict reopt (attempt 1) to satisfy frozen TolE/max_step",
        "remedy": "reopt_from_own_converged_geometry",
        "resource_profile": "orca_production_4h_v1", "engine": "orca",
        "cores_per_task": CORES, "wall_hours_per_task": WALL_H,
        "task_count": len(tasks), "reserved_core_hours": len(tasks) * CORES * WALL_H,
        "tasks": tasks, "members": members,
        "start_geometry_policy": "own_converged_geometry",
        "submission_gate": "OPEN", "submitted": False,
        "authorization": "AUTHORIZATION.json",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "generator": "scripts/production/ensembles/build_strict48_v2_dmc_reopt.py",
    }
    write_lf(PKG / "manifest.json", json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(f"built {PKG_NAME}: {len(tasks)} tasks (attempt 1, start = own converged geometry)")
    return 0


if __name__ == "__main__":
    sys.exit(main())