#!/usr/bin/env python3
"""Build the WP2-STRICT-48 DMC reproduction package (schema-2, HOLD, submitted=false).

Why reproduction legs and not new candidates
--------------------------------------------
The GFN2 prescreen (work/hpc_four_state_p4_xtb_screening_v1) already relaxed every
P4 start and every endpoint sits 0.05-0.26 A (heavy-atom Kabsch) from the
production minimum -- see docs/WP2_STRICT48_ROUTE_DECISION.md.  So no new basin is
reachable and the only honest coverage route is ``single_basin_verified``, which
needs a REAL DFT reproduction of the known minimum.

Start-geometry policy
---------------------
``original_perturbed_geometry_not_the_collapsed_screening_endpoint`` -- the start
is the P4 task's own ``geom.xyz`` (the perturbed geometry), NEVER ``xtbopt.xyz``.
Starting from the collapsed endpoint would make the reproduction trivial.

This builder never touches an existing ledger.  It refuses to overwrite an
existing package, and it writes everything with LF endings because
``inputs.sha256`` is consumed by ``sha256sum -c`` inside the array job (a CRLF
file makes it look for ``geom.xyz\\r`` and every element dies before ORCA starts).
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
PKG_NAME = "hpc_strict48_v2_dmc_repro_20261210"
PKG = REPO / "work" / PKG_NAME
P4 = REPO / "work" / "hpc_four_state_p4_xtb_screening_v1" / "tasks"

#: (state_key, p4 task relpath, charge, multiplicity)
LEGS = [
    ("DMC|M_plus", "DMC__M_plus/p4_01_torsion_tors_0_1_2_3", 1, 2),
    ("DMC|M_plus", "DMC__M_plus/p4_02_torsion_tors_1_2_4_5", 1, 2),
    ("DMC|LiM_2plus", "DMC__LiM_2plus/p4_01_torsion_tors_0_1_2_3", 2, 2),
    ("DMC|LiM_2plus", "DMC__LiM_2plus/p4_02_li_coordination_toward_3", 2, 2),
]

CORES = 4
WALL_H = 12

JOB_INP = (
    "! wB97X-D4 def2-TZVPD Opt AnFreq SMD(acetonitrile) VeryTightOpt TightSCF SlowConv\n"
    "%maxcore 2000\n"
    "%pal nprocs {cores} end\n"
    "%scf MaxIter 300 end\n"
    "* xyzfile {charge} {mult} geom.xyz\n"
)

SBATCH = (
    "#!/bin/bash\n"
    "#SBATCH --job-name=strict48_v2_dmc\n"
    "#SBATCH --partition=hpxg\n"
    "#SBATCH --nodes=1\n"
    "#SBATCH --ntasks-per-node={cores}\n"
    "#SBATCH --time={wall}:00:00\n"
    "#SBATCH --array=0-{last}\n"
    "#SBATCH --output=strict48-dmc-%A_%a.out\n"
    "set -euo pipefail\n"
    "module load openmpi/5.0\n"
    'source "$HOME/project/soft/orca/env.sh"\n'
    "export OMP_NUM_THREADS=1\n"
    "export OPENBLAS_NUM_THREADS=1\n"
    'test "${{SLURM_NTASKS}}" = {cores}\n'
    'cd "${{SLURM_SUBMIT_DIR}}"\n'
    'task=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" tasks.txt)\n'
    'test -n "$task"\n'
    'cd "$task"\n'
    "sha256sum -c inputs.sha256\n"
    "mkdir -p attempts\n"
    'run_dir="attempts/${{SLURM_ARRAY_JOB_ID}}_${{SLURM_ARRAY_TASK_ID}}_${{SLURM_RESTART_COUNT:-0}}"\n'
    'mkdir "$run_dir"\n'
    'cp geom.xyz job.inp "$run_dir/"\n'
    'cd "$run_dir"\n'
    "mkdir mpi_tmp\n"
    'export TMPDIR="$PWD/mpi_tmp"\n'
    'export PRTE_MCA_prte_tmpdir_base="$TMPDIR"\n'
    'export PMIX_MCA_pmix_tmpdir_base="$TMPDIR"\n'
    "date -u +%FT%TZ > started.utc\n"
    '"$ORCA_DIR/orca" job.inp > job.log 2> job.stderr\n'
    "date -u +%FT%TZ > finished.utc\n"
    'if grep -q "ORCA TERMINATED NORMALLY" job.log; then\n'
    "  date -u +%FT%TZ > normal_termination.utc\n"
    "fi\n"
)


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_lf(path: Path, text: str) -> None:
    """Write UTF-8 with LF endings, always (see module docstring)."""
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def main() -> int:
    if PKG.exists():
        print(f"REFUSING: {PKG} already exists; never overwrite an attempt package")
        return 2
    PKG.mkdir(parents=True)
    (PKG / "tasks").mkdir()

    members, tasks, lines = [], [], []
    for state_key, rel, charge, mult in LEGS:
        name, slot = state_key.split("|")
        src_dir = P4 / rel
        geom = src_dir / "geom.xyz"
        if not geom.is_file():
            print(f"REFUSING: missing P4 start geometry {geom}")
            return 2
        cand = json.loads((src_dir / "candidate.json").read_text(encoding="utf-8"))
        leaf = cand.get("candidate_id") or Path(rel).name

        tdir = PKG / "tasks" / name / f"{slot}__{leaf}"
        tdir.mkdir(parents=True)
        (tdir / "geom.xyz").write_bytes(geom.read_bytes())
        write_lf(tdir / "job.inp", JOB_INP.format(cores=CORES, charge=charge, mult=mult))
        write_lf(tdir / "inputs.sha256",
                 sha256(tdir / "geom.xyz") + "  geom.xyz\n" +
                 sha256(tdir / "job.inp") + "  job.inp\n")
        write_lf(tdir / "candidate.json", json.dumps({
            "state_key": state_key,
            "candidate_id": leaf,
            "leaf": leaf,
            "kind": cand.get("kind", ""),
            "label": cand.get("label", ""),
            "amplitude_a": cand.get("amplitude_a"),
            "charge": charge,
            "multiplicity": mult,
            "geometry_sha256": sha256(tdir / "geom.xyz"),
            "source_geometry": str(geom.relative_to(REPO)).replace("\\", "/"),
            "source_geometry_sha256": sha256(geom),
            "source_kind": "strict48_v2_start",
            "member_role": "recovery_v1_start",
            "purpose": "single_basin_verified reproduction of the known minimum",
            "start_geometry_policy":
                "original_perturbed_geometry_not_the_collapsed_screening_endpoint",
        }, indent=2, ensure_ascii=False) + "\n")

        trel = f"tasks/{name}/{slot}__{leaf}"
        tasks.append(trel)
        lines.append(trel)
        members.append({
            "state_key": state_key,
            "member_key": f"{name}__{slot}",
            "candidate_id": leaf,
            "leaf": leaf,
            "kind": cand.get("kind", ""),
            "label": cand.get("label", ""),
            "charge": charge,
            "multiplicity": mult,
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
        "purpose": ("DMC M_plus / LiM_2plus reproduction legs for "
                    "single_basin_verified coverage"),
        "resource_profile": "orca_production_12h_v1",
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
        "start_geometry_policy":
            "original_perturbed_geometry_not_the_collapsed_screening_endpoint",
        "second_start_and_rescue": "not_auto_started_requires_separate_authorization",
        "submission_gate": "HOLD",
        "submitted": False,
        "blocked_reason": ("awaiting explicit execution authorization; DMC has "
                           "n_unresolved=0 so nothing here is charged to a rescue "
                           "budget until it is submitted"),
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "generator": "scripts/wp_production/build_strict48_v2_dmc_repro.py",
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
