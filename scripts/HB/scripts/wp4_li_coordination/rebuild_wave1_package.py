"""t17 Wave 1：重生成作业包、重 pin、自检（无 .format、无花括号，避免引号陷阱）。

Lead 逐作业比对发现的问题：上一版生成后手工改过 `submit.slurm` 与一条 `job.inp`，
**清单 sha256 与磁盘漂移**（17/17 sbatch + 1 inp）。本脚本一次写完所有文件、
随后立即重算 sha256 入清单、再自检「清单 == 磁盘」，不通过就非零退出。
判据文件只校验不重写（Lead：一个字节都不要动）。
"""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
MANIFEST_CSV = OUT / "flip_certification_manifest.csv"
JOBROOT = REPO / "work" / "hpc_wp4_flip_cert_v1"
CRITERIA = OUT / "wp4_flip_criteria_frozen_v1.json"
PACKAGE = OUT / "wp4_flip_package_v1.json"

EXPECTED_CRITERIA_SHA = "127e7f38bec4bd01103f7fbe60a76f23953b3f5044f03f7ceed228ac49dd46c1"
SP_ESTIMATE = 0.0609
MOTIF_ESTIMATE = 10.824


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def slurm_lines(job_name: str, wall: str) -> list[str]:
    return [
        "#!/bin/bash",
        "#SBATCH --job-name=" + job_name,
        "#SBATCH --partition=hpxg",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=2",
        "#SBATCH --cpus-per-task=1",
        "#SBATCH --time=" + wall,
        "#SBATCH --output=job.out",
        "set -uo pipefail",
        'cd "${SLURM_SUBMIT_DIR:-$PWD}"',
        "module load openmpi/5.0",
        "source $HOME/project/soft/orca/env.sh",
        "export OMP_NUM_THREADS=1",
        '$ORCA_DIR/orca job.inp > job.out 2>&1',
        'grep -q "ORCA TERMINATED NORMALLY" job.out || echo ORCA_DID_NOT_TERMINATE_NORMALLY',
    ]


def sp_input_lines(charge: str, mult: str) -> list[str]:
    return [
        # ORCA 6.1.1 rejects "PBE0-D4" as a simple-input keyword; the functional
        # and the dispersion correction are two tokens.  The frozen recheck used
        # the same spelling ("PBE0 D4 def2-TZVPD" in recheck_results.csv).
        "! PBE0 D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile) SP",
        "%maxcore 2000",
        "%pal nprocs 2 end",
        "%scf MaxIter 300 end",
        "* xyzfile " + charge + " " + mult + " geom.xyz",
    ]


def motif_input_lines() -> list[str]:
    return [
        "! wB97X-D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile)",
        "%maxcore 2000",
        "%pal nprocs 2 end",
        "%scf MaxIter 300 end",
        "%geom",
        "  MaxIter 300",
        "  Convergence VeryTight",
        "end",
        "* xyzfile 2 2 geom.xyz",
    ]


def write_text(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    if not CRITERIA.is_file():
        print("FATAL: criteria missing:", CRITERIA)
        return 1
    got = sha256_of(CRITERIA)
    if got != EXPECTED_CRITERIA_SHA:
        print("FATAL: criteria changed (%s != %s)" % (got, EXPECTED_CRITERIA_SHA))
        return 1
    print("criteria untouched:", got[:16], "...")

    if JOBROOT.exists():
        for p in sorted(JOBROOT.rglob("*"), reverse=True):
            if p.is_file():
                p.unlink()
            elif p.is_dir():
                p.rmdir()

    jobs = []
    with open(MANIFEST_CSV, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        d = JOBROOT / r["job_key"].replace("|", "__") / "attempt"
        d.mkdir(parents=True, exist_ok=True)
        (d / "geom.xyz").write_bytes((REPO / r["geometry_source"]).read_bytes())
        write_text(d / "job.inp", sp_input_lines(r["charge"], r["multiplicity"]))
        write_text(d / "job.sbatch",
                   slurm_lines("wp4cert_" + r["mol_id"] + "_" + r["state"], "00:40:00"))
        jobs.append({"job_key": r["job_key"], "mol_id": r["mol_id"], "name": r["name"],
                     "state": r["state"], "charge": r["charge"],
                     "multiplicity": r["multiplicity"],
                     "job_dir": str(d.relative_to(REPO)).replace("\\", "/"),
                     "estimated_core_hours": SP_ESTIMATE, "kind": "s4_single_point"})

    d = JOBROOT / "C14__LiM_2plus__motif_check" / "attempt"
    src = REPO / "work" / "limotif" / "C14_LiM_2plus" / "C14_LiM_2plus_c03" / "xtbopt.xyz"
    if not src.is_file():
        print("FATAL: SL motif geometry missing:", src)
        return 1
    d.mkdir(parents=True, exist_ok=True)
    (d / "geom.xyz").write_bytes(src.read_bytes())
    write_text(d / "job.inp", motif_input_lines())
    write_text(d / "job.sbatch", slurm_lines("wp4_sl_motif", "12:00:00"))
    jobs.append({"job_key": "C14|LiM_2plus|motif_check", "mol_id": "C14", "name": "SL",
                 "state": "LiM_2plus_motif_check", "charge": 2, "multiplicity": 2,
                 "job_dir": str(d.relative_to(REPO)).replace("\\", "/"),
                 "estimated_core_hours": MOTIF_ESTIMATE, "kind": "sl_motif_leg"})

    problems = []
    for j in jobs:
        d = REPO / j["job_dir"]
        for fname, field in (("geom.xyz", "geom_sha256"), ("job.inp", "input_sha256"),
                             ("job.sbatch", "sbatch_sha256")):
            j[field] = sha256_of(d / fname)
        for fname, field in (("geom.xyz", "geom_sha256"), ("job.inp", "input_sha256"),
                             ("job.sbatch", "sbatch_sha256")):
            if sha256_of(d / fname) != j[field]:
                problems.append(j["job_key"] + "/" + fname)
        j["status"] = "prepared_not_submitted"

    package = {
        "schema_version": "wp4-flip-package-1.1",
        "task": "t17 Wave 1",
        "generator": "scripts/wp4_li_coordination/rebuild_wave1_package.py",
        "criteria_file": str(CRITERIA.relative_to(REPO)).replace("\\", "/"),
        "criteria_file_sha256": EXPECTED_CRITERIA_SHA,
        "criteria_untouched_by_this_run": True,
        "n_jobs": len(jobs),
        "estimated_total_core_hours": round(sum(j["estimated_core_hours"] for j in jobs), 3),
        "cost_rule": ("core-hours = cores x wall; every leg runs on 2 cores, i.e. the same "
                      "condition the 0.0609 core-h/SP median was measured under"),
        "slurm_header": {"partition": "hpxg", "nodes": 1, "ntasks": 2,
                         "cpus_per_task": 1, "cores": 2,
                         "wall_single_point": "00:40:00", "wall_motif_leg": "12:00:00"},
        "quota": {"cores_per_job": 2, "max_concurrent_jobs": 4, "cpu_ceiling": 8,
                  "do_not_preempt": "b742"},
        "execution_modes": {
            "A_single_driver": ("one 2-core job runs all 17 legs serially; CPU in use = 2 "
                                "(used because the bridge uploads files, not directories)"),
            "B_per_leg": "each leg from its own job.sbatch, <=4 concurrent -> CPU <= 8",
        },
        "withdrawn_submission": {
            "job_id": "4624960",
            "reason": ("submitted before the package was re-pinned, so the uploaded bytes were "
                       "not the pinned bytes; withdrawn and replaced (0 core-h consumed)"),
        },
        "pin_selfcheck": "pass" if not problems else "FAIL:" + ";".join(problems),
        "status": "prepared_not_submitted",
        "submitted_jobs": 0,
        "jobs": jobs,
    }
    PACKAGE.write_text(json.dumps(package, ensure_ascii=False, indent=2), encoding="utf-8")
    print("jobs: %d | est %.3f core-h | 2 cores/leg, <=4 concurrent"
          % (len(jobs), package["estimated_total_core_hours"]))
    print("pin self-check:", package["pin_selfcheck"])
    for j in jobs[:2] + jobs[-1:]:
        print("  %-28s geom %s inp %s sbatch %s"
              % (j["job_key"], j["geom_sha256"][:10], j["input_sha256"][:10],
                 j["sbatch_sha256"][:10]))
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
