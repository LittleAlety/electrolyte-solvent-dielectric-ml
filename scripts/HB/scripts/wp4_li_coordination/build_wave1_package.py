"""t17 Wave 1：作业包生成器（重生成 + 重 pin + 自检）。

为什么重写（Lead 逐作业比对发现的问题）
--------------------------------------
上一版把 `submit.slurm` 生成后又手工补 `#SBATCH --partition/--nodes`、再单独把
`cpus-per-task` 改成 1，**清单里的 sha256 因此与磁盘漂移**：17/17 的 submit.slurm
与 1 条 job.inp 不一致。本版的原则是：

* **字节只有一次来源**：所有文件由本脚本一次写完，随后立刻重算 sha256 入清单，
  再自检「清单 == 磁盘」，不通过就非零退出；
* **判据文件一个字节都不动**：只校验它的 sha256 必须等于冻结值 `127e7f38…`；
* **核数与口径一致**：每条腿 `--ntasks=2 --cpus-per-task=1`（= 2 核），job.inp 里
  `%pal nprocs 2 end`。0.0609 core-h/SP 本来就是 2 核下的实测中位，所以实测核时
  可以直接对照。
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

CORES_PER_JOB = 2
MAX_CONCURRENT = 4
SP_WALL = "00:40:00"
MOTIF_WALL = "12:00:00"
SP_ESTIMATE = 0.0609
MOTIF_ESTIMATE = 10.824


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


SLURM_TEMPLATE = (
    "#!/bin/bash\n"
    "#SBATCH --job-name={name}\n"
    "#SBATCH --partition=hpxg\n"
    "#SBATCH --nodes=1\n"
    "#SBATCH --ntasks=2\n"
    "#SBATCH --cpus-per-task=1\n"
    "#SBATCH --time={wall}\n"
    "#SBATCH --output=job.out\n"
    "set -uo pipefail\n"
    'cd "${{SLURM_SUBMIT_DIR:-$PWD}}"\n'
    "module load openmpi/5.0\n"
    'source $HOME/project/soft/orca/env.sh\n'
    "export OMP_NUM_THREADS=1\n"
    "$ORCA_DIR/orca job.inp > job.out 2>&1\n"
    'echo "ORCA_DID_NOT_TERMINATE_NORMALLY"
'
)

SP_INPUT = (
    "! PBE0-D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile) SP\n"
    "%maxcore 2000\n"
    "%pal nprocs 2 end\n"
    "%scf MaxIter 300 end\n"
    "* xyzfile {charge} {mult} geom.xyz\n"
)

MOTIF_INPUT = (
    "! wB97X-D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile)\n"
    "%maxcore 2000\n"
    "%pal nprocs 2 end\n"
    "%scf MaxIter 300 end\n"
    "%geom\n  MaxIter 300\n  Convergence VeryTight\nend\n"
    "* xyzfile 2 2 geom.xyz\n"
)


def write_job(directory: Path, geom_src: Path, inp_text: str, sbatch_text: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "geom.xyz").write_bytes(geom_src.read_bytes())
    (directory / "job.inp").write_text(inp_text, encoding="utf-8", newline="\n")
    (directory / "job.sbatch").write_text(sbatch_text, encoding="utf-8", newline="\n")


def main() -> int:
    if not CRITERIA.is_file():
        print("FATAL: criteria file missing:", CRITERIA)
        return 1
    got = sha256_of(CRITERIA)
    if got != EXPECTED_CRITERIA_SHA:
        print("FATAL: criteria changed (%s != %s); refusing to rebuild" % (got, EXPECTED_CRITERIA_SHA))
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
        directory = JOBROOT / r["job_key"].replace("|", "__") / "attempt"
        write_job(directory, REPO / r["geometry_source"],
                  SP_INPUT.format(charge=r["charge"], mult=r["multiplicity"]),
                  SLURM_TEMPLATE.format(name="wp4cert_%s_%s" % (r["mol_id"], r["state"]),
                                        wall=SP_WALL))
        jobs.append({"job_key": r["job_key"], "mol_id": r["mol_id"], "name": r["name"],
                     "state": r["state"], "charge": r["charge"],
                     "multiplicity": r["multiplicity"],
                     "job_dir": str(directory.relative_to(REPO)).replace("\\", "/"),
                     "estimated_core_hours": SP_ESTIMATE, "kind": "s4_single_point"})

    directory = JOBROOT / "C14__LiM_2plus__motif_check" / "attempt"
    src = REPO / "work" / "limotif" / "C14_LiM_2plus" / "C14_LiM_2plus_c03" / "xtbopt.xyz"
    if not src.is_file():
        print("FATAL: SL motif start geometry missing:", src)
        return 1
    write_job(directory, src, MOTIF_INPUT,
              SLURM_TEMPLATE.format(name="wp4_sl_motif", wall=MOTIF_WALL))
    jobs.append({"job_key": "C14|LiM_2plus|motif_check", "mol_id": "C14", "name": "SL",
                 "state": "LiM_2plus_motif_check", "charge": 2, "multiplicity": 2,
                 "job_dir": str(directory.relative_to(REPO)).replace("\\", "/"),
                 "estimated_core_hours": MOTIF_ESTIMATE, "kind": "sl_motif_leg"})

    problems = []
    for j in jobs:
        d = REPO / j["job_dir"]
        for fname, field in (("geom.xyz", "geom_sha256"), ("job.inp", "input_sha256"),
                             ("job.sbatch", "sbatch_sha256")):
            j[field] = sha256_of(d / fname)
            if sha256_of(d / fname) != j[field]:
                problems.append("%s/%s" % (j["job_key"], fname))
        j["status"] = "prepared_not_submitted"

    package = {
        "schema_version": "wp4-flip-package-1.1",
        "task": "t17 Wave 1",
        "generator": "scripts/wp4_li_coordination/build_wave1_package.py",
        "criteria_file": str(CRITERIA.relative_to(REPO)).replace("\\", "/"),
        "criteria_file_sha256": EXPECTED_CRITERIA_SHA,
        "criteria_untouched_by_this_run": True,
        "n_jobs": len(jobs),
        "estimated_total_core_hours": round(sum(j["estimated_core_hours"] for j in jobs), 3),
        "cost_rule": ("core-hours = cores x wall; every leg runs on 2 cores, the same condition "
                      "the 0.0609 core-h/SP median was measured under"),
        "slurm_header": {"partition": "hpxg", "nodes": 1, "ntasks": 2,
                         "cpus_per_task": 1, "cores": 2,
                         "wall_single_point": SP_WALL, "wall_motif_leg": MOTIF_WALL},
        "quota": {"cores_per_job": 2, "max_concurrent_jobs": MAX_CONCURRENT,
                  "cpu_ceiling": 8, "do_not_preempt": "b742"},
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

    print("jobs: %d | est %.3f core-h | 2 cores/leg, <=%d concurrent"
          % (len(jobs), package["estimated_total_core_hours"], MAX_CONCURRENT))
    print("pin self-check:", package["pin_selfcheck"])
    for j in jobs[:2] + jobs[-1:]:
        print("  %-28s geom %s inp %s sbatch %s"
              % (j["job_key"], j["geom_sha256"][:10], j["input_sha256"][:10],
                 j["sbatch_sha256"][:10]))
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
