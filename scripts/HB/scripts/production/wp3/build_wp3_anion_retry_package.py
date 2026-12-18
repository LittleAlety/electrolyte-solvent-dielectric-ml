# -*- coding: utf-8 -*-
"""WP3 SMD 阴离子腿重跑包（Lead 2026-11-28 批准的协议变更）。

背景
----
pilot wave A 里两条 SMD M− 腿在 `MaxIter 300` 用尽时仍未收敛（0/5 五项、无 AnFreq、
无热化学）。Lead 裁决：
* **批准 MaxIter 800**，起点优先用 **SMD 中性几何**（若仍不收敛，再退到 r2SCAN-3c 阴离子预优化几何）；
* 4 核/腿，判据不放松；只重跑 `DMC SMD M−` 与 `DME SMD M−` 两条；
* 前两条 7.2/6.9 core-h 是失败尝试，**不得**用于认证成本模型。

本包只组装，不提交（提交由调用方显式执行并记录）。

输出::

    work/wp3_production_20261126/anion_retry_v1/
      jobs/<leg>/{job.inp,geom.xyz,start.xyz,inputs.sha256}
      run_retry.sbatch
      retry_joblist.txt
      retry_manifest.json
"""

from __future__ import annotations

import hashlib
import json
import sys
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
PACKAGE = WORK / "anion_retry_v1"

LEGS = OrderedDict([
    ("DMC_smd_M_minus_retry_v2", OrderedDict([
        ("name", "DMC"), ("molecule", "C01"),
        ("start", "work/wp2prod/DMC/M/DMC_M_opt.xyz"),
        ("previous_failure", {"job": "4624847_2", "elapsed": "01:48:01",
                              "core_hours": 7.201, "max_cycles": 300,
                              "final_criteria": "0/5", "anfreq": "none"}),
    ])),
    ("DME_smd_M_minus_retry_v2", OrderedDict([
        ("name", "DME"), ("molecule", "C08"),
        ("start", "work/wp2prod/DME/M/DME_M_opt.xyz"),
        ("previous_failure", {"job": "4624847_4", "elapsed": "01:43:22",
                              "core_hours": 6.891, "max_cycles": 300,
                              "final_criteria": "0/5", "anfreq": "none"}),
    ])),
])

HEADER = "%maxcore 2000\n%pal nprocs 4 end\n%scf MaxIter 300 end\n%geom MaxIter 800 end\n"
KEYWORDS = "! wB97X-D4 def2-TZVPD Opt VeryTightOpt AnFreq SMD(acetonitrile) TightSCF SlowConv"

SBATCH = """#!/bin/bash
#-------------------------------------------------------------------------------
# WP3 SMD 阴离子腿重跑（Lead 2026-11-28 批准：MaxIter 800，4 核/腿）
# ORCA 自己起 mpirun -> 给 4 个 task slot。
#-------------------------------------------------------------------------------
#SBATCH --job-name=wp3_anion_r2
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --array=1-2
#SBATCH --output=slurm-%A_%a.out

set -u
module load openmpi/5.0
source $HOME/project/soft/orca/env.sh

PKG_DIR="${SLURM_SUBMIT_DIR}"
IDX=${SLURM_ARRAY_TASK_ID}
JOB_DIR=$(sed -n "${IDX}p" "$PKG_DIR/retry_joblist.txt")
[ -z "$JOB_DIR" ] && { echo "no job for idx $IDX"; exit 3; }
WORK_DIR="$PKG_DIR/$JOB_DIR"
cd "$WORK_DIR" || exit 4
echo "task=$IDX dir=$JOB_DIR start=$(date -u +%FT%TZ)"
$ORCA_DIR/orca job.inp > job.out 2>&1
RC=$?
OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)
CYCLES=$(grep -c "OPTIMIZATION RUN DONE\\|did not converge" job.out || true)
echo "task=$IDX exit=$RC normal=$OK done_or_maxiter=$CYCLES end=$(date -u +%FT%TZ)"
[ "$OK" -ge 1 ] || exit 5
"""


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xyz_body(path: Path) -> tuple[str, int]:
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        n = int(lines[0].strip())
        body = lines[2:2 + n]
    except ValueError:
        body = [line for line in lines if line.strip()]
        n = len(body)
    return "\n".join(body), n


def build() -> dict:
    if PACKAGE.exists():
        for stale in sorted(PACKAGE.rglob("*"), reverse=True):
            if stale.is_file():
                stale.unlink()
            elif stale.is_dir():
                stale.rmdir()
    PACKAGE.mkdir(parents=True, exist_ok=True)

    rows = []
    joblist = []
    for leg, info in LEGS.items():
        start = REPO / info["start"]
        if not start.is_file():
            raise SystemExit("missing start geometry: %s" % start)
        body, n_atoms = xyz_body(start)
        leg_dir = PACKAGE / "jobs" / leg
        leg_dir.mkdir(parents=True)
        (leg_dir / "geom.xyz").write_text(body + "\n", encoding="utf-8", newline="\n")
        (leg_dir / "start.xyz").write_bytes(start.read_bytes())
        (leg_dir / "job.inp").write_text(
            "%s\n%s* xyz -1 2\n%s\n*\n" % (KEYWORDS, HEADER, body),
            encoding="utf-8", newline="\n")
        (leg_dir / "inputs.sha256").write_text(
            "%s  geom.xyz\n%s  job.inp\n%s  start.xyz\n" % (
                sha256_file(leg_dir / "geom.xyz"), sha256_file(leg_dir / "job.inp"),
                sha256_file(start)),
            encoding="utf-8", newline="\n")
        joblist.append("jobs/%s" % leg)
        rows.append(OrderedDict([
            ("leg", leg), ("name", info["name"]), ("molecule", info["molecule"]),
            ("charge", -1), ("multiplicity", 2), ("solvent", "SMD(acetonitrile)"),
            ("start", info["start"]), ("start_sha256", sha256_file(start)),
            ("n_atoms", n_atoms), ("maxiter_geom", 800), ("cores", 4),
            ("previous_failure", info["previous_failure"]),
            ("qty_marking", "retry_of_failed_anion_leg"),
        ]))

    (PACKAGE / "retry_joblist.txt").write_text("\n".join(joblist) + "\n",
                                               encoding="utf-8", newline="\n")
    (PACKAGE / "run_retry.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")

    payload = OrderedDict([
        ("schema", "wp3.anion_retry/v1"),
        ("created_at_utc", datetime.now(timezone.utc).isoformat()),
        ("authority", "Lead 2026-11-28：批准 MaxIter 800 + SMD 中性起点 + 4 核，判据不放松；只重跑 2 条"),
        ("protocol", OrderedDict([
            ("functional", "wB97X-D4"), ("basis", "def2-TZVPD"),
            ("opt", "VeryTightOpt"), ("freq", "AnFreq"), ("scf", "TightSCF SlowConv"),
            ("geom_maxiter", 800), ("cores", 4),
            ("thresholds", {"TolE_Eh": 2e-7, "TolMaxG": 3e-5, "TolRMSG": 8e-6,
                            "TolMaxD": 2e-4, "TolRMSD": 1e-4}),
        ])),
        ("fallback", "若 800 圈仍不收敛：改用 r2SCAN-3c 阴离子预优化几何作为起点，仍用同一判据"),
        ("cost_policy", "前两条 7.2/6.9 core-h 是失败尝试，不得用于认证模型；本次按实测单独记录"),
        ("legs", rows),
        ("qc_gate", "build_wp3_pilot_qc.py 同一 fail-closed 门；报 MaxIter 实际圈数/梯度/MAX step/是否有 AnFreq"),
    ])
    (PACKAGE / "retry_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    return payload


def main() -> int:
    payload = build()
    print("package=%s" % PACKAGE.relative_to(REPO))
    for leg in payload["legs"]:
        print("  %-32s start=%s atoms=%d" % (leg["leg"], leg["start"], leg["n_atoms"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
