# -*- coding: utf-8 -*-
"""WP3 wave B：4 条气相单点（Lead 2026-11-30 授权立即补跑）。

* 起点：wave A 已 HURRAY 收敛的气相 M 末几何（``pilot_results/<leg>/job.xyz``）；
* 只做单点，不优化、不算频率：``! wB97X-D4 def2-TZVPD TightSCF SlowConv``；
* 4 条一起提交（array 1-4），2 核/条（≤4），预计 5-10 分钟/条；
* 特别说明：DME 的 M− 单点照跑（气相势能面与 SMD 不同）；若能量离谱/SCF 不收敛，
  只报结果、不硬救。

输出：``work/wp3_production_20261126/wave_b_v1/**``；提交后由调用方记录 JobID。
"""

from __future__ import annotations

import hashlib
import json
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
PILOT_RESULTS = WORK / "pilot_results"
PACKAGE = WORK / "wave_b_v1"

LEGS = OrderedDict([
    ("DMC_gas_M_plus_sp_at_gasM", {"name": "DMC", "mol": "C01", "charge": 1, "mult": 2,
                                   "start": "DMC_gas_M_opt_freq"}),
    ("DMC_gas_M_minus_sp_at_gasM", {"name": "DMC", "mol": "C01", "charge": -1, "mult": 2,
                                    "start": "DMC_gas_M_opt_freq"}),
    ("DME_gas_M_plus_sp_at_gasM", {"name": "DME", "mol": "C08", "charge": 1, "mult": 2,
                                   "start": "DME_gas_M_opt_freq"}),
    ("DME_gas_M_minus_sp_at_gasM", {"name": "DME", "mol": "C08", "charge": -1, "mult": 2,
                                    "start": "DME_gas_M_opt_freq"}),
])

KEYWORDS = "! wB97X-D4 def2-TZVPD TightSCF SlowConv"
HEADER = "%maxcore 2000\n%pal nprocs 2 end\n"

SBATCH = """#!/bin/bash
#-------------------------------------------------------------------------------
# WP3 wave B：4 条气相单点（Lead 2026-11-30 授权）
#-------------------------------------------------------------------------------
#SBATCH --job-name=wp3_waveB
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --array=1-4
#SBATCH --output=slurm-%A_%a.out

set -u
module load openmpi/5.0
source $HOME/project/soft/orca/env.sh
PKG_DIR="${SLURM_SUBMIT_DIR}"
IDX=${SLURM_ARRAY_TASK_ID}
JOB_DIR=$(sed -n "${IDX}p" "$PKG_DIR/wave_b_joblist.txt")
[ -z "$JOB_DIR" ] && { echo "no job for idx $IDX"; exit 3; }
cd "$PKG_DIR/$JOB_DIR" || exit 4
echo "task=$IDX dir=$JOB_DIR start=$(date -u +%FT%TZ)"
$ORCA_DIR/orca job.inp > job.out 2>&1
RC=$?
OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)
echo "task=$IDX exit=$RC normal=$OK end=$(date -u +%FT%TZ)"
[ "$OK" -ge 1 ] || exit 5
"""


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build() -> dict:
    if PACKAGE.exists():
        for stale in sorted(PACKAGE.rglob("*"), reverse=True):
            if stale.is_file():
                stale.unlink()
            elif stale.is_dir():
                stale.rmdir()
    PACKAGE.mkdir(parents=True, exist_ok=True)

    rows, joblist = [], []
    for leg, info in LEGS.items():
        start = PILOT_RESULTS / info["start"] / "job.xyz"
        if not start.is_file():
            raise SystemExit("missing wave A geometry: %s" % start)
        text = start.read_text(encoding="utf-8")
        lines = text.splitlines()
        n = int(lines[0].strip())
        body = "\n".join(lines[2:2 + n])
        leg_dir = PACKAGE / "jobs" / leg
        leg_dir.mkdir(parents=True)
        (leg_dir / "geom.xyz").write_bytes(start.read_bytes())
        (leg_dir / "start.xyz").write_bytes(start.read_bytes())
        (leg_dir / "job.inp").write_text(
            "%s\n%s* xyzfile %d %d geom.xyz\n" % (KEYWORDS, HEADER, info["charge"], info["mult"]),
            encoding="utf-8", newline="\n")
        (leg_dir / "inputs.sha256").write_text(
            "%s  geom.xyz\n%s  job.inp\n" % (sha256_file(leg_dir / "geom.xyz"),
                                             sha256_file(leg_dir / "job.inp")),
            encoding="utf-8", newline="\n")
        joblist.append("jobs/%s" % leg)
        rows.append(OrderedDict([
            ("leg", leg), ("molecule", info["name"]), ("mol_id", info["mol"]),
            ("charge", info["charge"]), ("multiplicity", info["mult"]),
            ("medium", "P1 gas"), ("job", "gas_sp"),
            ("start", "pilot_results/%s/job.xyz" % info["start"]),
            ("start_sha256", sha256_file(start)), ("n_atoms", n),
            ("expected_core_hours", 0.5),
        ]))

    (PACKAGE / "wave_b_joblist.txt").write_text("\n".join(joblist) + "\n",
                                                encoding="utf-8", newline="\n")
    (PACKAGE / "run_wave_b.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")
    payload = OrderedDict([
        ("schema", "wp3.wave_b/v1"),
        ("authority", "Lead 2026-11-30：wave B 4 条气相单点立即补跑；起点用 wave A 气相 M 末几何；只 SP 不 Opt/Freq"),
        ("legs", rows),
        ("protocol", {"functional": "wB97X-D4", "basis": "def2-TZVPD", "scf": "TightSCF SlowConv",
                      "cores_per_leg": 2, "time_limit": "00:20:00"}),
        ("notes", [
            "DME 的 M− 单点照跑（气相势能面与 SMD 不同）；若能量离谱/SCF 不收敛，只报结果不硬救。",
            "成本按实测记录；不认证成本模型（wave B 的 0.5 是模型假设）。",
        ]),
    ])
    (PACKAGE / "wave_b_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    return payload


def main() -> int:
    payload = build()
    print("package=%s" % PACKAGE.relative_to(REPO))
    for row in payload["legs"]:
        print("  %-32s q=%+d mult=%d atoms=%d" % (row["leg"], row["charge"], row["multiplicity"], row["n_atoms"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
