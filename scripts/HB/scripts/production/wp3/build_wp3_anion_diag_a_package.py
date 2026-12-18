# -*- coding: utf-8 -*-
"""WP3 SMD 阴离子 A 档诊断包（Lead 2026-11-29 批准）。

A 档 = 两条腿各做一次 **同几何、VeryTightSCF、AnFreq 重启**（不重做 Opt）：
* DMC：几何已 15 圈 HURRAY（4/5），失败在 AnFreq 的 CP-SCF；用保存的 gbw 重启，换 SCF 档再试。
* DME：几何已 35 圈 HURRAY（4/5），AnFreq 有 −41.02 cm⁻¹ 虚频；换 SCF 档看虚频是否漂移/消失。

协议登记（Lead 裁决）：SCF 收敛档是**数值设置不是方法参数**，TightSCF→VeryTightSCF 属协议内技术重试，
但必须在腿备注写 ``scf_tolerance_tightened: TightSCF->VeryTightSCF`` + 触发原因 + 能量差实测；
物理判据不放松（五项 + 0 虚频 + 连通性）。

包只组装不提交；gbw 不复制到本地（体积大），提交脚本在集群侧从重跑目录拷贝。
"""

from __future__ import annotations

import hashlib
import json
import sys
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
RESULTS = WORK / "anion_retry_results"
PACKAGE = WORK / "anion_diag_a_v1"

RETRY_ROOT = "/project/pengqihang/wp3/anion_retry_v1/jobs"

LEGS = OrderedDict([
    ("DMC_smd_M_minus_diagA", {
        "source_leg": "DMC_smd_M_minus_retry_v2",
        "molecule": "C01", "name": "DMC",
        "trigger": "AnFreq 的 CP-SCF 响应方程不收敛（127 圈振荡后 SCF RESPONSE 错误终止）",
    }),
    ("DME_smd_M_minus_diagA", {
        "source_leg": "DME_smd_M_minus_retry_v2",
        "molecule": "C08", "name": "DME",
        "trigger": "AnFreq 出现 1 条 −41.02 cm**-1 虚频（端基甲基/终端扭转软模），用于判别数值噪声 vs 真鞍点",
    }),
])

#: 来自集群的输入 sha256（提交前用 sha256sum 取得，写进 manifest 供复核）
SOURCE_HASHES = {
    "DMC_smd_M_minus_retry_v2": {
        "job.gbw": "2bdf2cf885557c04a3b2a702a408ac0a4d1bfb66c4fcd7c609f5e1e62a553893",
        "job.xyz": "cd387553c9c58f71603455be85f8d969c82b36f642205b3643861dfe736299e4",
    },
    "DME_smd_M_minus_retry_v2": {
        "job.gbw": "0e10697b9e79890f34a5ec17edd82c6c8a237540c8258d4d4e179f11d1f3a462",
        "job.xyz": "c7e7470f85012605d653ec1e26df11dda4793298349dbf1ee31e323ca0788042",
    },
}

JOB_INP = """! wB97X-D4 def2-TZVPD AnFreq SMD(acetonitrile) VeryTightSCF SlowConv Moread
%maxcore 2000
%pal nprocs 4 end
%moinp "old.gbw"
%scf MaxIter 500 end
* xyzfile -1 2 geom.xyz
"""

SBATCH = """#!/bin/bash
#-------------------------------------------------------------------------------
# WP3 阴离子 A 档诊断：同几何 AnFreq 重启（VeryTightSCF）
#-------------------------------------------------------------------------------
#SBATCH --job-name=wp3_anion_diagA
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
JOB_DIR=$(sed -n "${IDX}p" "$PKG_DIR/diag_joblist.txt")
[ -z "$JOB_DIR" ] && { echo "no job for idx $IDX"; exit 3; }
SRC=$(sed -n "${IDX}p" "$PKG_DIR/diag_gbw_sources.txt")
WORK_DIR="$PKG_DIR/$JOB_DIR"
cd "$WORK_DIR" || exit 4
cp "$SRC/job.gbw" old.gbw || { echo "missing source gbw: $SRC/job.gbw"; exit 6; }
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

    rows = []
    joblist = []
    sources = []
    for leg, info in LEGS.items():
        source = RESULTS / info["source_leg"] / "job.xyz"
        if not source.is_file():
            raise SystemExit("missing final geometry: %s" % source)
        leg_dir = PACKAGE / "jobs" / leg
        leg_dir.mkdir(parents=True)
        (leg_dir / "geom.xyz").write_bytes(source.read_bytes())
        (leg_dir / "job.inp").write_text(JOB_INP, encoding="utf-8", newline="\n")
        (leg_dir / "inputs.sha256").write_text(
            "%s  geom.xyz\n%s  job.inp\n" % (
                sha256_file(leg_dir / "geom.xyz"), sha256_file(leg_dir / "job.inp")),
            encoding="utf-8", newline="\n")
        joblist.append("jobs/%s" % leg)
        sources.append("%s/%s" % (RETRY_ROOT, info["source_leg"]))
        rows.append(OrderedDict([
            ("leg", leg), ("molecule", info["molecule"]), ("name", info["name"]),
            ("source_leg", info["source_leg"]),
            ("geometry_source", "retry 的最终 job.xyz（几何已 HURRAY，不重做 Opt）"),
            ("source_sha256", SOURCE_HASHES[info["source_leg"]]),
            ("scf_tolerance_tightened", "TightSCF->VeryTightSCF"),
            ("trigger", info["trigger"]),
            ("protocol", "wB97X-D4/def2-TZVPD/AnFreq/SMD(acetonitrile), 4 cores, Moread + %scf MaxIter 500"),
            ("decision_rule", "DME：虚频消失或漂移 >5 cm-1 ⇒ 数值；稳定 -41±2 ⇒ 真鞍点。"
                              "DMC：能否正常出 AnFreq 与热化学。"),
        ]))

    (PACKAGE / "diag_joblist.txt").write_text("\n".join(joblist) + "\n", encoding="utf-8", newline="\n")
    (PACKAGE / "diag_gbw_sources.txt").write_text("\n".join(sources) + "\n", encoding="utf-8", newline="\n")
    (PACKAGE / "run_diag_a.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")

    payload = OrderedDict([
        ("schema", "wp3.anion_diag_a/v1"),
        ("authority", "Lead 2026-11-29：A 档立即执行；VeryTightSCF 算协议内技术重试但必须登记；物理判据不放松"),
        ("tier", "A"),
        ("scope", "2 条腿：DMC/DME × SMD M− 的同几何 AnFreq 重启"),
        ("legs", rows),
        ("cost", {"estimate_core_hours": "1.2-2.2", "cores": 4, "tier_policy": "A -> (不够) B -> (真鞍点) C"}),
        ("qc_gate", "同 fail-closed 门：五项 + AnFreq 3N/0 虚频 + 热化学 + 连通性；失败尝试不进成本模型"),
    ])
    (PACKAGE / "diag_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    return payload


def main() -> int:
    payload = build()
    print("package=%s" % PACKAGE.relative_to(REPO))
    for row in payload["legs"]:
        print("  %-28s source=%s" % (row["leg"], row["source_leg"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
