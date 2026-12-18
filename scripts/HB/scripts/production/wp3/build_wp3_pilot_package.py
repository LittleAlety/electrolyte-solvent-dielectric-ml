# -*- coding: utf-8 -*-
"""WP3 pilot 包构建器：授权分段要求的 8 条腿，**只组装不提交**。

Lead 2026-11-26 裁决的强制分段
------------------------------
先跑 pilot 8 腿（2 分子 × {气相 M opt_freq, SMD M_minus opt_freq, 气相 M+ 单点,
气相 M− 单点}，约 35 core-h）；pilot 实测单腿核时在模型 +25% 内才继续其余 Tier 1。
理由：气相 ×0.85 与单点 0.5 core-h 都是假设，144 条阴离子腿用的是 fallback 全局均值。

结构（两波，因为垂直单点必须落在中性气相极小上）
------------------------------------------------
* Wave A（互相独立）：2 条气相 M Opt+AnFreq + 2 条 SMD M− Opt+AnFreq；
* Wave B（依赖 A 的末几何）：4 条气相单点（M+ / M− at 气相 M 几何）。

起点来源（可追溯）
------------------
* 气相 M：`work/sampling/<NAME>/M/<basin>/xtbopt.xyz`（已登记 GFN2-xTB 采样层的最低盆地）；
* SMD M−：`work/wp3_production_20261126/xtb_anion/<NAME>/xtbopt.xyz`
  （GFN2-xTB 阴离子 Opt，`--chrg -1 --uhf 1`，从中性最低盆地出发）。

输出::

    work/wp3_production_20261126/pilot_package/
      jobs/<leg_id>/{job.inp,geom.xyz,inputs.sha256}
      pilot_manifest.json
      run_wave_a.sbatch
      README.md

用法::

    python scripts/production/wp3/build_wp3_pilot_package.py
    python scripts/production/wp3/build_wp3_pilot_package.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from electrolyte_ranking import wp3_production as wp3p  # noqa: E402
import build_wp3_manifest_v1 as manifest_builder  # noqa: E402

WORK = REPO / "work" / "wp3_production_20261126"
PACKAGE = WORK / "pilot_package"

#: pilot 分子与起点（相对仓库根）。气相 M 用采样层最低盆地，SMD M− 用 GFN2 阴离子 Opt 末几何。
PILOT = OrderedDict([
    ("C01", OrderedDict([
        ("name", "DMC"), ("n_atoms", 12),
        ("gas_m_start", "work/sampling/DMC/M/r2_c08/xtbopt.xyz"),
        ("gfn2_gas_m_energy_eh", -21.700480901005),
        ("anion_start", "work/wp3_production_20261126/xtb_anion/DMC/xtbopt.xyz"),
        ("gfn2_anion_energy_eh", -21.792723292668),
    ])),
    ("C08", OrderedDict([
        ("name", "DME"), ("n_atoms", 16),
        ("gas_m_start", "work/sampling/DME/M/r2_c14/xtbopt.xyz"),
        ("gfn2_gas_m_energy_eh", -21.772398110247),
        ("anion_start", "work/wp3_production_20261126/xtb_anion/DME/xtbopt.xyz"),
        ("gfn2_anion_energy_eh", -21.850866328608),
    ])),
])

#: 头部设置与既有生产输入一致（work/wp2prod/<NAME>/M/<NAME>_M.inp），只把基组/优化层级换成冻结值。
HEADER = "%maxcore 2000\n%pal nprocs 4 end\n%scf MaxIter 300 end\n"

#: 三条任务的 ORCA 关键字（AnFreq 只在 Opt 腿上；垂直单点是纯电子能）。
JOB_KEYWORDS = OrderedDict([
    ("gas_m_opt_freq", "! wB97X-D4 def2-TZVPD Opt VeryTightOpt AnFreq TightSCF SlowConv"),
    ("smd_anion_opt_freq",
     "! wB97X-D4 def2-TZVPD Opt VeryTightOpt AnFreq SMD(acetonitrile) TightSCF SlowConv"),
    ("gas_sp", "! wB97X-D4 def2-TZVPD TightSCF SlowConv"),
])

SLURM_HEADER = """#!/bin/bash
#-------------------------------------------------------------------------------
# WP3 pilot wave A（授权分段：pilot 8 腿的前 4 条）
# ORCA 自己起 mpirun，所以给 4 个 task slot，而不是 1 task + 4 cpu。
# 每个 array task 只跑一条腿，便于用 sacct 逐腿取 Elapsed 做核时校准。
#-------------------------------------------------------------------------------
#SBATCH --job-name=wp3_pilot_a
#SBATCH -p hpxg
#SBATCH -N 1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%A_%a.out

set -u
module load openmpi/5.0
source $HOME/project/soft/orca/env.sh

PKG_DIR="${SLURM_SUBMIT_DIR}"
IDX=${SLURM_ARRAY_TASK_ID}
JOB_DIR=$(sed -n "${IDX}p" "$PKG_DIR/wave_a_joblist.txt")
[ -z "$JOB_DIR" ] && { echo "no job for idx $IDX"; exit 3; }
WORK_DIR="$PKG_DIR/$JOB_DIR"
cd "$WORK_DIR" || exit 4
echo "task=$IDX dir=$JOB_DIR start=$(date -u +%FT%TZ)"
$ORCA_DIR/orca job.inp > job.out 2>&1
RC=$?
OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)
echo "task=$IDX dir=$JOB_DIR exit=$RC normal_termination=$OK end=$(date -u +%FT%TZ)"
[ "$OK" -ge 1 ] || exit 5
"""


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_xyz(path: Path) -> str:
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    body = lines[2:2 + n]
    if len(body) != n:
        raise SystemExit("%s: expected %d atoms, found %d" % (path, n, len(body)))
    return "\n".join(body)


def orca_input(keyword: str, charge: int, multiplicity: int, geometry: str) -> str:
    return "%s\n%s* xyz %d %d\n%s\n*\n" % (
        keyword, HEADER.replace("%maxcore 2000\n", "%maxcore 2000\n", 1),
        charge, multiplicity, geometry,
    )


def leg_specs() -> list[OrderedDict]:
    legs: list[OrderedDict] = []
    for mol_id, info in PILOT.items():
        state_m = wp3p.CHARGE_STATES["M"]
        state_plus = wp3p.CHARGE_STATES["M_plus"]
        state_minus = wp3p.CHARGE_STATES["M_minus"]
        legs.append(OrderedDict([
            ("leg_id", "%s_gas_M_opt_freq" % info["name"]),
            ("mol_id", mol_id), ("name", info["name"]), ("wave", "A"),
            ("state", "M"), ("charge", state_m.charge), ("multiplicity", state_m.multiplicity),
            ("job", "gas_m_opt_freq"), ("medium", "P1"), ("n_atoms", info["n_atoms"]),
            ("start", info["gas_m_start"]),
        ]))
        legs.append(OrderedDict([
            ("leg_id", "%s_smd_M_minus_opt_freq" % info["name"]),
            ("mol_id", mol_id), ("name", info["name"]), ("wave", "A"),
            ("state", "M_minus"), ("charge", state_minus.charge),
            ("multiplicity", state_minus.multiplicity),
            ("job", "smd_anion_opt_freq"), ("medium", "P2"), ("n_atoms", info["n_atoms"]),
            ("start", info["anion_start"]),
        ]))
        for state, tag in ((state_plus, "M_plus"), (state_minus, "M_minus")):
            legs.append(OrderedDict([
                ("leg_id", "%s_gas_%s_sp_at_gasM" % (info["name"], tag)),
                ("mol_id", mol_id), ("name", info["name"]), ("wave", "B"),
                ("state", tag), ("charge", state.charge), ("multiplicity", state.multiplicity),
                ("job", "gas_sp"), ("medium", "P1"), ("n_atoms", info["n_atoms"]),
                ("start", "wave_A:%s_gas_M_opt_freq/geom_final.xyz" % info["name"]),
            ]))
    return legs


def expected_leg_core_hours(leg: dict) -> tuple[float, str]:
    measured = manifest_builder.measured_opt_freq_core_hours()
    model = manifest_builder.COST_MODEL
    if leg["job"] == "gas_sp":
        return model["sp_core_hours"], "model.sp_core_hours (assumption)"
    unit, evidence = manifest_builder.state_unit_cost(leg["state"], measured)
    if leg["medium"] == "P1":
        return unit * model["gas_factor"], evidence + " * gas_factor"
    return unit, evidence


def build() -> dict:
    legs = leg_specs()
    joblist_lines: list[str] = []
    for leg in legs:
        if leg["wave"] != "A":
            continue
        joblist_lines.append("jobs/%s" % leg["leg_id"])

    if PACKAGE.exists():
        for stale in sorted(PACKAGE.rglob("*"), reverse=True):
            if stale.is_file():
                stale.unlink()
            elif stale.is_dir():
                stale.rmdir()

    records = []
    for leg in legs:
        leg_dir = PACKAGE / "jobs" / leg["leg_id"]
        leg_dir.mkdir(parents=True, exist_ok=True)
        if leg["wave"] == "A":
            start = REPO / leg["start"]
            if not start.is_file():
                raise SystemExit("missing start geometry %s" % start)
            geometry = read_xyz(start)
            (leg_dir / "geom.xyz").write_text(geometry + "\n", encoding="utf-8", newline="\n")
            # 起点也复制进 job 目录，inputs.sha256 才能自包含地 -c 通过
            (leg_dir / "start.xyz").write_bytes(start.read_bytes())
            keyword = JOB_KEYWORDS[leg["job"]]
            (leg_dir / "job.inp").write_text(
                orca_input(keyword, leg["charge"], leg["multiplicity"], geometry),
                encoding="utf-8", newline="\n")
            hashes = ["%s  geom.xyz" % sha256_file(leg_dir / "geom.xyz"),
                      "%s  job.inp" % sha256_file(leg_dir / "job.inp"),
                      "%s  start.xyz" % sha256_file(start)]
            (leg_dir / "inputs.sha256").write_text("\n".join(hashes) + "\n",
                                                   encoding="utf-8", newline="\n")
            start_pin = OrderedDict([
                ("path", leg["start"]),
                ("sha256", sha256_file(start)),
                ("n_atoms", leg["n_atoms"]),
            ])
        else:
            start_pin = OrderedDict([("path", leg["start"]), ("note", "wave B 起点由 wave A 末几何生成")])
        unit, evidence = expected_leg_core_hours(leg)
        record = OrderedDict(leg)
        record["start_pin"] = start_pin
        record["orca_keywords"] = JOB_KEYWORDS[leg["job"]]
        record["expected_core_hours"] = round(unit, 3)
        record["expected_evidence"] = evidence
        records.append(record)

    (PACKAGE / "wave_a_joblist.txt").write_text("\n".join(joblist_lines) + "\n",
                                                encoding="utf-8", newline="\n")
    (PACKAGE / "run_wave_a.sbatch").write_text(SLURM_HEADER, encoding="utf-8", newline="\n")

    total_model = sum(record["expected_core_hours"] for record in records)
    payload = OrderedDict([
        ("schema", "wp3.pilot_package/v1"),
        ("created_at_utc", datetime.now(timezone.utc).isoformat()),
        ("batch_id", "wp3_redox_production_v1"),
        ("purpose", "授权分段 pilot：2 分子 × {气相 M opt_freq, SMD M− opt_freq, 气相 M+ 单点, 气相 M− 单点}"),
        ("gate", OrderedDict([
            ("rule", "pilot 实测单腿核时在模型 +25% 内才继续其余 Tier 1"),
            ("tolerance_fraction", 0.25),
            ("model_total_core_hours", round(total_model, 2)),
            ("lead_estimate_core_hours", 35.0),
        ])),
        ("protocol", OrderedDict([
            ("functional", wp3p.PRODUCTION_FUNCTIONAL),
            ("basis", wp3p.PRODUCTION_BASIS),
            ("opt", wp3p.PRODUCTION_OPT_KEYWORD),
            ("freq", wp3p.PRODUCTION_FREQ_KEYWORD),
            ("scf", wp3p.PRODUCTION_SCF_KEYWORD),
            ("solvent_p2", wp3p.MEDIA["P2"]),
            ("solvent_p1", wp3p.MEDIA["P1"]),
        ])),
        ("waves", OrderedDict([
            ("A", [record["leg_id"] for record in records if record["wave"] == "A"]),
            ("B", [record["leg_id"] for record in records if record["wave"] == "B"]),
        ])),
        ("legs", records),
        ("qc_fields_to_record", [
            "sacct Elapsed + AllocCPUS（核时 = Elapsed_h × 4）",
            "ORCA 正常终止 + SCF 收敛",
            "五项几何阈值最终数值（TolE/MaxG/RMSG/MaxD/RMSD）",
            "频率：3N 模式、0 虚频、AnFreq 解析 Hessian",
            "电荷/多重度、<S**2>、最终电子能",
            "阴离子：E(M−)−E(M) 符号与数值（垂直）、几何是否保持完整",
        ]),
    ])
    PACKAGE.mkdir(parents=True, exist_ok=True)
    (PACKAGE / "pilot_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    (PACKAGE / "README.md").write_text(render_readme(payload), encoding="utf-8", newline="\n")
    return payload


def render_readme(payload: dict) -> str:
    lines = ["# WP3 pilot 包（8 腿，待提交）", ""]
    lines.append("- 模型合计：%.2f core-h（Lead 估计 %.0f core-h）" % (
        payload["gate"]["model_total_core_hours"], payload["gate"]["lead_estimate_core_hours"]))
    lines.append("- 继续门槛：%s" % payload["gate"]["rule"])
    lines.append("")
    lines.append("| 波 | 腿 | 态 | 任务 | 起点 | 模型核时 |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for leg in payload["legs"]:
        lines.append("| %s | `%s` | %s | %s | %s | %.3f |" % (
            leg["wave"], leg["leg_id"], leg["state"], leg["job"],
            leg["start_pin"].get("path", leg["start"]), leg["expected_core_hours"]))
    lines.append("")
    lines.append("## 提交顺序")
    lines.append("")
    lines.append("1. 等 b742 数组作业结束（不抢占、不取消）；")
    lines.append("2. `scp -r` 本包到集群，`sbatch --array=1-4 run_wave_a.sbatch`；")
    lines.append("3. wave A 完成后，用 `*.xyz` 末几何生成 wave B 的 4 个单点输入并提交；")
    lines.append("4. 用 `sacct` 逐腿取 Elapsed/AllocCPUS 算实测核时，与模型比对 +25% 门槛。")
    lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只构建并打印摘要，不写文件树")
    args = parser.parse_args(argv)
    payload = build()
    print("package=%s" % PACKAGE.relative_to(REPO))
    print("legs=%d waves=%s" % (len(payload["legs"]), dict(
        (wave, len(items)) for wave, items in payload["waves"].items())))
    print("model_total_core_hours=%.2f" % payload["gate"]["model_total_core_hours"])
    for leg in payload["legs"]:
        print("  %s %-28s %-22s %8.3f core-h" % (
            leg["wave"], leg["leg_id"], leg["job"], leg["expected_core_hours"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
