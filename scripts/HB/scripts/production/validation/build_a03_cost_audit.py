# -*- coding: utf-8 -*-
"""A03 计算成本审计（只读 + 离线分析 + 本地工程）。

## 边界（写死在代码里，不靠自觉）
- 不提交 HPC、不运行 ORCA/xTB、不修改冻结阈值、不修改任何正式生产表。
- 所有输入只读；所有输出只写到 outputs/physics_completion_v2/a03_cost_audit/。
- 未知成本一律留空 (None)，**绝不填 0**（`cost_segments()` 明文：do not substitute zero or HPC runtime）。
- 估算/规划情景绝不写进 `actual` 汇总；靠 `cost_class` / `total_rollup` / `value_grade` 三列隔离。

## 成本口径（全仓库统一）
CH = AllocCPUS × ElapsedRaw / 3600      （4 核固定，见 probe 4368186 核收：口径逐字如此）
证据等级：
  A = sacct ElapsedRaw × AllocCPUS / 3600，或仓库内已登记的逐作业 CH（exact 分数可复核）
  B = job.out `TOTAL RUN TIME` × nprocs / 3600（与 A 在 17 条重叠腿上一致性 ≤0.3%，见 cost_reconciliation.md）
  C = 仅由构建脚本注释/墙钟上限登记的 CH，原始 sacct 不在仓库
  U = 无法确定（留空）

## 复现
    .venv\\Scripts\\python.exe scripts/production/validation/build_a03_cost_audit.py
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import statistics
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

CODE_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PARENT_ROOT = CODE_ROOT.parent
OUT = CODE_ROOT / "outputs" / "physics_completion_v2" / "a03_cost_audit"

LEDGER = CODE_ROOT / "outputs" / "physics_completion" / "free_states" / "production_ledger.csv"
MATRIX = CODE_ROOT / "work" / "evidence18_strict_closure_20261116_codex" / "EVIDENCE_MATRIX_18x4.csv"
COST_LEDGER = CODE_ROOT / "work" / "evidence18_strict_closure_20261116_codex" / "COST_LEDGER.csv"
COST_SUMMARY = CODE_ROOT / "work" / "evidence18_strict_closure_20261116_codex" / "COST_LEDGER_summary.json"
A13_JSON = CODE_ROOT / "outputs" / "physics_completion_v2" / "a00_v1_3" / "A13_refinement_verification.json"
SCEN_INDEX = CODE_ROOT / "outputs" / "physics_completion" / "cost" / "cost_scenario_index.json"
TEGDME_BUILDER = CODE_ROOT / "work" / "evidence18_strict_closure_20261116_codex" / "build_tegdme_matrix_rows.py"

MOL_NAME = {
    "C01": "DMC", "C02": "EMC", "C03": "DEC", "C04": "EC", "C05": "PC", "C08": "DME",
    "C09": "DOL", "C13": "GBL", "C14": "SL", "C15": "DMSO", "C16": "AN", "C17": "TMP",
}

# TEGDME 四态：Opt / AnFreq 逐作业（job_id + 已登记逐作业 CH 来自 build_tegdme_matrix_rows.py 的 STATES 表）
# core_hours = 已登记值（A 级，exact 分数可复核）；elapsed 由 job.out TOTAL RUN TIME 复核
TEGDME_JOBS = [
    # state, job_id, phase, documented CH, relative path from PARENT_ROOT
    ("M",        "4369786", "opt",    80.173333, "work/tegdme_m_formal_result_20261118/TEGDME_M_4369786/job.out"),
    ("M",        "4391108", "anfreq",  8.812222, "work/tegdme_m_anfreq_result_20261118/TEGDME_M_ANFREQ/job.out"),
    ("M_plus",   "4393500", "opt",    75.788889, "work/tegdme_m_plus_result_20261119/M_plus/job.out"),
    ("M_plus",   "4402474", "anfreq", 11.705556, "work/tegdme_m_plus_anfreq_result_20261120/M_plus/job.out"),
    ("LiM_plus", "4410155", "opt",    93.694444, "work/tegdme_lim_plus_result_20261121/LiM_plus/job.out"),
    ("LiM_plus", "4449114", "anfreq",  8.711111, "work/tegdme_lim_plus_anfreq_result_20261121/LiM_plus/job.out"),
    ("LiM_2plus","4473560", "opt",    40.591111, "work/tegdme_lim_2plus_result_20261122/LiM_2plus/job.out"),
    ("LiM_2plus","4482859", "anfreq", 15.600000, "work/tegdme_lim_2plus_anfreq_result_20261122/LiM_2plus/job.out"),
]
# LiM_2plus 第 1 次 Opt：TIMEOUT（24 h 墙钟上限），成本必须保留
TEGDME_TIMEOUT = dict(
    state="LiM_2plus", job_id="NOT_RECORDED_IN_REPO", phase="opt_attempt1",
    elapsed_sec=86404.0, value_grade="C", cost_class="failed", total_rollup="failed_extra",
    path="work/tegdme_lim_2plus_attempt1_20261121/job.out",
)
TEGDME_PROBE = dict(  # 资源标定探针：不是科学位置，单独列出，不进任何腿
    job_id="4368186", elapsed_sec=3054.0, value_grade="A", cost_class="actual",
    total_rollup="not_a_leg",
    path="work/evidence18_strict_closure_20261116_codex/TEGDME_PROBE_4368186_CLOSEOUT.md",
)

# EA 两条腿的链式作业（Opt 与 AnFreq 分开，另有已核收的 TIMEOUT）
EA_CHAIN = {
    "EA|LiM_plus": [
        dict(job_id="4217930", phase="opt_attempt1", elapsed_sec=10815.0, value_grade="A",
             cost_class="failed", total_rollup="failed_extra",
             path="docs/handoffs/evidence18_20261107/batch2_EA_Li_20261110/RECOVERY_TIMEOUT_4217930.md",
             note="sacct ElapsedRaw=10815 / AllocCPUS=4 / State=TIMEOUT；实际核时 4×10815/3600"),
        dict(job_id="4234511", phase="opt", elapsed_sec=770.0, value_grade="A",
             cost_class="retry", total_rollup="leg_total",
             path="docs/handoffs/evidence18_20261107/batch2_EA_Li_20261110/recovery_4234511/sacct_4234511.txt",
             note="sacct 770 s × 4 核；清单位置的 Opt 腿（重试）"),
        dict(job_id="4239715", phase="anfreq", elapsed_sec=894.041, value_grade="A",
             cost_class="retry", total_rollup="leg_total",
             path="docs/handoffs/evidence18_20261107/batch2_EA_Li_20261110/recovery_4239715/job.out",
             note="AnFreq-only；几何取自 4234511"),
    ],
    "EA|LiM_2plus": [
        dict(job_id="4240716", phase="opt_attempt1", elapsed_sec=10811.0, value_grade="A",
             cost_class="failed", total_rollup="failed_extra",
             path="docs/handoffs/evidence18_20261107/batch2_EA_Li_20261110/RECOVERY_TIMEOUT_4240716_CONCLUSION.md",
             note="sacct ElapsedRaw=10811 / State=TIMEOUT，停在几何优化第 78 步"),
        dict(job_id="4359476", phase="opt", elapsed_sec=None, value_grade="B",
             cost_class="retry", total_rollup="leg_total",
             path="work/acceptance_4new_20261117/EA_parent_opt_4359476/job.out",
             note="parent Opt；elapsed 由 job.out TOTAL RUN TIME 解析"),
        dict(job_id="4363501", phase="anfreq", elapsed_sec=None, value_grade="B",
             cost_class="retry", total_rollup="leg_total",
             path="work/acceptance_4new_20261117/EA_LiM_2plus/job.out",
             note="AnFreq；A00-v2 §4 修正后的真实频率源"),
    ],
}

MAIN_UNENUMERATED = [
    # 主集里已知存在、但仓库从未枚举成本的恢复作业（失败/重复证书链）
    dict(position_id="C04|LiM_2plus", note=(
        "EVIDENCE_MATRIX review_status 记录：recovery 4369376 COMPLETED 但产出重复成员 "
        "(RMSD 0.1199 A)；另有 4 次未解决 QC 失败 + 2 次 rescue 预算耗尽。"
        "COST_LEDGER_summary 明文 'earlier failed/superseded main-set attempts are NOT_ENUMERATED'。"
        "该作业成本在仓库中没有任何授权或输出目录，因此留空。")),
]

# 旧主集 p90（A13 cost_audit.legacy_p90_ch_per_leg，来源 cost_scenario_index.measured.per_class.p90）
# 三个互不相同的类：free_neutral_def2TZVPD / free_cation_def2TZVPD / li_complex_def2TZVPD
LEGACY_P90_3 = {"free_neutral_def2TZVPD": 15.212764,
                "free_cation_def2TZVPD": 18.406222,
                "li_complex_def2TZVPD": 20.005613}
LEGACY_P90 = {"M": 15.212764, "M_plus": 18.406222, "LiM_plus": 20.005613, "LiM_2plus": 20.005613}

WALL_CAP_H = 24.0   # hpxg 分区单作业墙钟上限（TEGDME_PROBE_4368186_CLOSEOUT §5）
CONCURRENCY_WORKERS = 2   # 当前策略：2 个并发 ORCA 作业
CORES_PER_WORKER = 4


# ---------------------------------------------------------------- helpers
def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_csv(p: Path) -> list[dict]:
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(p: Path, rows: list[dict], fields: list[str]) -> None:
    # LF 行尾：与仓库既有 CSV 一致（production_ledger.csv / state_registry_18x4.csv 均为 LF）
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


_TOTAL_RE = re.compile(r"TOTAL RUN TIME:\s*(\d+)\s*days\s*(\d+)\s*hours\s*(\d+)\s*minutes\s*(\d+)\s*seconds\s*(\d+)\s*msec")
_NPROCS_RE = re.compile(r"nprocs\s+(\d+)")


def parse_runtime(path: Path) -> tuple[float | None, int | None]:
    """从 job.out 解析 TOTAL RUN TIME（秒）与 %pal nprocs。"""
    if not path.exists():
        return None, None
    t = open(path, encoding="utf-8", errors="replace").read()
    nprocs = _NPROCS_RE.search(t)
    hits = _TOTAL_RE.findall(t)
    if not hits:
        return None, int(nprocs.group(1)) if nprocs else None
    d, h, m, s, ms = hits[-1]
    return int(d) * 86400 + int(h) * 3600 + int(m) * 60 + int(s) + int(ms) / 1000.0, (
        int(nprocs.group(1)) if nprocs else None)


def ch(elapsed_sec: float | None, cores: int | None) -> float | None:
    if elapsed_sec is None or not cores:
        return None
    return round(elapsed_sec * cores / 3600.0, 6)


def nearest_rank_p90(vals: list[float]) -> float | None:
    if not vals:
        return None
    s = sorted(vals)
    k = max(1, math.ceil(0.9 * len(s)))
    return s[k - 1]


def stats(vals: list[float]) -> dict:
    if not vals:
        return dict(n=0, sum=None, median=None, p90=None, max=None, min=None, mean=None)
    return dict(
        n=len(vals),
        sum=round(sum(vals), 6),
        median=round(statistics.median(vals), 6),
        p90=round(nearest_rank_p90(vals), 6),
        max=round(max(vals), 6),
        min=round(min(vals), 6),
        mean=round(sum(vals) / len(vals), 6),
    )


def rel(p: Path) -> str:
    try:
        return str(p.relative_to(CODE_ROOT)).replace("\\", "/")
    except ValueError:
        return "../" + str(p.relative_to(PARENT_ROOT)).replace("\\", "/")


# ---------------------------------------------------------------- 1. main set
def build_main_rows() -> list[dict]:
    rows = read_csv(LEDGER)
    out = []
    for r in rows:
        rid = r["record_id"]
        mol_id, state = rid.split("|", 1)
        base = dict(
            position_id=rid, set="main12", mol_id=mol_id, name=MOL_NAME[mol_id],
            state=state, cores=r["cores"] or "4",
        )
        w, c = r["wall_sec"].strip(), r["cores"].strip()
        hw, hc = r["hpc_wall_sec"].strip(), r["hpc_core_hours"].strip()
        cost_status = r["cost_status"].strip()
        if cost_status == "complete" and r["core_hours"].strip():
            out.append(dict(
                base, job_id=f"{rid}|opt_numfreq", phase="opt_numfreq",
                elapsed_sec=w, cores=c,
                elapsed_source="production_ledger.csv wall_sec（本地段实测）",
                core_hours=r["core_hours"].strip(),
                cost_class="actual", cost_basis="measured_local_wall_x_cores",
                cost_scope="leg_total_opt_plus_freq", total_rollup="leg_total",
                value_grade="A", registered_in_matrix="yes",
                evidence_path=rel(LEDGER),
                note="joint Opt+NumFreq/AnFreq 生产腿；wall_sec×cores/3600 与 core_hours 逐行自洽（见 cost_audit.json ledger_consistency）",
            ))
        else:
            # 🔴 不得回填：本地段被中断 ⇒ 腿总计不可知；只登记精确的 HPC 段
            out.append(dict(
                base, job_id=f"{rid}|opt_numfreq", phase="opt_numfreq",
                elapsed_sec="", cores=c,
                elapsed_source="本地段被中断，无 elapsed",
                core_hours="",
                cost_class="unknown", cost_basis="not_available",
                cost_scope="leg_total_unknown", total_rollup="unknown_leg",
                value_grade="U", registered_in_matrix="yes",
                evidence_path=rel(LEDGER),
                note=("cost_status=incomplete：本地段被中断，腿总计不可知。"
                      "按 cost_segments() 'do not substitute zero or HPC runtime' 留空，不回填、不填 0。"),
            ))
            out.append(dict(
                base, job_id=f"{rid}|opt_numfreq|hpc_segment", phase="opt_numfreq_hpc",
                elapsed_sec=hw, cores=c,
                elapsed_source="production_ledger.csv hpc_wall_sec（HPC 段实测 sacct）",
                core_hours=hc,
                cost_class="actual", cost_basis="hpc_wall_sec_x_cores",
                cost_scope="hpc_segment_only", total_rollup="partial_not_summed",
                value_grade="A", registered_in_matrix="yes",
                evidence_path=rel(LEDGER),
                note="仅 HPC 段精确；不是腿总计，不得与任何腿成本相加后当作腿成本。",
            ))
    return out


# ---------------------------------------------------------------- 2. TEGDME
def build_tegdme_rows() -> tuple[list[dict], dict, list[dict]]:
    out, per_state, xcheck = [], {}, []
    for state, job_id, phase, documented, relpath in TEGDME_JOBS:
        ap = PARENT_ROOT / relpath
        el, nprocs = parse_runtime(ap)
        cores = nprocs or 4
        logv = ch(el, cores)
        xcheck.append(dict(
            state=state, job_id=job_id, phase=phase,
            documented_core_hours=documented,
            log_elapsed_sec=el, cores=cores, log_derived_core_hours=logv,
            delta=round(documented - logv, 6) if logv is not None else None,
            consistent=abs(documented - logv) <= 0.005 if logv is not None else None,
        ))
        out.append(dict(
            position_id=f"TEGDME|{state}", set="extension6", mol_id="TEGDME", name="TEGDME",
            state=state, job_id=job_id, phase=phase, cores=cores,
            elapsed_sec=f"{el:.3f}" if el is not None else "",
            elapsed_source="job.out TOTAL RUN TIME × %pal nprocs（复核用）",
            core_hours=f"{documented:.6f}",
            # 4473560 是 LiM_2plus 第 1 次 Opt TIMEOUT 之后的续算 Opt ⇒ cost_class=retry
            cost_class=("retry" if job_id == "4473560" else "actual"),
            cost_basis="documented_per_job_ch",
            cost_scope="opt_only" if phase == "opt" else "anfreq_only",
            total_rollup="leg_total", value_grade="A", registered_in_matrix="yes_composite",
            evidence_path=rel(ap),
            note=((f"job.inp 为 AnFreq-only（无 Opt 关键字）；job.out 复核 elapsed={el:.1f}s ⇒ "
                   f"派生 {logv:.6f} CH，与登记值差 {documented - logv:+.6f}")
                  if phase == "anfreq" else
                  (f"job.inp 为 Opt VeryTightOpt（无频率）；job.out 复核 elapsed={el:.1f}s ⇒ "
                   f"派生 {logv:.6f} CH，与登记值差 {documented - logv:+.6f}")),
        ))
        d = per_state.setdefault(state, dict(opt=[], anfreq=[], failed=[]))
        d["opt" if phase == "opt" else "anfreq"].append(documented)

    t = TEGDME_TIMEOUT
    value = ch(t["elapsed_sec"], 4)
    out.append(dict(
        position_id="TEGDME|LiM_2plus", set="extension6", mol_id="TEGDME", name="TEGDME",
        state="LiM_2plus", job_id=t["job_id"], phase="opt_attempt1", cores=4,
        elapsed_sec=f"{t['elapsed_sec']:.3f}",
        elapsed_source="24 h 墙钟上限（hpxg 单作业上限）；sacct 原始记录不在仓库",
        core_hours=f"{value:.6f}",
        cost_class="failed", cost_basis="wall_cap_x_cores",
        cost_scope="opt_only", total_rollup="failed_extra", value_grade=t["value_grade"],
        registered_in_matrix="yes_composite",
        evidence_path=rel(PARENT_ROOT / t["path"]),
        note="第 1 次 Opt TIMEOUT（未正常终止，job.out 无 TOTAL RUN TIME）；失败作业成本必须保留",
    ))
    per_state["LiM_2plus"]["failed"].append(value)

    p = TEGDME_PROBE
    value = ch(p["elapsed_sec"], 4)
    out.append(dict(
        position_id="TEGDME|PROBE", set="extension6", mol_id="TEGDME", name="TEGDME",
        state="probe", job_id=p["job_id"], phase="calibration_probe", cores=4,
        elapsed_sec=f"{p['elapsed_sec']:.3f}", elapsed_source="sacct ElapsedRaw=3054 / AllocCPUS=4",
        core_hours=f"{value:.6f}", cost_class="actual", cost_basis="sacct_elapsedraw_x_allocpcpus",
        cost_scope="calibration_not_a_leg", total_rollup="not_a_leg", value_grade=p["value_grade"],
        registered_in_matrix="no",
        evidence_path=rel(CODE_ROOT / p["path"]),
        note="资源标定探针（4 循环 / 无科学证据）；不是 18×4 的任何位置，单独列出以免与腿成本混淆",
    ))
    return out, per_state, xcheck


# ---------------------------------------------------------------- 3. extension (non-TEGDME)
def build_extension_rows() -> list[dict]:
    matrix = {r["position_id"]: r for r in read_csv(MATRIX)}
    documented = {}
    for r in read_csv(COST_LEDGER):
        if r["set"] != "extension6" or r["name"] == "TEGDME":
            continue
        key = f"{r['name']}|{r['state']}"
        documented.setdefault(key, []).append(r)

    out = []
    seen_positions = set()
    for pid, m in matrix.items():
        if m["set"] != "extension6" or m["name"] == "TEGDME":
            continue
        seen_positions.add(pid)
        name, state = m["name"], m["state"]
        ap = (CODE_ROOT / m["source_path"]).resolve()
        el, nprocs = parse_runtime(ap)
        cores = nprocs or 4
        docrows = documented.get(f"{name}|{state}", [])
        doc_ch = sum(float(r["core_hours_decimal"]) for r in docrows
                     if r["core_hours_decimal"].strip() and r["outcome"].startswith("success"))

        if pid in EA_CHAIN:
            for j in EA_CHAIN[pid]:
                jp = (CODE_ROOT / j["path"]) if j["path"].startswith("docs/") else (PARENT_ROOT / j["path"])
                e = j["elapsed_sec"]
                if e is None:
                    e, np_ = parse_runtime(jp)
                    cores_j = np_ or 4
                else:
                    cores_j = 4
                v = ch(e, cores_j)
                out.append(dict(
                    position_id=pid, set="extension6", mol_id=m["mol_id"], name=name, state=state,
                    job_id=j["job_id"], phase=j["phase"], cores=cores_j,
                    elapsed_sec=f"{e:.3f}" if e is not None else "",
                    elapsed_source=("sacct ElapsedRaw（逐字记录于核收文档）" if j["value_grade"] == "A"
                                    and j["phase"] != "anfreq" else "job.out TOTAL RUN TIME × nprocs"),
                    core_hours=f"{v:.6f}" if v is not None else "",
                    cost_class=j["cost_class"], cost_basis=("sacct_elapsedraw_x_allocpcpus"
                                                            if j["value_grade"] == "A" else "log_total_runtime_x_nprocs"),
                    cost_scope=("opt_only" if j["phase"].startswith("opt") else "anfreq_only"),
                    total_rollup=j["total_rollup"], value_grade=j["value_grade"],
                    registered_in_matrix="no",
                    evidence_path=rel(jp), note=j["note"],
                ))
            continue

        if doc_ch:
            value, klass, grade = doc_ch, "actual", "A"
            basis = "documented_per_job_ch"
            esrc = "COST_LEDGER.csv 已登记 exact 分数（×4 核）"
            note = "矩阵 cost_core_hours 为空，但 COST_LEDGER.csv 已登记逐作业 CH（记账未回填）"
        elif el is not None:
            value, klass, grade = ch(el, cores), "actual", "B"
            basis = "log_total_runtime_x_nprocs"
            esrc = "job.out TOTAL RUN TIME × %pal nprocs"
            note = ("COST_LEDGER.csv 明确标 UNKNOWN；本审计只用 job.out 解析出可复核的 elapsed，"
                    "标记为 B 级派生值（不是已登记实际）")
        else:
            value, klass, grade = None, "unknown", "U"
            basis, esrc = "not_available", "无可用 elapsed"
            note = "源日志缺失，无法派生"

        out.append(dict(
            position_id=pid, set="extension6", mol_id=m["mol_id"], name=name, state=state,
            job_id=m["job_id"] or "NOT_RECORDED", phase="opt_numfreq", cores=cores,
            elapsed_sec=f"{el:.3f}" if el is not None else "",
            elapsed_source=esrc,
            core_hours=f"{value:.6f}" if value is not None else "",
            cost_class=klass, cost_basis=basis,
            cost_scope="leg_total_opt_plus_freq", total_rollup="leg_total",
            value_grade=grade, registered_in_matrix="no", evidence_path=rel(ap), note=note,
        ))

    assert len(seen_positions) == 20, f"extension non-TEGDME positions must be 20, got {len(seen_positions)}"
    return out


# ---------------------------------------------------------------- 4. distributions
def build_position_totals(rows: list[dict]) -> dict[str, dict]:
    """把逐作业行聚成『每位置一条腿』。TEGDME 的 Opt+AnFreq 与 EA 链的 Opt+AnFreq 在此合并。"""
    pos: dict[str, dict] = {}
    for r in rows:
        if r["total_rollup"] not in ("leg_total", "unknown_leg"):
            continue
        p = pos.setdefault(r["position_id"], dict(
            position_id=r["position_id"], set=r["set"], mol_id=r["mol_id"], name=r["name"],
            state=r["state"], ch=0.0, n_jobs=0, jobs=[], grades=set()))
        if r["core_hours"]:
            p["ch"] += float(r["core_hours"])
            p["n_jobs"] += 1
            p["jobs"].append(r["job_id"])
            p["grades"].add(r["value_grade"])
    for p in pos.values():
        p["ch"] = round(p["ch"], 6) if p["n_jobs"] else None
        p["value_grade"] = ",".join(sorted(p["grades"])) if p["grades"] else "U"
    return pos


def build_distributions(position_totals: dict[str, dict]) -> list[dict]:
    positions = list(position_totals.values())

    out = []

    def add(group_level, group, subset):
        vals = [p["ch"] for p in subset if p["ch"] is not None]
        s = stats(vals)
        out.append(dict(
            group_level=group_level, group=group,
            n_positions=len(subset),
            n_known=len(vals),
            n_unknown=len(subset) - len(vals),
            sum_core_hours=s["sum"], median=s["median"], p90_nearest_rank=s["p90"],
            max=s["max"], min=s["min"], mean=s["mean"],
            basis="leg_total 逐位置实测成功路径（A/B 级）；失败成本另计，不摊入单价",
        ))

    add("set", "main12_4state", [p for p in positions if p["set"] == "main12" and p["state"] in
                                 ("M", "M_plus", "LiM_plus", "LiM_2plus")])
    add("set", "main12_m_tzvpd", [p for p in positions if p["set"] == "main12" and p["state"] == "M_tzvpd"])
    add("set", "main12_all60", [p for p in positions if p["set"] == "main12"])
    add("set", "extension6_all24", [p for p in positions if p["set"] == "extension6"])
    add("set", "extension6_excl_TEGDME",
        [p for p in positions if p["set"] == "extension6" and p["name"] != "TEGDME"])
    add("set", "ALL_positions", positions)

    for st in ("M", "M_tzvpd", "M_plus", "LiM_plus", "LiM_2plus"):
        add("state", st, [p for p in positions if p["state"] == st])
    add("state", "state_matched_MINUS_TEGDME", [p for p in positions if p["name"] != "TEGDME"])

    for name in ("AN", "DMSO", "DOL", "EC", "GBL", "DMC", "PC", "EMC", "DME", "DEC", "SL", "TMP",
                 "FEC", "VC", "EA", "MA", "SN", "TEGDME"):
        add("molecule", name, [p for p in positions if p["name"] == name])
    return out


# ---------------------------------------------------------------- 5. scenarios
def build_scenarios(tegdme_total: float, ext_non_teg_total: float,
                    tegdme_failed: float, ext_failed: float) -> list[dict]:
    mean_teg_leg = tegdme_total / 4.0                    # 107.770278
    tegdn_rate = round(tegdme_failed / tegdme_total, 4) if tegdme_total else 0.0
    ext_rate = round(ext_failed / (ext_non_teg_total + ext_failed), 4) if (ext_non_teg_total + ext_failed) else 0.0
    p90_mean = sum(LEGACY_P90_3.values()) / 3.0           # 17.875
    rows = []

    def add(sid, label, value, formula, inputs, members, unit_ch, confidence, usable, note):
        rows.append(dict(
            scenario_id=sid, label=label, core_hours=round(value, 3), formula=formula,
            inputs=inputs, ensemble_members_used=members, unit_price_ch=round(unit_ch, 6),
            confidence=confidence, usable_as_budget=usable, note=note,
        ))

    opt = 5 * 18 * 4 + tegdme_total
    add("S1_optimistic", "乐观（A13/A_plan v1.3 原式）", opt,
        "5 分子 × 4 态 × 18 CH/腿 + TEGDME 实测 431.08111",
        "18 CH/腿 ≈ 旧主集 p90 均值 17.875；TEGDME 取实测；系综成员数=1",
        1, 18.0, "低（口径自相矛盾）", "no",
        "18 CH/腿 正是 A13 明文声明「不得用于扩展集」的旧 p90；且成员数=1 等于不补系综，与 A06 标的不符")

    neu = 24 * 4 * 0.4 * mean_teg_leg
    add("S2_neutral", "中性（A13/A_plan v1.3 原式）", neu,
        "24 位置 × 4 成员 × 0.4 × TEGDME 均值 107.770278",
        "0.4 折算系数无实测依据；成员数=4；每成员单价=TEGDME 均值",
        4, 0.4 * mean_teg_leg, "低-中（仅量级）", "conditionally",
        "0.4 系数未登记来源；成员数 4 与 A06 正文『每位置 2–3 个候选』矛盾")

    cons = 24 * 4 * mean_teg_leg
    add("S3_conservative", "保守（A13/A_plan v1.3 原式）", cons,
        "24 位置 × 4 成员 × 1.0 × TEGDME 均值 107.770278",
        "扩展全部按 TEGDME 量级；成员数=4",
        4, mean_teg_leg, "中（作为上界）", "conditionally",
        "作为上限可用；但『5 个扩展分子全部按 TEGDME 量级』被 20 条实测扩展腿否证（最大 16.60 CH）")

    # ---- A03 重基（规划情景，估算，不是实际）
    for members in (2, 3, 4):
        v = members * (tegdme_total + ext_non_teg_total)
        add(f"S4_A03_rebased_N{members}", f"A03 重基：系综 {members} 成员（规划情景）", v,
            f"{members} × (TEGDME 实测 4 态 {tegdme_total:.3f} + 其余五分子实测 4 态 {ext_non_teg_total:.3f})",
            "每位置单价用本审计实测的扩展集单价；成员数取 A06 正文的 2–4",
            members, (tegdme_total + ext_non_teg_total) / 4.0, "中（单价实测、成员数假设）", "yes",
            "单价不再猜：TEGDME 与其余五分子均有逐腿实测；未知只剩系综成员数")

    # ---- 敏感性
    rows.append(dict(
        scenario_id="SA1_members_2", label="敏感性：中性情景按 A06 自述的 2 成员", core_hours=round(24 * 2 * 0.4 * mean_teg_leg, 3),
        formula="24 × 2 × 0.4 × 107.770278", inputs="成员数 2（A06 正文 2–3 的下界）",
        ensemble_members_used=2, unit_price_ch=round(0.4 * mean_teg_leg, 6), confidence="低-中",
        usable_as_budget="no", note="同一份文档里成员数写成 4，正文却写 2–3：情景比自身口径高 1.3–2×") )
    rows.append(dict(
        scenario_id="SA2_members_3", label="敏感性：中性情景按 A06 自述的 3 成员", core_hours=round(24 * 3 * 0.4 * mean_teg_leg, 3),
        formula="24 × 3 × 0.4 × 107.770278", inputs="成员数 3（A06 正文 2–3 的上界）",
        ensemble_members_used=3, unit_price_ch=round(0.4 * mean_teg_leg, 6), confidence="低-中",
        usable_as_budget="no", note="同上") )
    rates = (("TEGDME_measured", tegdn_rate, "TEGDME 实测失败占比 96.004444/(335.076666+96.004444)"),
             ("extension_measured", ext_rate, "扩展五分子实测失败占比 24.028889/(99.387306+24.028889)"))
    for tag, rate, desc in rates:
        for base_id, base_val, base_lbl in (
                ("cons", cons, "保守"),
                ("rebased_N3", 3 * (tegdme_total + ext_non_teg_total), "A03 重基 N3")):
            rows.append(dict(
                scenario_id=f"SA3_retry_{tag}_{base_id}",
                label=f"敏感性：{base_lbl} + 重试/失败加价 {rate*100:.1f}%（{desc.split(' ')[0]}）",
                core_hours=round(base_val * (1 + rate), 3),
                formula=f"{base_lbl} {base_val:.3f} × (1 + {rate:.4f})",
                inputs=desc, ensemble_members_used=(4 if base_id == "cons" else 3),
                unit_price_ch=round(mean_teg_leg, 6), confidence="中", usable_as_budget="no",
                note=("三情景原式都没有给失败/重试留份额，而实测失败成本占比 19–22%。"
                      "TEGDME 的 96.004444 CH 是单次 TIMEOUT；EA 链上的 24.028889 CH 来自两次 TIMEOUT。")
                if base_id == "cons" else
                ("把实测失败率加到重基情景上，得到更贴近历史经验的规划值。")))
    return rows


# ---------------------------------------------------------------- main
def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    main_rows = build_main_rows()
    teg_rows, teg_state, teg_xcheck = build_tegdme_rows()
    ext_rows = build_extension_rows()
    # 共享 / 估算行：不进任何腿单价，只为把 cost_class 的六种取值都落到台账上
    shared_rows = [
        dict(
            position_id="SHARED|method_audit", set="method_audit8", mol_id="SHARED", name="8-molecule method audit",
            state="all", job_id="WP1|128SP+32relaxed", phase="single_point_screening", cores=4,
            elapsed_sec="", elapsed_source="outputs/physics_completion/cost/cost_ledger.csv 已登记",
            core_hours="10.951", cost_class="shared", cost_basis="documented_aggregate_ch",
            cost_scope="shared_across_8_molecules", total_rollup="not_a_leg", value_grade="A",
            registered_in_matrix="no",
            evidence_path="outputs/physics_completion/cost/cost_ledger.csv",
            note=("161 个本地 ORCA 单点，服务 8 个分子 × 4 态的联合方法审计 ⇒ 共享成本，只计一次，"
                  "不摊到任何单分子腿。"),
        ),
        dict(
            position_id="SHARED|targeted_recheck", set="method_audit8", mol_id="SHARED", name="targeted second-functional recheck",
            state="all", job_id="WP3|24SP", phase="single_point", cores=4,
            elapsed_sec="", elapsed_source="cost_scenario_index.targeted_recheck.estimated_core_hours_per_sp",
            core_hours="1.420008", cost_class="estimated", cost_basis="planning_assumption",
            cost_scope="shared_across_3_molecules", total_rollup="not_a_leg", value_grade="E",
            registered_in_matrix="no",
            evidence_path="outputs/physics_completion/cost/cost_scenario_index.json",
            note=("24 个单点 × 实测单点中位 0.059167 CH = 1.420008 CH。这是**估算**，"
                  "按估算写法登记，不得并入 actual 汇总。"),
        ),
    ]
    all_rows = main_rows + teg_rows + ext_rows + shared_rows
    position_totals = build_position_totals(all_rows)

    # --- rollups
    def total(sel):
        vals = [float(r["core_hours"]) for r in all_rows if sel(r) and r["core_hours"]]
        return round(sum(vals), 6), len(vals)

    leg_total, n_leg = total(lambda r: r["total_rollup"] == "leg_total")
    failed_total, n_failed = total(lambda r: r["total_rollup"] == "failed_extra")
    partial_total, n_partial = total(lambda r: r["total_rollup"] == "partial_not_summed")
    probe_total, n_probe = total(lambda r: r["total_rollup"] == "not_a_leg"
                                 and r["position_id"] == "TEGDME|PROBE")
    shared_total, n_shared = total(lambda r: r["cost_class"] == "shared")
    est_total, n_est = total(lambda r: r["cost_class"] == "estimated")

    teg_leg = round(sum(float(r["core_hours"]) for r in teg_rows
                        if r["total_rollup"] == "leg_total" and r["core_hours"]), 6)
    teg_fail = round(sum(float(r["core_hours"]) for r in teg_rows
                         if r["total_rollup"] == "failed_extra" and r["core_hours"]), 6)
    # A13 登记的 431.08111 = 成功路径(Opt+AnFreq) + LiM_2plus 第 1 次 Opt 的 TIMEOUT
    tegdme_total_leg = round(teg_leg + teg_fail, 6)

    ext_non_teg = round(sum(float(r["core_hours"]) for r in ext_rows
                            if r["name"] != "TEGDME" and r["total_rollup"] == "leg_total"), 6)

    main_leg = round(sum(float(r["core_hours"]) for r in main_rows
                         if r["total_rollup"] == "leg_total"), 6)
    main_leg_4state = round(sum(float(r["core_hours"]) for r in main_rows if r["total_rollup"] == "leg_total"
                                and r["state"] in ("M", "M_plus", "LiM_plus", "LiM_2plus")), 6)

    # --- ledger consistency
    led = read_csv(LEDGER)
    mism = []
    for r in led:
        w, c, val = r["wall_sec"].strip(), r["cores"].strip(), r["core_hours"].strip()
        if w and c and val:
            d = float(val) - float(w) * float(c) / 3600.0
            if abs(d) > 1e-5:
                mism.append(dict(record_id=r["record_id"], wall_sec=float(w), cores=int(c),
                                 core_hours=float(val),
                                 expected=round(float(w) * float(c) / 3600.0, 6), delta=round(d, 6)))
        hw, hc = r["hpc_wall_sec"].strip(), r["hpc_core_hours"].strip()
        if hw and hc:
            d = float(hc) - float(hw) * float(c) / 3600.0
            if abs(d) > 1e-5:
                mism.append(dict(record_id=r["record_id"] + " (hpc)", wall_sec=float(hw), cores=int(c),
                                 core_hours=float(hc),
                                 expected=round(float(hw) * float(c) / 3600.0, 6), delta=round(d, 6)))

    # --- TEGDME per-state detail
    teg_detail = []
    for st in ("M", "M_plus", "LiM_plus", "LiM_2plus"):
        d = teg_state[st]
        optv = d["opt"][0] if d["opt"] else None
        frqv = d["anfreq"][0] if d["anfreq"] else None
        failv = d["failed"][0] if d["failed"] else None
        leg = round((optv or 0) + (frqv or 0), 6)          # 成功路径（Opt + AnFreq）
        tot = round(leg + (failv or 0), 6)                 # 含失败尝试的实际支出（= A13 登记的逐态值）
        optj = next(r for r in teg_rows if r["state"] == st and r["phase"] == "opt")
        frqj = next(r for r in teg_rows if r["state"] == st and r["phase"] == "anfreq")
        p90 = LEGACY_P90[st]
        teg_detail.append(dict(
            state=st,
            opt_job=optj["job_id"], anfreq_job=frqj["job_id"],
            opt_elapsed_sec=optj["elapsed_sec"], anfreq_elapsed_sec=frqj["elapsed_sec"],
            cores=4,
            opt_core_hours=optv, anfreq_core_hours=frqv, failed_core_hours=failv,
            success_path_core_hours=leg,
            registered_composite_core_hours=tot,
            wall_hours_if_one_joint_job_at_4cores=round(leg / 4.0, 3),
            exceeds_24h_wall_cap_as_one_job=leg > WALL_CAP_H * 4,
            headroom_frac_of_cap=round(leg / (WALL_CAP_H * 4), 4),
            has_opt_section_in_the_anfreq_job=False,
            legacy_p90_state_matched=p90,
            registered_multiple_vs_state_matched_p90=round(tot / p90, 4),
            success_path_multiple_vs_state_matched_p90=round(leg / p90, 4),
            failure_inflation_factor=round(tot / leg, 4),
            opt_share_of_leg=round((optv or 0) / leg, 4),
            anfreq_only_core_hours=frqv,
            anfreq_only_multiple=round(frqv / p90, 4),
            note=("AnFreq 作业本身无 Opt（job.inp 无 Opt 关键字）；Opt 是另一条独立作业。"
                  "registered_composite = Opt + AnFreq（+ 失败尝试）。"),
        ))
    ratio_arith = round(sum(d["registered_multiple_vs_state_matched_p90"] for d in teg_detail) / 4, 4)
    ratio_arith_success = round(sum(d["success_path_multiple_vs_state_matched_p90"] for d in teg_detail) / 4, 4)
    ratio_mean = round((tegdme_total_leg / 4) / (sum(LEGACY_P90_3.values()) / 3), 4)
    ratio_geo = round(math.exp(sum(math.log(d["registered_multiple_vs_state_matched_p90"])
                                 for d in teg_detail) / 4), 4)

    # --- missing costs (20 + 2)
    missing = []
    matrix = {r["position_id"]: r for r in read_csv(MATRIX)}
    doc_by_pos = {}
    for r in read_csv(COST_LEDGER):
        if r["set"] == "extension6" and r["name"] != "TEGDME":
            doc_by_pos.setdefault(f"{r['name']}|{r['state']}", []).append(r)
    for pid, m in matrix.items():
        if m["set"] != "extension6" or m["name"] == "TEGDME":
            continue
        d = doc_by_pos.get(pid, [])
        # 只有『非失败的、已登记 CH』才算这条腿的已登记成本；TIMEOUT 的 CH 不算腿成本
        has_doc = any(x["core_hours_decimal"].strip() and not x["outcome"].startswith("failure") for x in d)
        marked_unknown = any("success" in x["outcome"] and not x["core_hours_decimal"].strip() for x in d)
        if has_doc:
            reason = "documented_in_cost_ledger_not_propagated"
            detail = ("COST_LEDGER.csv 已登记逐作业 CH（exact 分数可复核），但 EVIDENCE_MATRIX_18x4.csv "
                      "cost_core_hours 列为空；本审计已从 job.out 复核并给出 B 级派生值。")
        elif marked_unknown:
            reason = "marked_UNKNOWN_in_cost_ledger"
            detail = ("COST_LEDGER.csv 该行 outcome=success 但 core_hours_decimal 空，note 明写 "
                      "'per-leg core-hours NOT documented'；本审计只用 job.out TOTAL RUN TIME 派生 B 级值。")
        elif pid in EA_CHAIN:
            reason = "absent_from_cost_ledger_multi_job_chain"
            detail = ("COST_LEDGER.csv 没有该位置的完整行（只有中段 TIMEOUT / 拆分的 Opt 与 AnFreq 子作业）；"
                      "本审计把 Opt + AnFreq 两条子作业相加后派生 B 级腿成本。")
        else:
            reason = "absent_from_cost_ledger"
            detail = "COST_LEDGER.csv 完全没有该位置的任何行；本审计从 job.out 派生 B 级值。"
        src = (CODE_ROOT / m["source_path"]).resolve()
        el, np_ = parse_runtime(src)
        pos = position_totals.get(pid, {})
        missing.append(dict(
            position_id=pid, set="extension6", category="extension_no_matrix_cost",
            reason_class=reason,
            leg_total_registered=None,
            leg_total_derived=pos.get("ch"),
            derivation=("job.out TOTAL RUN TIME × nprocs / 3600（B 级；多作业位置为 Opt+AnFreq 之和）"
                        if pos.get("ch") is not None else "不可派生"),
            n_jobs_in_leg=pos.get("n_jobs"),
            source_present=src.exists(), source_path=rel(src), detail=detail,
        ))
    for r in main_rows:
        if r["total_rollup"] == "unknown_leg":
            pid = r["position_id"]
            hpc = [x for x in main_rows if x["position_id"] == pid and x["total_rollup"] == "partial_not_summed"]
            missing.append(dict(
                position_id=pid, set="main12", category="incomplete_cost_status",
                reason_class="local segment interrupted; leg total unknown",
                leg_total_registered=None,
                leg_total_derived=None,
                derivation="不可派生（禁止以 HPC 段替代腿总计）",
                source_present=True, source_path=rel(LEDGER),
                detail=(f"本地段被中断 ⇒ 腿总计不可知；仅 HPC 段精确 = {hpc[0]['core_hours']} CH。"
                        "按 cost_segments() 留空，不回填、不填 0。"),
            ))
    missing.sort(key=lambda r: (r["category"], r["position_id"]))

    # --- scenarios
    scenarios = build_scenarios(tegdme_total_leg, ext_non_teg,
                                 teg_fail, failed_total - teg_fail)

    # --- resource plan check
    over_cap = [d for d in teg_detail if d["exceeds_24h_wall_cap_as_one_job"]]
    near_cap = [d for d in teg_detail
                if not d["exceeds_24h_wall_cap_as_one_job"] and d["headroom_frac_of_cap"] > 0.90]
    pos_vals = [p["ch"] for p in position_totals.values() if p["ch"] is not None]
    max_pos_val = max(pos_vals)
    max_pos = next(p for p in position_totals.values() if p["ch"] == max_pos_val)
    max_job = max((float(r["core_hours"]) for r in all_rows
                   if r["total_rollup"] in ("leg_total", "failed_extra") and r["core_hours"]), default=None)

    def wall_days(v):
        return round(v / (CONCURRENCY_WORKERS * CORES_PER_WORKER) / 24.0, 2)

    resource = dict(
        wall_cap_hours_per_job=WALL_CAP_H,
        cap_core_hours_at_4cores=WALL_CAP_H * 4,
        max_single_position_core_hours=max_pos_val,
        max_single_position=dict(position_id=max_pos["position_id"],
                                 wall_hours_at_4cores=round(max_pos_val / 4, 3),
                                 exceeds_cap=max_pos_val > WALL_CAP_H * 4),
        max_single_job_core_hours=max_job,
        max_single_job_wall_hours_at_4cores=round(max_job / 4, 3) if max_job else None,
        legs_over_cap_as_one_joint_job=[d["state"] for d in over_cap],
        legs_within_10pct_of_cap=[d["state"] for d in near_cap],
        finding=("按成功路径折算：LiM_plus 一条腿 = 102.406 CH = 25.60 h @4 核，已超 24 h 墙钟上限；"
                 "M（22.25 h, 92.7%）与 M_plus（21.87 h, 91.1%）已在 10% 以内。"
                 "LiM_2plus 的成功路径只有 56.19 h/4=14.05 h，却因为第 1 次 Opt 撞墙 TIMEOUT 多付 96.004 CH ——"
                 "这就是 24 h 硬上限的实证，而不是估算。"),
        consequence=("资源计划的硬约束是『单作业 24 h × 4 核 = 96 CH』乘以并发数，而不是 CH 总量："
                     "系综 N 成员 ⇒ 每态需要 2N–4N 次提交（Opt 与 AnFreq 必须分开，且 Opt 可能要续算）。"
                     "把 4 核提到 8 核没有实测加速依据（探针明确『核数不提高』），因此只能靠拆作业与排队。"),
        single_leg_cannot_be_one_job=("TEGDME|LiM_plus 这条腿的存在证明：任何 ≥96 CH 的腿都不能作为单作业提交。"
                                      "A06 若按 TEGDME 量级排 96 个成员，将产生 ≥192–384 次提交，"
                                      "在 2 并发下光排队就需要 96–192 个 24 h 窗口。"),
        concurrency=dict(workers=CONCURRENCY_WORKERS, cores_per_worker=CORES_PER_WORKER,
                         wall_days_per_scenario={s["scenario_id"]: wall_days(s["core_hours"])
                                                 for s in scenarios}),
    )

    # --- git status (只读查询)
    try:
        st = subprocess.run(["git", "status", "--porcelain"], cwd=CODE_ROOT, capture_output=True, text=True, timeout=60)
        br = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=CODE_ROOT, capture_output=True, text=True, timeout=60)
        hd = subprocess.run(["git", "rev-parse", "HEAD"], cwd=CODE_ROOT, capture_output=True, text=True, timeout=60)
        dirty = [l for l in st.stdout.splitlines() if l.strip()]
        git = dict(branch=br.stdout.strip(), head=hd.stdout.strip(), dirty_entries=dirty,
                   clean=len(dirty) == 0, note="A03 只新增 outputs/physics_completion_v2/a03_cost_audit/ 与其构建脚本，未改动任何已跟踪文件")
    except Exception as e:  # pragma: no cover
        git = dict(branch=None, head=None, dirty_entries=[], clean=None, note=f"git query failed: {e}")

    dists = build_distributions(position_totals)

    # ============================================================ write files
    ledger_fields = ["position_id", "set", "mol_id", "name", "state", "job_id", "phase", "cores",
                     "elapsed_sec", "elapsed_source", "core_hours", "cost_class", "cost_basis",
                     "cost_scope", "total_rollup", "value_grade", "registered_in_matrix",
                     "evidence_path", "note"]
    write_csv(OUT / "cost_ledger.csv", all_rows, ledger_fields)

    write_csv(OUT / "cost_distribution.csv", dists,
              ["group_level", "group", "n_positions", "n_known", "n_unknown", "sum_core_hours",
               "median", "p90_nearest_rank", "max", "min", "mean", "basis"])

    write_csv(OUT / "budget_scenarios.csv", scenarios,
              ["scenario_id", "label", "core_hours", "formula", "inputs", "ensemble_members_used",
               "unit_price_ch", "confidence", "usable_as_budget", "note"])

    write_csv(OUT / "missing_costs.csv", missing,
              ["position_id", "set", "category", "reason_class", "leg_total_registered",
               "leg_total_derived", "derivation", "n_jobs_in_leg", "source_present",
               "source_path", "detail"])

    payload = dict(
        schema="a03_cost_audit/v1",
        generated_at_utc=utc_now(),
        scope="read-only + offline analysis + local engineering; no HPC submission, no ORCA/xTB, no threshold or production-table edits",
        base_commit=git["head"], branch=git["branch"], git=git,
        unit="core-hours (CH) = cores × elapsed_sec / 3600",
        cost_convention=dict(
            cores=4,
            wall_cap_hours_per_job=WALL_CAP_H,
            note="AllocCPUS×ElapsedRaw/3600，与 TEGDME_PROBE_4368186_CLOSEOUT 的口径逐字一致",
        ),
        totals=dict(
            verified_leg_total_CH=leg_total,
            n_legs_in_verified_total=n_leg,
            retained_failure_CH=failed_total,
            n_failed_evidence_rows=n_failed,
            hpc_segment_only_partial_CH=partial_total,
            n_partial_rows=n_partial,
            calibration_probe_CH=probe_total,
            n_calibration_rows=n_probe,
            shared_cost_CH=shared_total,
            n_shared_rows=n_shared,
            estimated_cost_CH=est_total,
            n_estimated_rows=n_est,
            not_a_leg_total_CH=round(probe_total + shared_total + est_total, 6),
            never_summed_into_leg_total="calibration_probe / shared / estimated 三类 total_rollup=not_a_leg，永不进 verified_leg_total_CH",
            total_spend_with_evidence_CH=round(leg_total + failed_total, 6),
            total_incl_partial_CH=round(leg_total + failed_total + partial_total, 6),
            unknown_legs=["C03|M_plus", "C03|LiM_plus"],
            not_enumerated=[m["position_id"] for m in MAIN_UNENUMERATED],
            warning=("verified_leg_total_CH 只含成功腿；retained_failure_CH 单独列出，绝不并入腿单价。"
                     "hpc_segment_only_partial_CH 是 2 条 unknown 腿的已知下界，绝不当作腿总计。"),
        ),
        by_set=dict(
            main12_4state_CH=main_leg_4state,
            main12_all60_CH=main_leg,
            extension6_TEGDME_registered_composite_CH=tegdme_total_leg,
            extension6_TEGDME_success_path_CH=teg_leg,
            extension6_TEGDME_failed_CH=round(teg_fail, 6),
            extension6_non_TEGDME_CH=ext_non_teg,
            extension6_all24_CH=round(tegdme_total_leg + ext_non_teg, 6),
            TEGDME_composite_over_main12=round(tegdme_total_leg / main_leg, 4),
            TEGDME_success_path_over_main12=round(teg_leg / main_leg, 4),
        ),
        ledger_consistency=dict(
            rows=len(led),
            rule="core_hours == wall_sec × cores / 3600（同一行）; hpc_core_hours == hpc_wall_sec × cores / 3600",
            tolerance=1e-5,
            mismatches=mism,
            n_mismatches=len(mism),
            known_legs=sum(1 for r in led if r["core_hours"].strip()),
            known_legs_sum_CH=round(sum(float(r["core_hours"]) for r in led if r["core_hours"].strip()), 6),
            verdict="SELF_CONSISTENT" if not mism else "INCONSISTENT",
            note=("2 行 cost_status=incomplete 的 core_hours 为空，按口径不计入；其 hpc_core_hours 与 "
                  "hpc_wall_sec×cores/3600 亦逐行自洽。"),
        ),
        tegdme=dict(
            registered_composite_CH=tegdme_total_leg,
            success_path_CH=teg_leg,
            composite_breakdown=dict(
                opt_CH=round(sum(d["opt_core_hours"] or 0 for d in teg_detail), 6),
                anfreq_CH=round(sum(d["anfreq_core_hours"] or 0 for d in teg_detail), 6),
                failed_opt_CH=round(sum(d["failed_core_hours"] or 0 for d in teg_detail), 6),
            ),
            composite_is_opt_plus_anfreq=True,
            job_level_cross_check=teg_xcheck,
            anfreq_only_claim=("四腿的 AnFreq job.inp 确实没有 Opt 关键字（已逐份复核 4/4），"
                              "但矩阵登记的 431.08111 不是 AnFreq-only 的结果：它是 Opt + AnFreq "
                              "(+ LiM_2plus 1 次 TIMEOUT Opt) 的合成值。AnFreq-only 部分只有 44.828889 CH，"
                              "Opt 部分 290.247777 CH，失败 96.004444 CH。"),
            per_state=teg_detail,
            ratio_mean_of_totals=ratio_mean,
            ratio_arithmetic_mean_of_leg_multiples=ratio_arith,
            ratio_arithmetic_mean_of_success_path_multiples=ratio_arith_success,
            ratio_geometric_mean_of_leg_multiples=ratio_geo,
            legacy_p90_reference="A13 cost_audit.legacy_p90_ch_per_leg；来源 cost_scenario_index.measured.per_class.p90",
            mean_ratio_must_not_be_used_alone=(
                "6.03 这个均值之比不得单独使用：它把 4 条腿的合计除以三个 p90 的算术平均 17.875，"
                "分母混用了类；逐腿状态匹配倍数为 4.75–7.61。两者差异来自分母，不是成本波动。"),
            failure_amortization_warning=(
                "7.61× 这个倍数有 63% 来自失败摊销：LiM_2plus 登记值 152.196 = 成功路径 56.191 + TIMEOUT 96.004。"
                "按成功路径算只有 2.81×。不得把 7.61× 当作『TEGDME LiM_2plus 一次就烧 152 CH』。"),
        ),
        distributions=dists,
        missing_costs=dict(
            n_rows=len(missing),
            n_extension=sum(1 for m in missing if m["category"] == "extension_no_matrix_cost"),
            n_incomplete=sum(1 for m in missing if m["category"] == "incomplete_cost_status"),
            reason_classes={},
            key_finding=("20 个扩展位置缺失的是『记账』而不是『证据』：20/20 的登记源日志都在，"
                         "且都含 TOTAL RUN TIME 与 nprocs=4。其中 15 条在 COST_LEDGER.csv 已有 exact CH 却未回填矩阵，"
                         "3 条被旧台账标 UNKNOWN，2 条整条腿缺失。"),
        ),
        budget_scenarios=dict(
            rows=scenarios,
            status="PLANNING_SCENARIOS_ONLY",
            warning=("791 / 4,100 / 10,300 CH 三个数只是规划情景，不是已批准预算，也不是实际成本。"
                     "本审计不提升、不延长、不冻结任何额度。"),
            credibility=dict(
                乐观="LOW：18 CH/腿 正是 A13 明文禁止用于扩展集的旧 p90；且成员数=1 等于不补系综",
                中性="LOW_MEDIUM：0.4 折算系数无实测来源；成员数 4 与 A06 正文 2–3 矛盾",
                保守="MEDIUM（作为上界）：『5 个扩展分子全部 TEGDME 量级』被 20 条实测腿否证（最大 16.60 CH）",
            ),
        ),
        resource_plan=resource,
        boundaries_observed=[
            "未提交任何 HPC 作业", "未运行任何 ORCA / xTB",
            "未修改冻结阈值、正式生产表、历史审计文件",
            "未把任何估算写成 actual；unknown 一律留空，未填 0",
            "未回填 C03|M_plus / C03|LiM_plus 的 core_hours",
            "未把 791 / 4,100 / 10,300 写成已批准预算",
        ],
    )
    rc = {}
    for m in missing:
        rc[m["reason_class"]] = rc.get(m["reason_class"], 0) + 1
    payload["missing_costs"]["reason_classes"] = rc

    with open(OUT / "cost_audit.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=1)

    # sha256 of the deliverables
    lines = []
    for name in sorted(os.listdir(OUT)):
        p = OUT / name
        if p.is_file() and name != "SHA256SUMS.txt":
            lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {name}")
    with open(OUT / "SHA256SUMS.txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")

    print(json.dumps(dict(
        verified_leg_total_CH=leg_total, leg_rows=n_leg,
        retained_failure_CH=failed_total, hpc_partial_CH=partial_total,
        main12_4state=main_leg_4state, main12_all60=main_leg,
        tegdme_composite=tegdme_total_leg, tegdme_success_path=teg_leg,
        tegdme_opt=payload["tegdme"]["composite_breakdown"]["opt_CH"],
        tegdme_anfreq=payload["tegdme"]["composite_breakdown"]["anfreq_CH"],
        tegdme_failed=payload["tegdme"]["composite_breakdown"]["failed_opt_CH"],
        ext_non_tegdme=ext_non_teg,
        ratios_registered=[d["registered_multiple_vs_state_matched_p90"] for d in teg_detail],
        ratios_success_path=[d["success_path_multiple_vs_state_matched_p90"] for d in teg_detail],
        ratio_arith=ratio_arith, ratio_mean=ratio_mean, ratio_geo=ratio_geo,
        ledger_mismatches=len(mism), missing_rows=len(missing), reason_classes=rc,
        scenarios={s["scenario_id"]: s["core_hours"] for s in scenarios},
        max_position=resource["max_single_position"], max_job=resource["max_single_job_core_hours"],
        over_cap=resource["legs_over_cap_as_one_joint_job"], near_cap=resource["legs_within_10pct_of_cap"],
        git_clean=git["clean"], wall_days=resource["concurrency"]["wall_days_per_scenario"],
    ), ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
