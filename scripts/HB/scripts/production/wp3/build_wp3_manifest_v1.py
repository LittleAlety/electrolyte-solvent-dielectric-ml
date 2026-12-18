# -*- coding: utf-8 -*-
"""WP3 生产 manifest v1：把「要算什么、算多少结构、多少核时」写成可授权的机器文件。

为什么需要这个脚本
------------------
任务硬约束 2：不新增未经授权的大规模提交，先给 Lead 提交 manifest（分子、态、结构数、
预估核时），批准后执行。所以要有一份**可复算**的清单，而不是聊天里的一段估计：

* 分子/态/任务/几何来源来自 :mod:`electrolyte_ranking.wp3_production` 的契约，
  不在这里手写第二套定义；
* 结构数来自已登记的构象策略（首轮每态 3、采样审计 4 分子扩到 6、池不足记 pool_limited）；
* 核时来自 ``outputs/physics_completion/cost/production_cost_ledger.csv`` 的**实测**
  Opt+AnFreq 中位数；气相与单点没有实测，按显式假设折算并标 ``assumption``；
* 分档（Tier 1/2/3）与门控写进文件，Lead 可以只批 Tier 1。

输出::

    outputs/physics_completion/production/wp3_manifest_v1.json
    outputs/physics_completion/production/wp3_manifest_v1.md

用法::

    python scripts/production/wp3/build_wp3_manifest_v1.py
    python scripts/production/wp3/build_wp3_manifest_v1.py --check
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import statistics
import sys
from collections import OrderedDict, defaultdict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "src"))

from electrolyte_ranking import wp3_production as wp3p  # noqa: E402

PC = REPO / "outputs" / "physics_completion"
OUT_DIR = PC / "production"
CORE_SET = REPO / "data" / "metadata" / "core_set.csv"
PROTOCOL = REPO / "config" / "physics_completion_v1.yaml"
COST = PC / "cost" / "production_cost_ledger.csv"
LABELS = PC / "ensembles" / "production_ensemble_labels.csv"

#: 首轮构象策略（沿用 build_wp2_sampling.py 的登记口径）
CONFORMER_POLICY = OrderedDict([
    ("window_kcal", 6.0),
    ("round1_cap_incl_primary", 3),
    ("extended_cap", 6),
    ("sampling_audit_molecules", ["C02", "C03", "C08", "C17"]),
    ("dedup_rmsd_a", 0.35),
    ("dedup_torsion_deg", 10.0),
    ("pool_limited_rule", "池里不足 3 个独立低能极小就保留实际数量并记 pool_limited，不复制结构补足"),
    ("search_layer", "GFN2-xTB 筛选（气相），每个电荷态独立采样"),
])

#: 集群配额（提交时实测：sacctmgr show assoc 显示 GrpTRES cpu=16）
CLUSTER = OrderedDict([
    ("login", "pengqihang@202.114.96.180"),
    ("partition", "hpxg"),
    ("orca", "$HOME/project/soft/orca (6.1.1, via env.sh)"),
    ("xtb", "$HOME/project/soft/xtb (6.7.1)"),
    ("crest", "absent"),
    ("grp_tres_cpu", 16),
    ("cores_per_leg", 4),
    ("max_concurrent_legs", 4),
    ("sbatch_pattern", "--ntasks=4 --cpus-per-task=1 --time=12:00:00 (ORCA spawns its own mpirun)"),
])

#: 采样协议：Lead 2026-11-26 裁决批准 (b)，不装 CREST。
SAMPLING_PROTOCOL = OrderedDict([
    ("crest_available", False),
    ("crest_status", "absent on cluster ($HOME/project/soft has orca + xtb only) and on the local machine"),
    ("approved_route", "registered GFN2-xTB multi-seed protocol (route b)"),
    ("steps", [
        "RDKit ETKDG 多种子生成起点（MMFF 预优化）",
        "每个电荷态独立跑 GFN2-xTB Opt（气相筛选层）",
        "6 kcal/mol 能量窗内保留候选",
        "重原子 RMSD < 0.35 Å 与可旋转键二面角 < 10° 去重",
        "每态首轮最多 3 个独立低能极小；池不足记 pool_limited，不复制结构凑数",
    ]),
    ("limitation", "本条是**采样协议限制**：没有 CREST/GFN2 的 metadynamics 级搜索，"
                   "不能声称全局构象极小已穷尽；该限制随标签一起登记，不得在论文里表述为完备采样。"),
    ("crest_recheck_policy", "CREST 复算审计不属本批；将来若做，必须作为版本化协议变更、"
                             "且只在小分子子集上执行，不得与本次数据混池。"),
])

#: 哈希政策：规范内容哈希 vs 提交字节哈希（t2 的 CRLF/LF 陷阱）。
HASH_POLICY = OrderedDict([
    ("canonical_content_hash", "sha256 over json.dumps(payload_without_manifest_hash, "
                               "ensure_ascii=False, sort_keys=True) —— 与换行风格无关，可跨机器复算"),
    ("byte_hash", "文件字节 sha256；工作树换行与 git blob 换行可能不同（.gitattributes:* text=auto eol=lf）"),
    ("byte_hash_location", "本文件内不能记录自身字节哈希（自指），因此字节哈希登记在 "
                           "outputs/physics_completion/production/wp3_authorization_v1.json"),
    ("write_newline_policy", "builder 以 LF 写盘，令工作树字节 = git blob 字节，byte hash 可逐位核对"),
    ("verify", "python scripts/production/wp3/build_wp3_manifest_v1.py --verify "
               "重建后比对规范哈希，干净克隆可复算"),
])

#: 成本折算假设（没有实测的项必须显式标 assumption）
COST_MODEL = OrderedDict([
    ("measurement_source", "outputs/physics_completion/cost/production_cost_ledger.csv"),
    ("measured_unit", "wB97X-D4/def2-TZVPD/SMD Opt+AnFreq, 4 cores"),
    ("gas_factor", 0.85),
    ("gas_factor_note", "assumption: 移除 SMD 会增加 SCF 次数但去掉 CPCM 项；无气相实测"),
    ("sp_core_hours", 0.5),
    ("sp_note", "assumption: 保守取 0.5 core-h/单点；method_audit 的实测单点均值是 0.068 core-h（更小分子/更小基组）"),
    ("rescue_reserve_fraction", 0.20),
    ("rescue_reserve_note", "v3.0 §10 允许技术重试/科学重优化/新搜索池预算，这里按 Tier 1 的 20% 预留"),
])


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main_cohort() -> list[str]:
    text = PROTOCOL.read_text(encoding="utf-8")
    match = re.search(r"^\s*main:\s*\[([^\]]*)\]", text, flags=re.MULTILINE)
    if not match:
        raise SystemExit("cannot find analysis_cohorts.main in %s" % PROTOCOL)
    return [item.strip() for item in match.group(1).split(",") if item.strip()]


def measured_opt_freq_core_hours() -> dict[str, dict[str, float]]:
    """按电荷态统计实测 Opt+AnFreq 核时（只用 def2-TZVPD 腿）。"""

    buckets: dict[str, list[float]] = defaultdict(list)
    for row in read_rows(COST):
        if "TZVPD" not in (row.get("level") or ""):
            continue
        try:
            value = float(row.get("core_hours") or "nan")
        except ValueError:
            continue
        if value != value:
            continue
        state = row.get("state") or ""
        buckets[state].append(value)
    summary = {}
    for state, values in buckets.items():
        summary[state] = {
            "n": len(values),
            "median": statistics.median(values),
            "mean": statistics.fmean(values),
        }
    return summary


def state_unit_cost(state: str, measured: dict[str, dict[str, float]]) -> tuple[float, str]:
    """返回 (core-hour, 证据标签)。

    用的键是成本账本里的 ``state`` 列：中性腿记为 ``M_tzvpd``，带电腿是 ``M_plus`` 等。
    阴离子没有实测，用已测 Opt+AnFreq 的全局均值作保守替代并标 fallback。
    """

    key = "M_tzvpd" if state == "M" else state
    if key in measured:
        return measured[key]["median"], "measured_median(%s,n=%d)" % (key, measured[key]["n"])
    fallback = statistics.fmean([item["mean"] for item in measured.values()]) if measured else 10.578
    return fallback, "fallback_global_mean(no measurement for %s)" % state


def existing_smd_states() -> dict[str, str]:
    """已存在的 SMD 腿（from production_ensemble_labels.csv）：mol_id|state -> acceptance。"""

    out = {}
    for row in read_rows(LABELS):
        out["%s|%s" % (row["mol_id"], row["state"])] = row.get("acceptance_status") or "missing"
    return out


def leg_unit_cost(job: str, medium: str, state: str,
                  measured: dict[str, dict[str, float]]) -> tuple[float, str]:
    """单腿核时估计：Opt+AnFreq 用实测中位数（气相再乘显式假设因子），单点用假设值。"""

    if job == "opt_freq":
        unit, evidence = state_unit_cost(state, measured)
        if medium == "P1":
            unit *= COST_MODEL["gas_factor"]
            evidence = evidence + " * gas_factor"
        return unit, evidence
    return COST_MODEL["sp_core_hours"], "assumption_sp"


def eligible_existing(existing: dict[str, str], mol_id: str, state: str) -> str | None:
    """返回已登记 SMD 腿的 acceptance；没有就返回 None。"""

    acceptance = existing.get("%s|%s" % (mol_id, state))
    if acceptance in ("accepted", "limited", "provisional"):
        return acceptance
    return None


def conformers_for(mol_id: str) -> tuple[list[str], list[str]]:
    """返回 (首轮构象标签, 扩样构象标签)。

    首轮最多 3 个（primary + c02 + c03）；采样审计的 4 个柔性分子额外登记 3 个
    （c04..c06）作为 Tier 2。池里不足就只保留实际数量并记 pool_limited。
    """

    base = ["primary"] + ["c%02d" % index
                          for index in range(2, CONFORMER_POLICY["round1_cap_incl_primary"] + 1)]
    if mol_id not in CONFORMER_POLICY["sampling_audit_molecules"]:
        return base, []
    extra = ["c%02d" % index
             for index in range(CONFORMER_POLICY["round1_cap_incl_primary"] + 1,
                                CONFORMER_POLICY["extended_cap"] + 1)]
    return base, extra


def build_manifest() -> dict:
    cohort = main_cohort()
    core = {row["mol_id"]: row for row in read_rows(CORE_SET)}
    measured = measured_opt_freq_core_hours()
    existing = existing_smd_states()

    legs: list[dict] = []
    reused: list[dict] = []
    per_quantity: dict[str, list[dict]] = defaultdict(list)

    for mol_id in cohort:
        name = core.get(mol_id, {}).get("name", "")
        base_conformers, extra_conformers = conformers_for(mol_id)
        for spec in wp3p.QUANTITY_SPECS:
            protocol = wp3p.production_protocol(spec.medium)
            for leg_state, job, geometry_source in spec.legs():
                # 已登记的 SMD Opt+AnFreq 腿直接复用（P2_ox 的中性/阳离子腿就是这种）。
                if spec.medium == "P2" and job == "opt_freq":
                    acceptance = eligible_existing(existing, mol_id, leg_state)
                    if acceptance is not None:
                        reused.append(OrderedDict([
                            ("mol_id", mol_id), ("name", name), ("state", leg_state),
                            ("job", job), ("medium", spec.medium),
                            ("quantities", [spec.name]),
                            ("acceptance", acceptance),
                            ("caveat", "复用腿的五项阈值逐项数值尚未入账本 -> 严格数值验收 UNKNOWN"),
                        ]))
                        continue
                tier_for_quantity = 3 if spec.name == "P1a_red" else 1
                for conformer in base_conformers:
                    unit, evidence = leg_unit_cost(job, spec.medium, leg_state, measured)
                    legs.append(OrderedDict([
                        ("leg_id", "%s|%s|%s|%s|%s" % (mol_id, leg_state, job, spec.medium, conformer)),
                        ("mol_id", mol_id),
                        ("name", name),
                        ("state", leg_state),
                        ("charge", wp3p.CHARGE_STATES[leg_state].charge),
                        ("multiplicity", wp3p.CHARGE_STATES[leg_state].multiplicity),
                        ("job", job),
                        ("medium", spec.medium),
                        ("solvent", protocol.solvent),
                        ("geometry_source", geometry_source),
                        ("conformer", conformer),
                        ("quantities", [spec.name]),
                        ("tier", tier_for_quantity),
                        ("protocol", protocol.signature),
                        ("estimated_core_hours", round(unit, 3)),
                        ("cost_evidence", evidence),
                    ]))
                for conformer in extra_conformers:
                    unit, evidence = leg_unit_cost(job, spec.medium, leg_state, measured)
                    legs.append(OrderedDict([
                        ("leg_id", "%s|%s|%s|%s|%s" % (mol_id, leg_state, job, spec.medium, conformer)),
                        ("mol_id", mol_id),
                        ("name", name),
                        ("state", leg_state),
                        ("charge", wp3p.CHARGE_STATES[leg_state].charge),
                        ("multiplicity", wp3p.CHARGE_STATES[leg_state].multiplicity),
                        ("job", job),
                        ("medium", spec.medium),
                        ("solvent", protocol.solvent),
                        ("geometry_source", geometry_source),
                        ("conformer", conformer),
                        ("quantities", [spec.name]),
                        ("tier", 3 if tier_for_quantity == 3 else 2),
                        ("protocol", protocol.signature),
                        ("estimated_core_hours", round(unit, 3)),
                        ("cost_evidence", evidence),
                    ]))

    # 去重：同一 (mol, state, job, medium, conformer) 被多个量共享（尤其气相 M opt_freq
    # 同时服务 P1v_ox / P1v_red / P1a_ox / P1a_red），只提交一次，tier 取最小。
    unique: dict[str, dict] = {}
    for leg in legs:
        key = leg["leg_id"]
        if key in unique:
            unique[key]["quantities"] = sorted(set(unique[key]["quantities"]) | set(leg["quantities"]))
            unique[key]["tier"] = min(unique[key]["tier"], leg["tier"])
            continue
        unique[key] = leg
    unique_legs = sorted(unique.values(), key=lambda item: item["leg_id"])

    # 每个量实际由哪些腿支撑（把复用腿也算进去）
    for leg in unique_legs:
        for quantity in leg["quantities"]:
            per_quantity[quantity].append(OrderedDict([
                ("mol_id", leg["mol_id"]), ("name", leg["name"]),
                ("leg_id", leg["leg_id"]), ("action", "submit"), ("tier", leg["tier"]),
                ("core_hours", leg["estimated_core_hours"]),
            ]))
    for leg in reused:
        for quantity in leg["quantities"]:
            per_quantity[quantity].append(OrderedDict([
                ("mol_id", leg["mol_id"]), ("name", leg["name"]),
                ("leg_id", "%s|%s|%s|%s|reuse" % (leg["mol_id"], leg["state"], leg["job"], leg["medium"])),
                ("action", "reuse_existing"), ("tier", 0),
                ("acceptance", leg["acceptance"]),
                ("core_hours", 0.0),
            ]))

    tier_totals: dict[int, dict[str, float]] = {}
    for tier in (1, 2, 3):
        subset = [leg for leg in unique_legs if leg["tier"] == tier]
        tier_totals[tier] = {
            "n_legs": len(subset),
            "core_hours": round(sum(leg["estimated_core_hours"] for leg in subset), 1),
            "wall_hours_at_quota": round(sum(leg["estimated_core_hours"] for leg in subset)
                                         / CLUSTER["grp_tres_cpu"], 1),
        }
    rescue = round(tier_totals[1]["core_hours"] * COST_MODEL["rescue_reserve_fraction"], 1)
    total_with_rescue = round(tier_totals[1]["core_hours"] + rescue, 1)

    state_counts = defaultdict(int)
    for leg in unique_legs:
        state_counts[leg["state"]] += 1

    payload = OrderedDict([
        ("schema", "wp3.production_manifest/v1"),
        ("batch_id", "wp3_redox_production_v1"),
        ("task", "t8"),
        ("requested_by", "wp3-redox-production"),
        ("authorization", OrderedDict([
            ("status", "approved_with_conditions"),
            ("rule", "任务硬约束 2：先提交 manifest（分子/态/结构数/预估核时），批准后才执行"),
            ("approved_on", "2026-11-26"),
            ("approved_scope", "Tier 1 + 20% 救援预留 = 1177.8 core-h 为上限；Tier 2/Tier 3 本轮不批"),
            ("approved_manifest_hash", "ebe881094173af51d92f6f6148c035aade9ea6ae8ea7a5fc8e87be690f6980d2"),
            ("authorization_record", "outputs/physics_completion/production/wp3_authorization_v1.json"),
            ("amendment_note", "授权后仅做元数据补写（crest_available=false + 采样协议限制 + 哈希政策 + "
                               "授权状态），腿清单与结构数/核时未变；见 authorization_record 的 amendment 段"),
            ("staging_order", [
                "先跑 pilot 8 腿：2 分子 × {气相 M opt_freq, SMD M_minus opt_freq, 气相 M+ 单点, 气相 M− 单点}",
                "pilot 实测单腿核时在模型 +25% 内才继续其余 Tier 1；超出则回报重估，不得自行续投",
                "配额：排在 b742 之后，≤4 并发腿（16 CPU 顶格），分批提交",
            ]),
        ])),
        ("crest_available", False),
        ("sampling_protocol", SAMPLING_PROTOCOL),
        ("hash_policy", HASH_POLICY),
        ("scope", OrderedDict([
            ("cohort", "analysis_cohorts.main"),
            ("molecules", cohort),
            ("n_molecules", len(cohort)),
            ("states", ["M", "M_plus", "M_minus"]),
            ("quantities", [spec.name for spec in wp3p.QUANTITY_SPECS]),
            ("excluded", "LiM_plus / LiM_2plus（WP4 条件态）不在本 manifest 内"),
        ])),
        ("protocol", OrderedDict([
            ("functional", wp3p.PRODUCTION_FUNCTIONAL),
            ("basis", wp3p.PRODUCTION_BASIS),
            ("solvent_p2", wp3p.MEDIA["P2"]),
            ("solvent_p1", wp3p.MEDIA["P1"]),
            ("opt", wp3p.PRODUCTION_OPT_KEYWORD),
            ("freq", wp3p.PRODUCTION_FREQ_KEYWORD),
            ("scf", wp3p.PRODUCTION_SCF_KEYWORD),
            ("thermochemistry", wp3p.PRODUCTION_THERMOCHEMISTRY),
            ("temperature_k", wp3p.T_STANDARD_K),
            ("freeze_config", "config/production_method_freeze_v1.json (schema 1.3)"),
        ])),
        ("conformer_policy", CONFORMER_POLICY),
        ("cluster", CLUSTER),
        ("cost_model", COST_MODEL),
        ("measured_unit_costs", {state: {k: round(v, 3) for k, v in item.items()}
                                 for state, item in measured.items()}),
        ("counts", OrderedDict([
            ("n_unique_legs", len(unique_legs)),
            ("n_reused_smd_legs", len(reused)),
            ("n_legs_by_state", dict(sorted(state_counts.items()))),
            ("tier_totals", {str(tier): value for tier, value in tier_totals.items()}),
            ("rescue_reserve_core_hours", rescue),
            ("tier1_plus_rescue_core_hours", total_with_rescue),
        ])),
        ("reused", reused),
        ("per_quantity", per_quantity),
        ("legs", unique_legs),
        ("qc_contract", OrderedDict([
            ("scf", "SCF 收敛（TightSCF SlowConv）；不收敛重试而非降级"),
            ("geometry", {name: value for name, value in wp3p.GEOMETRY_THRESHOLDS.items()}),
            ("geometry_rule", "五项数值全部满足才 PASS；缺项记 UNKNOWN，不接受 CONVERGED 关键字自证"),
            ("frequency", "AnFreq 解析 Hessian，模式数 = 3N，虚频 0；否则按 §10 路由救援"),
            ("thermochemistry", "qRRHO 统一实现+版本+哈希；每腿记录 E_SP / ZPE / 热修正 / G_single"),
            ("spin", "记录 <S**2> 与多重度；自旋污染超阈值记 spin_contamination_flag"),
            ("connectivity", "原子映射后的连接与 fragment 组成；断裂记 motif_switch/断裂产物"),
            ("fragment_charge", "fragment 电荷/自旋分区；不合格记 not_evaluated，不拿它的能量算 EA"),
            ("state_chain", "生成→筛选→提交→SCF→几何→频率→身份→成员QC，逐段统计，"
                            "Slurm COMPLETED / ORCA 正常终止都不等于 accepted"),
        ])),
        ("risks", [
            OrderedDict([("risk", "CREST 缺失"),
                         ("detail", "集群 $HOME/project/soft 只有 orca 与 xtb，没有 crest；本地也没有"),
                         ("decision_needed", "批准 (a) 在集群安装 CREST 3.x，或 (b) 沿用已登记的 "
                                             "RDKit ETKDG 多种子 + GFN2-xTB 优化采样协议（现有 48 个 "
                                             "accepted slot 就是这个协议产出的）")]),
            OrderedDict([("risk", "配额饱和"),
                         ("detail", "提交时 hpxg 上已有 b742_opt 数组作业占用 pengqihang 的 16 CPU "
                                    "GrpTRES（pending 原因是 QOSMaxCpuPerUserLimit）"),
                         ("decision_needed", "WP3 批次要么排在 b742 之后，要么与 b742 协调并发")]),
            OrderedDict([("risk", "阴离子在气相不束缚"),
                         ("detail", "Week-4 的 r2SCAN-3c 审计给出 12/12 气相阴离子不束缚；生产级 "
                                    "P1v 必须先复算这个符号，P1a_red 默认不跑（Tier 3 门控）"),
                         ("decision_needed", "接受「气相 adiabatic EA 记 None」作为结论")]),
            OrderedDict([("risk", "既有 SMD 腿的五项数值未入账本"),
                         ("detail", "P2_ox 复用现有 M/M_plus 腿，但账本只有文字判定，没有 MaxG/RMSG/"
                                    "MaxD/RMSD 数值；WP0-B(t3) 修好三态 QC 前，严格数值验收仍是 UNKNOWN"),
                         ("decision_needed", "是否在 WP3 批次里顺带把既有 48 腿的五项数值回填")]),
        ]),
        ("evidence", OrderedDict([
            ("status_audit", "outputs/physics_completion/production/wp3_status_audit_v1.json"),
            ("contract_module", "src/electrolyte_ranking/wp3_production.py"),
            ("tests", "tests/test_wp3_production.py"),
            ("freeze_config", "config/production_method_freeze_v1.json"),
            ("sources_sha256", {
                "config/production_method_freeze_v1.json": sha256_file(
                    REPO / "config" / "production_method_freeze_v1.json"),
                "config/physics_completion_v1.yaml": sha256_file(PROTOCOL),
                "data/metadata/core_set.csv": sha256_file(CORE_SET),
                "outputs/physics_completion/cost/production_cost_ledger.csv": sha256_file(COST),
            }),
        ])),
    ])
    payload["manifest_hash"] = hashlib.sha256(
        json.dumps(payload, ensure_ascii=False, sort_keys=True).encode("utf-8")
    ).hexdigest()
    return payload


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render_markdown(payload: dict) -> str:
    lines: list[str] = []
    add = lines.append
    counts = payload["counts"]
    add("# WP3 生产 manifest v1（待 Lead 授权）")
    add("")
    add("- batch: `%s`（task %s，申请者 %s）" % (
        payload["batch_id"], payload["task"], payload["requested_by"]))
    add("- 授权状态：**%s**" % payload["authorization"]["status"])
    add("- manifest hash：`%s`" % payload["manifest_hash"])
    add("")
    add("## 1. 范围")
    add("")
    add("- 分子：%d 个（%s）" % (payload["scope"]["n_molecules"],
                             ", ".join(payload["scope"]["molecules"])))
    add("- 电荷态：M / M_plus / M_minus（中性/阳离子/阴离子，各自独立采样与优化）")
    add("- 目标量：%s" % ", ".join("`%s`" % q for q in payload["scope"]["quantities"]))
    add("- 协议：%s/%s，P2 = %s，P1 = %s，%s + %s + %s，%s" % (
        payload["protocol"]["functional"], payload["protocol"]["basis"],
        payload["protocol"]["solvent_p2"], payload["protocol"]["solvent_p1"],
        payload["protocol"]["opt"], payload["protocol"]["freq"],
        payload["protocol"]["scf"], payload["protocol"]["thermochemistry"]))
    crest = payload["sampling_protocol"]
    add("- 采样：`crest_available=%s`（%s）；采用%s" % (
        str(crest["crest_available"]).lower(), crest["crest_status"], crest["approved_route"]))
    add("  - 限制：%s" % crest["limitation"])
    add("  - 复算政策：%s" % crest["crest_recheck_policy"])
    add("")
    add("## 2. 结构数与核时")
    add("")
    add("| 档 | 腿数（去重后） | 预估核时 | 16 CPU 满配额墙钟 |")
    add("| --- | --- | --- | --- |")
    label = {1: "Tier 1（必需：P1v + 气相 M + P1a_ox + SMD 阴离子）",
             2: "Tier 2（柔性分子 3→6 采样扩样）",
             3: "Tier 3（条件：气相绝热 EA，阴离子束缚才跑）"}
    for tier in ("1", "2", "3"):
        value = counts["tier_totals"][tier]
        add("| %s | %d | %.1f core-h | %.1f h |" % (
            label[int(tier)], value["n_legs"], value["core_hours"], value["wall_hours_at_quota"]))
    add("| 救援预留（Tier 1 × %d%%） | - | %.1f core-h | %.1f h |" % (
        int(payload["cost_model"]["rescue_reserve_fraction"] * 100),
        counts["rescue_reserve_core_hours"],
        round(counts["rescue_reserve_core_hours"] / payload["cluster"]["grp_tres_cpu"], 1)))
    add("")
    add("**建议批准范围：Tier 1 + 救援预留 = %.1f core-h**（约 %.1f 天满配额墙钟）。" % (
        counts["tier1_plus_rescue_core_hours"],
        counts["tier1_plus_rescue_core_hours"] / payload["cluster"]["grp_tres_cpu"] / 24.0))
    add("")
    add("各态腿数：%s" % ", ".join("%s:%d" % (k, v) for k, v in counts["n_legs_by_state"].items()))
    add("")
    add("## 3. 成本模型（哪些是实测、哪些是假设）")
    add("")
    add("- 实测：`%s` 的 Opt+AnFreq 核时（core-hour）" % payload["cost_model"]["measured_unit"])
    add("- 按态实测中位数：%s" % ", ".join(
        "%s=%.3f(n=%d)" % (k, v["median"], v["n"]) for k, v in payload["measured_unit_costs"].items()))
    add("- 气相折算：×%.2f（%s）" % (payload["cost_model"]["gas_factor"],
                                  payload["cost_model"]["gas_factor_note"]))
    add("- 单点：%.2f core-h/腿（%s）" % (payload["cost_model"]["sp_core_hours"],
                                       payload["cost_model"]["sp_note"]))
    add("")
    add("## 4. 集群与调度")
    add("")
    for key, value in payload["cluster"].items():
        add("- `%s`：%s" % (key, value))
    add("")
    add("## 5. 每腿 QC 合同")
    add("")
    for key, value in payload["qc_contract"].items():
        add("- **%s**：%s" % (key, value))
    add("")
    add("## 6. 风险与需要 Lead 决定的事项")
    add("")
    for risk in payload["risks"]:
        add("- **%s**：%s" % (risk["risk"], risk["detail"]))
        add("  - 需要决定：%s" % risk["decision_needed"])
    add("")
    add("## 7. 证据")
    add("")
    for key, value in payload["evidence"].items():
        if key == "sources_sha256":
            continue
        add("- `%s`：%s" % (key, value))
    add("")
    add("源文件 SHA256：")
    add("")
    for key, value in payload["evidence"]["sources_sha256"].items():
        add("- `%s`：`%s`" % (key, value))
    add("")
    add("## 8. 哈希与复算")
    add("")
    policy = payload["hash_policy"]
    add("- 规范内容哈希（本文件里声明的 `manifest_hash`）：`%s`" % payload["manifest_hash"])
    add("- 规范哈希口径：%s" % policy["canonical_content_hash"])
    add("- 字节哈希：%s" % policy["byte_hash"])
    add("- 字节哈希登记处：%s" % policy["byte_hash_location"])
    add("- 写盘换行：%s" % policy["write_newline_policy"])
    add("- 复算：`%s`" % policy["verify"])
    add("")
    return "\n".join(lines) + "\n"


def canonical_hash(payload: dict) -> str:
    """规范内容哈希：排除自指的 ``manifest_hash``，与换行风格无关。"""

    body = {key: value for key, value in payload.items() if key != "manifest_hash"}
    return hashlib.sha256(
        json.dumps(body, ensure_ascii=False, sort_keys=True).encode("utf-8")
    ).hexdigest()


def legs_hash(payload: dict) -> str:
    """腿清单的规范哈希（用于证明「补元数据没有改范围」）。"""

    return hashlib.sha256(
        json.dumps(payload["legs"], ensure_ascii=False, sort_keys=True).encode("utf-8")
    ).hexdigest()


def render_bytes(payload: dict) -> bytes:
    """按写盘格式渲染字节（LF）。用于逐字节复算，不经过任何换行翻译。"""

    return (json.dumps(payload, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def verify_bytes(expected: bytes, actual: bytes) -> list[str]:
    """逐字节比对，并把「CRLF」与「内容不一致」分开报（回归测试也复用这个函数）。"""

    problems: list[str] = []
    if b"\r\n" in actual:
        problems.append("actual contains CRLF (generated text must be LF)")
    if actual != expected:
        left = actual.decode("utf-8", "replace").splitlines()
        right = expected.decode("utf-8", "replace").splitlines()
        line = next((index for index, (a, b) in enumerate(zip(left, right), 1) if a != b),
                    min(len(left), len(right)) + 1)
        problems.append("bytes differ from a fresh build (first differing line %d)" % line)
    return problems


def verify() -> int:
    """``--verify``：重建后与磁盘文件比对，干净克隆可复算。

    比对三项：规范内容哈希、腿清单哈希、文件字节 sha256（打印供与授权记录核对）。
    不一致返回 1（fail-closed），缺失返回 2。
    """

    payload = build_manifest()
    json_path = OUT_DIR / "wp3_manifest_v1.json"
    if not json_path.is_file():
        print("MISSING %s" % json_path.relative_to(REPO))
        return 2
    raw = json_path.read_bytes()
    on_disk = json.loads(raw.decode("utf-8"))
    checks = OrderedDict()
    checks["canonical_hash"] = on_disk.get("manifest_hash") == canonical_hash(payload)
    checks["legs_hash"] = legs_hash(on_disk) == legs_hash(payload)
    checks["rebuilt_matches_declared"] = payload["manifest_hash"] == canonical_hash(payload)
    byte_problems = verify_bytes(render_bytes(payload), raw)
    checks["byte_identical"] = not byte_problems
    for problem in byte_problems:
        print("BYTE PROBLEM: %s" % problem)
    print("canonical_hash=%s" % canonical_hash(payload))
    print("legs_hash=%s" % legs_hash(payload))
    print("file_sha256=%s" % hashlib.sha256(raw).hexdigest())
    print("file_lines_crlf=%d" % raw.count(b"\r\n"))
    for name, ok in checks.items():
        print("%-24s %s" % (name, "PASS" if ok else "FAIL"))
    return 0 if all(checks.values()) else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只构建并打印摘要，不写文件")
    parser.add_argument("--verify", action="store_true",
                        help="重建并与磁盘文件比对规范哈希/腿哈希/字节哈希")
    args = parser.parse_args(argv)

    if args.verify:
        return verify()

    payload = build_manifest()
    if args.check:
        print(json.dumps(payload["counts"], ensure_ascii=False, indent=2))
        return 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path = OUT_DIR / "wp3_manifest_v1.json"
    md_path = OUT_DIR / "wp3_manifest_v1.md"
    # newline="\n"：工作树字节 = git blob 字节，字节 sha256 才能跨 checkout 逐位核对
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")
    md_path.write_text(render_markdown(payload), encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print("canonical_hash=%s" % payload["manifest_hash"])
    print("file_sha256=%s" % hashlib.sha256(json_path.read_bytes()).hexdigest())
    print(json.dumps(payload["counts"]["tier_totals"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
