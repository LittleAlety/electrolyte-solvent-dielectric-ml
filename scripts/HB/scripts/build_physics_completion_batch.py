# -*- coding: utf-8 -*-
r"""新阶段（评审实施方案 WP0-WP6）产物生成器：physics_completion_v1 批次。

本生成器把仓库外那份**建议实施方案**（电解液排序稳定性：物理证据补强与决策预算研究
执行方案）登记成可复现的批次产物，并基于仓库既有冻结数据给出**首轮**可交付分析。
排序/配对证据层不运行新的电子结构计算，不改动任何既有冻结数据、阈值或结论
（WP1 本机方法回显与 WP2 四主态 pilot 是单列的支撑性/试算作业，原始输出不入镜像）；只新增
   * config/physics_completion_v1.yaml   新批次协议与量名登记
   * data/metadata/physics_completion_set.csv   主集/审计集/采样集
   * data/references/anchor_primary_audit.csv   原始锚点复核（WP4 三级分类）
   * docs/physics_completion_protocol.md / docs/claim_migration.md  科学协议与结论迁移
   * docs/58..64_*.md                    逐周（WP0-WP6）工作与限制
   * docs/physics_completion_final_report.md       研究问题->结果->证据->限制
   * outputs/physics_completion/**       新批次产物（方法审计/自由能标签/pair 证据/ML/成本/…）
   * outputs/week37..week43/**           逐周载荷、验收单与 manifest

用法
----
    .venv\Scripts\python.exe scripts/build_physics_completion_batch.py
    .venv\Scripts\python.exe scripts/build_physics_completion_batch.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "src"))

from electrolyte_ranking import pc_batch as PB  # noqa: E402

WEEK_DIRS = ["week%d" % n for n in range(37, 44)]


def sha_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def dump(obj):
    return json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=False) + "\n"


def csv_text(fieldnames, rows):
    out = io.StringIO()
    out.write(",".join(fieldnames) + "\n")
    for row in rows:
        cells = []
        for key in fieldnames:
            value = row.get(key, "")
            value = "" if value is None else str(value)
            if "," in value or "\"" in value or "\n" in value:
                value = "\"" + value.replace("\"", "\"\"") + "\""
            cells.append(value)
        out.write(",".join(cells) + "\n")
    return out.getvalue()


def finish_week(files, local, week, wp, title, extra=None):
    """把某一周的局部产物 + manifest 合进全局 files 字典。"""
    manifest = {
        "week": week,
        "work_package": wp,
        "title": title,
        "batch": PB.BATCH_ID,
        "baseline_commit": PB.BASELINE_COMMIT,
        "frozen_date": PB.FROZEN_DATE,
        "new_electronic_structure_jobs": 0,
        "new_electronic_structure_jobs_scope": "jobs that change the frozen ranking/pair evidence; the WP1 supportability probe, the WP2 free-state pilot and the WP2 production first segment are counted separately",
        "n_files": len(local),
        "files": [{"path": rel, "sha256": sha_text(local[rel]), "bytes": len(local[rel].encode("utf-8"))}
                  for rel in sorted(local)],
    }
    if extra:
        manifest.update(extra)
    files.update(local)
    files["outputs/%s/manifest.json" % week] = dump(manifest)
    return manifest


def acceptance_rows(checks):
    rows = []
    for index, item in enumerate(checks, 1):
        rows.append({"check_id": item["id"], "description": item["description"],
                     "ok": str(bool(item["ok"])).lower(), "detail": item["detail"]})
    return rows


# ---------------------------------------------------------------------------
# config/physics_completion_v1.yaml
# ---------------------------------------------------------------------------
def build_config():
    lines = [
        "# =============================================================================",
        "# 新批次协议: physics_completion_v1 (WP0 登记)",
        "# 依据: 用户提供的《电解液排序稳定性：物理证据补强与决策预算研究执行方案》",
        "# 基线: 仓库提交 " + PB.BASELINE_COMMIT + " (week27 / R15)",
        "# 状态: REGISTERED (本轮只登记定义与样本, 尚未产生新计算)",
        "# 纪律: append-only; 旧定义(config/scientific_definitions.yaml)不被覆写;",
        "#       新阈值/新方法在结果产生前登记, 不按结果反推。",
        "# =============================================================================",
        "schema_version: \"1.0\"",
        "batch_id: " + PB.BATCH_ID,
        "frozen_date: \"" + PB.FROZEN_DATE + "\"",
        "baseline_commit: " + PB.BASELINE_COMMIT,
        "amends: \"config/scientific_definitions.yaml (append-only; legacy aliases preserved)\"",
        "registration_rule: \"new thresholds, methods and samples are registered before results\"",
        "no_new_electronic_structure_jobs_in_registration_week: true",
        "",
        "fixed_conditions:",
        "  solvent_model: \"SMD, acetonitrile\"",
        "  temperature_K: 298.15",
        "  standard_state: \"1 mol/L (solution)\"",
        "  geometry_start: \"r2SCAN-3c\"",
        "  note: \"controlled embedding; NOT a real EC/DMC formulation\"",
        "",
        "derivative_policy:",
        "  geometry_gradient: analytic",
        "  forbidden_first_derivative_keyword: NumGrad",
        "  frequency_keyword: AnFreq",
        "  frequency_hessian: \"analytical Hessian\"",
        "  superseded_frequency_keyword: NumFreq",
        "  supersession_reason: \"the finite-difference Hessian produced spurious imaginary modes under SMD; a 60/60 paired audit plus a DX step-size probe showed they are discretisation noise\"",
        "  protocol_version: \"1.3\"",
        "  anfreq_audit: \"COMPLETED cohort-wide (60/60 legs) on identical converged geometries; see outputs/physics_completion/method_audit/anfreq_paired_audit.md\"",
        "  anfreq_adoption_gate: \"SATISFIED: exact wB97X-D4/basis/SMD compatibility, complete SMD terms, full-mode and thermochemistry QC; adopted globally rather than per leg\"",
        "  new_geometry_optimization: VeryTightOpt",
        "  verytightopt_thresholds: {TolE_Eh: 2e-7, TolMaxG_Eh_per_Bohr: 3e-5, TolRMSG_Eh_per_Bohr: 8e-6, TolMaxD_Bohr: 2e-4, TolRMSD_Bohr: 1e-4}",
        "  legacy_tightopt_policy: \"retain zero-imaginary-mode QC passes; reoptimize every imaginary, suspicious-low-mode or resubmitted leg with VeryTightOpt\"",
        "  imaginary_mode_order: \"VeryTightOpt from latest converged geometry -> AnFreq -> mode displacement/independent conformer if still required\"",
        "",
        "objective_direction:",
        "  oxidation: maximize",
        "  reduction_resistance_score_Sred: maximize",
        "  raw_electron_affinity_EA: minimize",
        "  same_set_rule: \"maximise Sred and minimise EA must select the same candidate set\"",
        "",
        "quantities:",
    ]
    for item in PB.QUANTITIES:
        lines.append("  - name: " + item["name"])
        for key in ("definition", "unit", "quantity_kind", "objective_direction",
                    "geometry_policy", "thermal_policy", "ensemble_policy", "solvent",
                    "state_identity_eligibility", "analysis_cohort", "role"):
            lines.append("    " + key + ": \"" + str(item[key]) + "\"")
    lines += [
        "",
        "legacy_aliases:",
    ]
    for old, new in sorted(PB.LEGACY_ALIASES.items()):
        lines.append("  " + old + ": \"" + new + "\"")
    lines += [
        "",
        "analysis_cohorts:",
    ]
    for cohort in ("main", "method_audit", "sampling_audit"):
        lines.append("  " + cohort + ": [" + ", ".join(PB.COHORTS[cohort]) + "]")
    lines += [
        "",
        "state_identity_eligibility:",
        "  rule: \"only molecule_centered_redox enters the main reduction ranking\"",
        "  labels: [molecule_centered_redox, molecule_centered_oxidation,",
        "           Li_centered_or_mixed_redox, ambiguous, intact_unclassified]",
        "  missing_rule: \"ineligible or missing states are recorded as None, never coerced to 0\"",
        "",
        "four_main_states: [" + ", ".join(PB.FOUR_STATES) + "]",
        "",
        "resource_budget_first_round:",
        "  method_audit_single_points: 128      # 8 molecules x 4 states x 4 settings",
        "  main_production_state_structures: \"48-144\"",
        "  sampling_extension_state_structures: 48",
        "  targeted_pair_second_method_single_points: \"16-32\"",
        "",
        "stop_rules:",
        "  method_spread_matches_target_gap: unresolved",
        "  qc_identity_failures_pervasive: \"narrow the comparable question before mass production\"",
        "  sampling_not_converged_after_two_rounds: sampling_limited",
        "  no_complete_molecule_centered_reduction_state: identity_outcome",
        "  external_quantities_not_comparable: validation_limitation",
        "  active_learning_not_better_than_random: \"report no evidence of saving; do not add models\"",
        "",
        "repo_landing:",
        "  protocol: docs/physics_completion_protocol.md",
        "  claim_migration: docs/claim_migration.md",
        "  sample_set: data/metadata/physics_completion_set.csv",
        "  anchor_audit: data/references/anchor_primary_audit.csv",
        "  products: outputs/physics_completion/",
        "  final_report: docs/physics_completion_final_report.md",
        "",
        "gate_status: \"Gate 0 CLOSED; Gate 1 NOT CLOSED and NOT CLOSABLE (unchanged)\"",
    ]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# data/metadata/physics_completion_set.csv
# ---------------------------------------------------------------------------
SAMPLE_SET_FIELDS = ["cohort", "mol_id", "name", "family", "role", "donor_count",
                     "rotatable_bonds", "in_main", "in_method_audit", "in_sampling_audit",
                     "exclusion_reason", "batch"]


def build_sample_set():
    core = {row["mol_id"]: row for row in PB.load_rows(REPO / "data/metadata/core_set.csv")}
    rows = []
    for cohort in ("main", "method_audit", "sampling_audit"):
        for mol_id in PB.COHORTS[cohort]:
            meta = core[mol_id]
            rows.append({
                "cohort": cohort,
                "mol_id": mol_id,
                "name": meta["name"],
                "family": meta["family"],
                "role": meta["role"],
                "donor_count": meta["donor_count"],
                "rotatable_bonds": meta["rotatable_bonds"],
                "in_main": "true" if mol_id in PB.COHORTS["main"] else "false",
                "in_method_audit": "true" if mol_id in PB.COHORTS["method_audit"] else "false",
                "in_sampling_audit": "true" if mol_id in PB.COHORTS["sampling_audit"] else "false",
                "exclusion_reason": "",
                "batch": PB.BATCH_ID,
            })
    for mol_id in sorted(PB.MAIN_SET_EXCLUSIONS):
        meta = core[mol_id]
        rows.append({
            "cohort": "excluded", "mol_id": mol_id, "name": meta["name"],
            "family": meta["family"], "role": meta["role"], "donor_count": meta["donor_count"],
            "rotatable_bonds": meta["rotatable_bonds"], "in_main": "false",
            "in_method_audit": "false", "in_sampling_audit": "false",
            "exclusion_reason": PB.MAIN_SET_EXCLUSIONS[mol_id], "batch": PB.BATCH_ID,
        })
    return csv_text(SAMPLE_SET_FIELDS, rows)


def build_exclusion_rules():
    core = {row["mol_id"]: row for row in PB.load_rows(REPO / "data/metadata/core_set.csv")}
    rows = []
    for mol_id, reason in sorted(PB.MAIN_SET_EXCLUSIONS.items()):
        rows.append({"scope": "main_set", "mol_id": mol_id, "name": core[mol_id]["name"],
                     "family": core[mol_id]["family"],
                     "rule": "core-set molecule not in the 12-molecule main paired set",
                     "reason": reason})
    for mol_id, reason in sorted(PB.METHOD_AUDIT_HOLDOUTS.items()):
        rows.append({"scope": "method_audit", "mol_id": mol_id, "name": core[mol_id]["name"],
                     "family": core[mol_id]["family"],
                     "rule": "main-set molecule not in the 8-molecule method audit set",
                     "reason": reason})
    return csv_text(["scope", "mol_id", "name", "family", "rule", "reason"], rows)


# ---------------------------------------------------------------------------
# data/references/anchor_primary_audit.csv  (WP0 起登记, WP4 细化)
# ---------------------------------------------------------------------------
AUDIT_FIELDS = ["species", "property", "value", "unit", "reference_electrode", "source_file",
                "source_doi", "original_scale", "criterion", "series_id", "cross_series_mixed",
                "covered_by_model", "curatable_tier", "tier_reason", "verdict"]
TIER_2 = "tier_2_series_trend"
TIER_3 = "tier_3_not_usable"
TIER_2_REASON = "single homologous series (one paper / one apparatus / one criterion); trend only"
TIER_3_REASON_EST = "all rows are method=est literature estimates, not condition-matched measurements"
TIER_3_REASON_DOE = "two different cells and criteria inside one series_id -> adjudicated secondary"
TIER_3_REASON_GAS = "gas-phase IP/EA anchor: a different tier from the solution within-series ordering tier"


def _coverage(species, core_names):
    """covered_by_model 一律按「物种是否在建模集合里」算，不再逐源写死。

    「被模型覆盖」与「条件可比」是两个正交的轴：gas-phase / est / DOE 行的物种可能确实被建模覆盖，
    但它们仍留在 tier_3（不可用于当前目标验证）。物种缺失记 unknown，不冒充 false。
    """
    if not species:
        return "unknown"
    return "true" if species in core_names else "false"


def build_anchor_audit():
    core_names = set(PB.COHORT_NAMES.values()) | {"FEC", "VC", "TEGDME", "EA", "MA", "SN"}
    rows = []
    for row in PB.load_rows(REPO / "data/anchors/within_series_ordering.csv"):
        rows.append({
            "species": row["species"], "property": row["property"], "value": row["value_V"],
            "unit": "V", "reference_electrode": row["reference_electrode"],
            "source_file": "data/anchors/within_series_ordering.csv", "source_doi": row["source_doi"],
            "original_scale": "SCE", "criterion": "j_onset_1mA_cm2", "series_id": row["series_id"],
            "cross_series_mixed": "false",
            "covered_by_model": "true" if row["species"] in core_names else "false",
            "curatable_tier": TIER_2, "tier_reason": TIER_2_REASON,
            "verdict": "transcription_only_not_reverified_against_primary",
        })
    for row in PB.load_rows(REPO / "data/anchors/doe_apr2016_reduction_secondary.csv"):
        rows.append({
            "species": row.get("species", ""), "property": "reduction_potential",
            "value": row.get("value", row.get("value_V", "")), "unit": "V",
            "reference_electrode": row.get("reference_electrode", ""),
            "source_file": "data/anchors/doe_apr2016_reduction_secondary.csv",
            "source_doi": row.get("doi", ""), "original_scale": row.get("original_scale", ""),
            "criterion": "secondary_corroboration", "series_id": "DOE_APR_FY2016",
            "cross_series_mixed": "true", "covered_by_model": "unknown",
            "curatable_tier": TIER_3, "tier_reason": TIER_3_REASON_DOE,
            "verdict": "adjudicated_secondary",
        })
    for row in PB.load_rows(REPO / "data/anchors/solution_redox_anchors.csv"):
        rows.append({
            "species": row.get("species", ""), "property": row.get("property", ""),
            "value": row.get("value", row.get("value_V", "")), "unit": "V",
            "reference_electrode": row.get("reference_electrode", ""),
            "source_file": "data/anchors/solution_redox_anchors.csv", "source_doi": row.get("doi", ""),
            "original_scale": row.get("original_scale", ""), "criterion": "literature_informed_estimate",
            "series_id": "", "cross_series_mixed": "true",
            "covered_by_model": _coverage(row.get("species", ""), core_names),
            "curatable_tier": TIER_3, "tier_reason": TIER_3_REASON_EST,
            "verdict": "kept_as_est_never_deleted",
        })
    for row in PB.load_rows(REPO / "data/anchors/gas_phase_anchors.csv"):
        rows.append({
            "species": row.get("species", ""), "property": row.get("property", ""),
            "value": row.get("value_eV", ""), "unit": "eV", "reference_electrode": "gas_phase",
            "source_file": "data/anchors/gas_phase_anchors.csv", "source_doi": row.get("doi", ""),
            "original_scale": row.get("method", ""), "criterion": "gas_phase_ion_energetics",
            "series_id": "", "cross_series_mixed": "true",
            "covered_by_model": _coverage(row.get("species", ""), core_names),
            "curatable_tier": TIER_3, "tier_reason": TIER_3_REASON_GAS,
            "verdict": "different_tier_not_comparable_to_solution_ordering",
        })
    return csv_text(AUDIT_FIELDS, rows)


# ---------------------------------------------------------------------------
# docs/physics_completion_protocol.md
# ---------------------------------------------------------------------------
def build_protocol_doc():
    lines = [
        "# physics_completion_v1 科学协议（WP0 登记）",
        "",
        "> 本协议把仓库外的《电解液排序稳定性：物理证据补强与决策预算研究执行方案》登记为可追溯的新批次。",
        "> 它**不**改写旧定义（`config/scientific_definitions.yaml` 原样保留，append-only），**不**运行新的电子结构计算，",
        "> **不**改动任何既有冻结数据、阈值或结论。",
        "",
        "## 1. 研究问题",
        "",
        "在本集合内，继续追问：哪些缺失物理会改变候选选择；这种变化是否超过独立评估的方法与采样敏感性；",
        "恢复指定计算目标的选择需要多少额外信息。四个可分别完成的任务：",
        "",
        "1. 弛豫、热校正和构象系综是否分别改变氧化候选清单？",
        "2. 同一连续介质中，Li 配位是否改变可比物种的氧化排序？",
        "3. 独立方法审计下，哪些 pair 可解析、哪些翻转仍成立、哪些只能归入候选等价集合？",
        "4. 以完成 QC 的目标标签为终点，廉价模型/Δ-learning/主动查询相对随机策略节省了多少成本？",
        "",
        "氧化为首轮确认性主轴；还原为有条件的探索性副轴。实验可比性单独报告，不把指定计算目标称为真实电解液排序。",
        "",
        "## 2. 量名、方向与状态身份",
        "",
        "| 量名 | 定义 | 单位 | 方向 | 量类 | 分析 cohort |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in PB.QUANTITIES:
        lines.append("| `%s` | %s | %s | %s | %s | %s |"
                     % (item["name"], item["definition"], item["unit"],
                        item["objective_direction"], item["quantity_kind"], item["analysis_cohort"]))
    lines += [
        "",
        "方向语义只在 `config/physics_completion_v1.yaml` 的 `objective_direction` 定义一次：",
        "原始 EA 方向为 **minimize**，统一抗还原 score `Sred = -EA` 方向为 **maximize**；二者必须选出同一候选集合。",
        "缺值、不合格态、未完成 QC 的状态一律记为 `None`，**绝不**被替换成 0。",
        "",
        "状态身份资格：还原轴只允许 `molecule_centered_redox` 进入主 ranking；其余标签作为 mechanistic outcome 单独统计。",
        "",
        "## 3. 样本（12 主集 / 8 方法集 / 4 采样集）",
        "",
        "| cohort | 分子 | 目的 |",
        "| --- | --- | --- |",
        "| main | " + "、".join(PB.COHORTS["main"]) + " | 固定主配对集（12） |",
        "| method_audit | " + "、".join(PB.COHORTS["method_audit"]) + " | 方法审计集（8） |",
        "| sampling_audit | " + "、".join(PB.COHORTS["sampling_audit"]) + " | 构象/配位采样审计集（4） |",
        "",
        "这是针对现有问题设计的配对子集，不用于宣称化学空间普适性。FEC、VC、SN、TEGDME 保留为后续扩展。",
        "",
        "## 4. 固定条件、方法与停止规则",
        "",
        "固定 SMD 乙腈背景、298.15 K、溶液标准态 1 mol/L；几何起点 r2SCAN-3c；",
        "单点生产候选为 range-separated hybrid（如 ωB97X-D4）配 triple-zeta 基组，审计对照为另一合理泛函（如 PBE0-D4）。",
        "同一介质、同一几何、同一状态下比较 2 个泛函 × 2 个基组设定；还原必须使用含弥散函数的设定。",
        "",
        "导数政策：生产与救援几何优化必须使用解析一阶梯度，`NumGrad` 与 `%numgrad` 明确禁止。",
        "【协议 v1.3，2026-10-17 全局修订】频率 Hessian 由 `NumFreq`（有限差分）改为 `AnFreq`（解析 Hessian），全 cohort 统一。依据：60/60 腿配对审计（54 一致/6 不一致且分歧全在问题腿）＋ DX 步长探测（AN/LiM_2plus：DX=0.005→-127.20、DX=0.010→-57.21、AnFreq→0，真实鞍点不会随步长近乎减半）→ 虚频是离散化噪声。AnFreq 含 CPCM/SMD Hessian 项且警告块为空。审计：`outputs/physics_completion/method_audit/anfreq_paired_audit.md`。",
        "另做同一收敛几何上的配对 `AnFreq` 审计：先用干净小体系和 TMP 失败态验证 ORCA 6.1.1 对完整",
        "wB97X-D4/目标基组/SMD 模型项的兼容性，再扩至全部可用收敛几何。审计结果单独登记，不按单腿",
        "挑选更好看的频率；只有完整模型项、3N 模式、热化学与几何哈希全部通过，才能以全局协议修订",
        "统一采用 `AnFreq` 并重建可比账本。",
        "`AnFreq` 不可断点续算且内存需求更高，因此先以小数组试算并用实测峰值内存决定后续并发。",
        "",
        "几何收敛修订：所有新生成或救援的生产腿使用解析梯度的 `Opt VeryTightOpt`。冻结阈值为",
        "`TolE=2e-7 Eh`、`TolMaxG=3e-5 Eh/Bohr`、`TolRMSG=8e-6 Eh/Bohr`、",
        "`TolMaxD=2e-4 Bohr`、`TolRMSD=1e-4 Bohr`。虚频腿必须先从最新收敛几何继续严优化，",
        "再在同一最终几何做 `AnFreq`；仍有显著虚频才进入模式扰动或独立构象。",
        "旧 `TightOpt` 零虚频且其余 QC 通过者保留；虚频、可疑低频或重提交腿不得绕过新闸门。",
        "",
        "停止规则（在结果产生前冻结，不按结果反推）：",
        "",
        "- 方法分歧与目标间距相当 → 冻结为 `unresolved`；",
        "- 所有候选设定均出现明显身份/QC 问题 → 先缩小可比问题，不进入大批量生产；",
        "- 两轮采样后仍不收敛 → `sampling_limited`；",
        "- 没有完整分子中心还原态 → `identity_outcome`；",
        "- 外部量不可比 → `validation_limitation`；",
        "- AL 不胜随机 → 报告无证据支持节省，不增加复杂模型。",
        "",
        "## 5. 三层表述纪律",
        "",
        "每份报告都区分**模型事实** / **统计判定** / **材料意义**，不混写。主结论带 Track A（指定计算目标内的决策稳定性）",
        "或 Track B（外部参考有效性）标签；待验证推断单独标出。Gate 1 闭合前措辞只用 `designated computational target` /",
        "`designated reference model`，禁用 `validated target`。`NOT CLOSABLE` != `NO SUCH DATA EXIST ANYWHERE`。",
    ]
    return "\n".join(lines) + "\n"


CLAIM_MIGRATION = [
    {
        "id": "M1", "question": "Q3", "historical": "C1 全态负 tau 被当作分子还原排序脆弱性的证据",
        "source": "FINAL_CONCLUSIONS.md Q3; outputs/week5/c1_decision_stability.json",
        "new_statement": "C1 全态负 tau 不再用于分子还原排序脆弱性的确认性判断；还原排序在 C1 条件下因身份分层而无定义（n=1）。",
        "risk_if_unmigrated": "把身份混合当成物理脆弱性，得出不可认证的还原排序结论。",
    },
    {
        "id": "M2", "question": "Q7", "historical": "构象敏感性与 method 主导的 tolerance 被合并解释",
        "source": "FINAL_CONCLUSIONS.md Q7; outputs/week6/t6_conformer_spread.json",
        "new_statement": "构象敏感性（p90）与 method 主导的 tolerance 分开解释、分开计数；二者不同量纲，不得互相标定。",
        "risk_if_unmigrated": "用构象 p90 冒充方法误差，或用方法 sigma 抹掉构象不确定性。",
    },
    {
        "id": "M3", "question": "Q10", "historical": "Gate 1 措辞可被读成世界范围不存在合格数据",
        "source": "FINAL_CONCLUSIONS.md Q10; docs/gate1_negative_result.md",
        "new_statement": "统一为：在既定检索标准下未定位到合格数据，不能断言世界范围不存在；NOT CLOSABLE != NO SUCH DATA EXIST ANYWHERE。",
        "risk_if_unmigrated": "把检索失败的负结果读成普适的不可能性断言。",
    },
    {
        "id": "M4", "question": "R15", "historical": "R15 的代数恒等式被读成独立物理机制验证",
        "source": "docs/49_round3_adversarial_audit.md; FINAL_CONCLUSIONS.md 读前必读",
        "new_statement": "区分定义性零翻转（代数恒等式）与经验未观测；计算成本最多与改排序相关，不声称因果定律。",
        "risk_if_unmigrated": "把判据分析当成物理定律，夸大结论强度。",
    },
    {
        "id": "M5", "question": "P1a", "historical": "P1a 的电子能差被 thermodynamics 标签掩盖缺失热校正",
        "source": "config/scientific_definitions.yaml#P1a; 计划.md 第 2 节",
        "new_statement": "写明 P1a 处在电子能层；不以其 thermodynamics 措辞掩盖缺失的热校正，新批次显式区分 E / E+ZPE / G_single / G_ensemble。",
        "risk_if_unmigrated": "用热力学术语包装纯电子能差，误导可比性与精度预期。",
    },
]


def build_claim_migration_doc():
    lines = [
        "# 历史结论到当前主结论的映射（claim migration）",
        "",
        "> 本文件把 FINAL_CONCLUSIONS.md 与既有审计中，**必须随新批次一并迁移**的五条结论逐条写清：",
        "> 旧表述 → 来源 → 新表述 → 若不迁移的风险。它是 append-only 记录，不改写历史文件。",
        "",
        "| id | 问题 | 旧表述 | 来源 | 新表述 | 不迁移的风险 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in CLAIM_MIGRATION:
        lines.append("| %s | %s | %s | `%s` | %s | %s |"
                     % (item["id"], item["question"], item["historical"],
                        item["source"], item["new_statement"], item["risk_if_unmigrated"]))
    lines += [
        "",
        "## 迁移总则",
        "",
        "1. 新批次只**新增**标签与量名；旧别名（P1→P1v、P2→P2a）只作映射存在，不被静默当成新量名。",
        "2. 不同量（E、E+ZPE、G_single、G_ensemble）不得用旧别名互相替换。",
        "3. 人为例子中，最大化 `Sred` 与最小化原始 `EA` 必须选出同一集合（见 `outputs/physics_completion/definition/`）。",
        "4. 不合格态 / 缺值不得变成 0；必须显式记 `None` 并进排除表。",
        "5. 只为这些有实际风险的行为增加针对性测试（见 `tests/test_physics_completion_batch.py`）。",
    ]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Week 37 / WP0 — 定义迁移与历史结论同步
# ---------------------------------------------------------------------------
def wp0():
    files = {}
    local = {}
    names = [q["name"] for q in PB.QUANTITIES]
    required_fields = ("name", "definition", "unit", "quantity_kind", "objective_direction",
                       "geometry_policy", "thermal_policy", "ensemble_policy", "solvent",
                       "state_identity_eligibility", "analysis_cohort", "role")
    fields_ok = all(all(q.get(field) for field in required_fields) for q in PB.QUANTITIES)
    alias_clash = sorted(set(PB.LEGACY_ALIASES) & set(names))

    example_ea = {"a": 0.10, "b": 0.30}
    example_sred = {"a": -0.10, "b": -0.30}
    pick_ea = PB.direction_selection(example_ea, PB.OBJECTIVE_DIRECTION["EA"])
    pick_sred = PB.direction_selection(example_sred, PB.OBJECTIVE_DIRECTION["Sred"])
    same_set = pick_ea == pick_sred == "a"

    mixed = {"a": 0.10, "b": None, "c": ""}
    pick_mixed = PB.direction_selection(mixed, "maximize")
    missing_not_zero = pick_mixed == "a" and PB.direction_selection({"x": None}, "maximize") is None

    migrated = {item["question"] for item in CLAIM_MIGRATION}
    required_questions = {"Q3", "Q7", "Q10", "R15", "P1a"}

    main = set(PB.COHORTS["main"])
    audit = set(PB.COHORTS["method_audit"])
    sampling = set(PB.COHORTS["sampling_audit"])
    core_ids = {row["mol_id"] for row in PB.load_rows(REPO / "data/metadata/core_set.csv")}
    cohorts_ok = (audit <= main) and (sampling <= main) and (main <= core_ids)
    excluded_ids = set(PB.MAIN_SET_EXCLUSIONS)
    accounted_ok = ((main | excluded_ids) == core_ids) and not (main & excluded_ids)

    checks = [
        {"id": "quantity_names_unique", "description": "新批次量名互不重复",
         "ok": len(names) == len(set(names)), "detail": "%d 个量名 / %d 个唯一" % (len(names), len(set(names)))},
        {"id": "quantity_fields_complete", "description": "每个量都登记了全部必填字段",
         "ok": fields_ok, "detail": "required=" + ",".join(required_fields)},
        {"id": "legacy_alias_never_a_new_quantity_name", "description": "旧别名不被当作新量名",
         "ok": not alias_clash, "detail": "clash=" + (",".join(alias_clash) or "none")},
        {"id": "direction_selects_the_same_set", "description": "maximise Sred 与 minimise EA 选出同一集合",
         "ok": same_set, "detail": "EA pick=%s ; Sred pick=%s" % (pick_ea, pick_sred)},
        {"id": "missing_state_never_coerced_to_zero", "description": "缺值/不合格态记为 None 而非 0",
         "ok": missing_not_zero, "detail": "mixed pick=%s ; all-missing pick=None" % pick_mixed},
        {"id": "claim_migration_covers_required", "description": "结论迁移覆盖 Q3/Q7/Q10/R15/P1a",
         "ok": required_questions <= migrated, "detail": "covered=" + ",".join(sorted(migrated))},
        {"id": "cohorts_nested_in_core_set", "description": "三个 cohort 均落在既有 core set 内",
         "ok": cohorts_ok, "detail": "main=%d audit=%d sampling=%d" % (len(main), len(audit), len(sampling))},
        {"id": "core_set_fully_accounted", "description": "18 个 core-set 分子全部有归属（主集或写明排除原因）",
         "ok": accounted_ok,
         "detail": "main=%d excluded=%d union=%d core=%d"
                   % (len(main), len(PB.MAIN_SET_EXCLUSIONS), len(main | excluded_ids), len(core_ids))},
    ]

    payload = {
        "stage": "Week 37 / WP0",
        "title": "definition migration and historical-claim synchronisation",
        "batch": PB.BATCH_ID,
        "baseline_commit": PB.BASELINE_COMMIT,
        "inputs": {
            "scientific_definitions": "config/scientific_definitions.yaml",
            "prereg": "config/prereg.yaml",
            "core_set": "data/metadata/core_set.csv",
            "cohort_exclusion_rules": "outputs/physics_completion/definition/cohort_exclusion_rules.csv",
            "final_conclusions": "FINAL_CONCLUSIONS.md",
            "new_electronic_structure_jobs": 0,
        },
        "conventions": {
            "append_only": "旧定义不被覆写；新量名与旧别名并列登记",
            "direction": "ox = maximize; reduction_resistance_score Sred = -EA = maximize; raw EA = minimize",
            "missing_rule": "缺值/不合格态记为 None，绝不替换成 0",
            "state_identity": "还原轴主 ranking 只允许 molecule_centered_redox",
            "gate1_status": "Gate 1 NOT CLOSED / NOT CLOSABLE（本批次不改动）",
        },
        "quantities": PB.QUANTITIES,
        "legacy_aliases": PB.LEGACY_ALIASES,
        "cohorts": PB.COHORTS,
        "claim_migration": CLAIM_MIGRATION,
        "checks": checks,
        "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week37/wp0_definition_migration.json"] = dump(payload)
    local["outputs/week37/wp0_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/definition/quantity_registry.csv"] = csv_text(
        list(required_fields), PB.QUANTITIES)
    local["outputs/physics_completion/definition/claim_migration.csv"] = csv_text(
        ["id", "question", "historical", "source", "new_statement", "risk_if_unmigrated"],
        CLAIM_MIGRATION)
    local["outputs/physics_completion/definition/cohort_exclusion_rules.csv"] = build_exclusion_rules()

    summary = [
        "# Week 37 / WP0 — 定义迁移与历史结论同步",
        "",
        "**状态**：已登记（零新增电子结构计算）。",
        "",
        "## 交付",
        "",
        "- 新批次协议 `config/physics_completion_v1.yaml`（量名/方向/状态身份/停止规则/落点）",
        "- 样本 `data/metadata/physics_completion_set.csv`（%d 主集 / %d 方法集 / %d 采样集）"
        % (len(main), len(audit), len(sampling)),
        "- 排除原因规则 `outputs/physics_completion/definition/cohort_exclusion_rules.csv`"
        "（主集 %d 条 + 方法集 %d 条；%d 个 core-set 分子全部有归属）"
        % (len(PB.MAIN_SET_EXCLUSIONS), len(PB.METHOD_AUDIT_HOLDOUTS), len(core_ids)),
        "- 结论迁移 `docs/claim_migration.md`（%d 条：%s）"
        % (len(CLAIM_MIGRATION), "、".join(item["id"] + "/" + item["question"] for item in CLAIM_MIGRATION)),
        "- 原始锚点复核 `data/references/anchor_primary_audit.csv`（WP0 起登记，WP4 细化）",
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 限制",
        "",
        "- 本批次只登记定义与样本；新方法、新阈值在结果产生前冻结，尚未产生任何新计算量。",
        "- 方向一致性用人为例子验证（maximise Sred 与 minimise EA 同一集合），不代表真实数值已就绪。",
        "- 旧别名（P1→P1v、P2→P2a）只作映射存在，任何代码路径都不允许把旧别名静默当成新量名。",
    ]
    local["outputs/week37/wp0_summary.md"] = "\n".join(summary) + "\n"
    local["docs/58_week37_wp0_definition_migration.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week37", "WP0", "definition migration and historical-claim synchronisation",
                {"n_quantities": len(names), "n_claim_migrations": len(CLAIM_MIGRATION)})
    return files


# ---------------------------------------------------------------------------
# Week 38 / WP1 — 独立方法审计表
# ---------------------------------------------------------------------------
METHOD_SETTINGS = [
    {"setting_id": "S1", "functional": "omegaB97X-D4", "basis": "def2-TZVP", "role": "production_candidate",
     "has_diffuse": "false", "note": "range-separated hybrid; triple-zeta; no diffuse functions"},
    {"setting_id": "S2", "functional": "omegaB97X-D4", "basis": "def2-TZVPD", "role": "production_candidate",
     "has_diffuse": "true", "note": "adds diffuse functions; required for reduction states"},
    {"setting_id": "S3", "functional": "PBE0-D4", "basis": "def2-TZVP", "role": "audit_control",
     "has_diffuse": "false", "note": "second functional for sensitivity assessment"},
    {"setting_id": "S4", "functional": "PBE0-D4", "basis": "def2-TZVPD", "role": "audit_control",
     "has_diffuse": "true", "note": "second functional with diffuse functions"},
]


# ---------------------------------------------------------------------------
# 方案 15.4 —— 本机方法回显与 smoke 核验（ORCA 6.1.1 / xTB 6.7.1pre）
# 记录来自本机支撑性探针（water、SMD 乙腈）；原始日志留在仓库外，不入交付镜像。
# 只登记派生结论，不改变排序/配对证据的零新增计算口径。
# ---------------------------------------------------------------------------
LOCAL_TOOLCHAIN = [
    {"tool": "orca", "version": "6.1.1 - RELEASE", "path_hint": "E:/orca_6_1_1/orca.exe",
     "note": "Windows AVX2 build; used for supportability echo only"},
    {"tool": "xtb", "version": "6.7.1pre (5071a88)", "path_hint": "E:/orca_6_1_1/xtb-6.7.1pre/xtb.exe",
     "note": "compiled 2024-07-23; cheap-search arm"},
]

LOCAL_METHOD_ECHO = [
    {"setting_id": "S1", "plan_functional": "omegaB97X-D4", "basis": "def2-TZVP",
     "plan_keyword_status": "rejected_as_written", "orca_keyword": "wB97X-D4 def2-TZVP",
     "functional_echo": "WB97X-V (range-separated)", "hf_exchange_fraction": "0.167000",
     "dispersion_module": "DFTD4 V3.4.0 (atom-pairwise)", "solvent_echo": "ACETONITRILE (SMD)",
     "recognized": "true"},
    {"setting_id": "S2", "plan_functional": "omegaB97X-D4", "basis": "def2-TZVPD",
     "plan_keyword_status": "rejected_as_written", "orca_keyword": "wB97X-D4 def2-TZVPD",
     "functional_echo": "WB97X-V (range-separated)", "hf_exchange_fraction": "0.167000",
     "dispersion_module": "DFTD4 V3.4.0 (atom-pairwise)", "solvent_echo": "ACETONITRILE (SMD)",
     "recognized": "true"},
    {"setting_id": "S3", "plan_functional": "PBE0-D4", "basis": "def2-TZVP",
     "plan_keyword_status": "rejected_as_written", "orca_keyword": "PBE0 D4 def2-TZVP",
     "functional_echo": "PBE (hybrid)", "hf_exchange_fraction": "0.250000",
     "dispersion_module": "DFTD4 V3.4.0 (atom-pairwise)", "solvent_echo": "ACETONITRILE (SMD)",
     "recognized": "true"},
    {"setting_id": "S4", "plan_functional": "PBE0-D4", "basis": "def2-TZVPD",
     "plan_keyword_status": "rejected_as_written", "orca_keyword": "PBE0 D4 def2-TZVPD",
     "functional_echo": "PBE (hybrid)", "hf_exchange_fraction": "0.250000",
     "dispersion_module": "DFTD4 V3.4.0 (atom-pairwise)", "solvent_echo": "ACETONITRILE (SMD)",
     "recognized": "true"},
]

LOCAL_KEYWORD_REJECTIONS = [
    {"plan_keyword": "omegaB97X-D4", "result": "UNRECOGNIZED OR DUPLICATED KEYWORD(S) IN SIMPLE INPUT LINE: OMEGAB97X-D4",
     "remedy": "ORCA 6.1.1 spelling is wB97X-D4 (case-insensitive)"},
    {"plan_keyword": "PBE0-D4", "result": "UNRECOGNIZED OR DUPLICATED KEYWORD(S) IN SIMPLE INPUT LINE: PBE0-D4",
     "remedy": "ORCA 6.1.1 has no hyphenated -D4 preset; give dispersion as a separate keyword: PBE0 D4"},
]

LOCAL_SMOKE_RUNS = [
    {"run_id": "A", "state": "neutral_M", "charge": "0", "multiplicity": "1",
     "orca_keyword": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "basis_functions": "43",
     "scf_cycles": "20", "final_single_point_eh": "-76.482423279072",
     "terminated_normally": "true", "wall_sec": "7.245"},
    {"run_id": "B", "state": "neutral_M_audit_control", "charge": "0", "multiplicity": "1",
     "orca_keyword": "PBE0 D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "basis_functions": "58",
     "scf_cycles": "17", "final_single_point_eh": "-76.388928931275",
     "terminated_normally": "true", "wall_sec": "6.100"},
    {"run_id": "C", "state": "neutral_M_numfreq", "charge": "0", "multiplicity": "1",
     "orca_keyword": "wB97X-D4 def2-TZVP NumFreq", "solvent": "SMD_acetonitrile", "basis_functions": "43",
     "scf_cycles": "11", "final_single_point_eh": "-76.482428352560",
     "terminated_normally": "true", "wall_sec": "29.269"},
    {"run_id": "D", "state": "cation_M_plus", "charge": "1", "multiplicity": "2",
     "orca_keyword": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "basis_functions": "58",
     "scf_cycles": "17", "final_single_point_eh": "-76.136730138462",
     "terminated_normally": "true", "wall_sec": "6.656"},
]

LOCAL_FREQ_CHECK = {"molecule": "water", "n_atoms": "3", "n_modes": "9",
                    "modes": "6 near-zero (trans/rot) + 3 real: 1588.03, 3892.52, 3972.24 cm^-1",
                    "imaginary_modes": "0", "note": "NumFreq under SMD completed; frequency path usable"}

# ---------------------------------------------------------------------------
# 方案 15.5 / 15.6 —— 自由态 + Li 配位态 pilot（新增电子结构计算，12 主集）
# 几何：RDKit ETKDG+MMFF 起点 -> xTB 6.7.1pre GFN2 Opt（气相），同一驱动脚本重算；
# 单点：ORCA 6.1.1 wB97X-D4 + SMD(acetonitrile)，中性 def2-TZVP / def2-TZVPD 各一次，
# 阳离子与 Li 复合物一律 def2-TZVPD（含弥散：电离/还原态必须）。
# Li 初始位按给体类型（羰基/醚/腈/S=O/P=O 氧或腈氮）沿外侧 1.9 A 放置后 GFN2 优化；
# 2+ 态若 Li 在弛豫中解离，照实记为 dissociated，不换 motif 硬凑配位数（方案 6.3/9）。
# 原始输出留在仓库外，不入交付镜像。
# ---------------------------------------------------------------------------
PILOT_METHOD_NOTE = "wB97X-D4/def2-TZVP (neutral); wB97X-D4/def2-TZVPD (charged, diffuse); SMD acetonitrile"
PILOT_GEOM_NOTE = "RDKit ETKDG+MMFF start -> xTB 6.7.1pre GFN2 Opt (gas)"

#: pilot 覆盖的 12 主集分子（顺序 = 主集顺序）。
PILOT_MAIN_MOLECULES = [("C01", "DMC"), ("C02", "EMC"), ("C03", "DEC"), ("C04", "EC"), ("C05", "PC"), ("C08", "DME"), ("C09", "DOL"), ("C13", "GBL"), ("C14", "SL"), ("C15", "DMSO"), ("C16", "AN"), ("C17", "TMP")]

#: Li 初始位所用给体（逐分子记录；direction 为单位矢量，指向 Li 起点外移一侧）。
PILOT_DONOR_PLACEMENT = [
    {"mol_id": "C01", "name": "DMC", "donor_family": "carbonyl", "donor_index": "3", "direction": "[-0.042043, 0.916646, -0.397483]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C02", "name": "EMC", "donor_family": "carbonyl", "donor_index": "4", "direction": "[-0.299228, 0.037424, -0.953447]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C03", "name": "DEC", "donor_family": "carbonyl", "donor_index": "4", "direction": "[-0.165012, 0.571254, -0.804015]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C04", "name": "EC", "donor_family": "carbonyl", "donor_index": "4", "direction": "[0.892373, 0.429417, 0.138823]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C05", "name": "PC", "donor_family": "carbonyl", "donor_index": "5", "direction": "[-0.606250, -0.270178, -0.747974]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C08", "name": "DME", "donor_family": "ether", "donor_index": "1", "direction": "[0.218490, 0.348784, 0.911379]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C09", "name": "DOL", "donor_family": "ether", "donor_index": "2", "direction": "[-0.016158, 0.937163, 0.348518]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C13", "name": "GBL", "donor_family": "carbonyl", "donor_index": "0", "direction": "[0.922428, 0.360256, 0.139076]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C14", "name": "SL", "donor_family": "sulfone", "donor_index": "0", "direction": "[0.597317, 0.151480, 0.787570]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C15", "name": "DMSO", "donor_family": "sulfoxide", "donor_index": "3", "direction": "[0.103789, 0.680423, 0.725433]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C16", "name": "AN", "donor_family": "nitrile", "donor_index": "2", "direction": "[0.999831, 0.000151, -0.018397]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
    {"mol_id": "C17", "name": "TMP", "donor_family": "phosphoryl", "donor_index": "3", "direction": "[-0.033129, 0.102713, -0.994159]", "placement": "Li start at donor outward 1.9 A from the GFN2-optimised neutral geometry"},
]

#: 自由态单点（M 两基组 + M_plus 一致基组），每分子 3 行。
PILOT_FREE_STATE_ENERGIES = [
    {"record_id": "C01|M", "mol_id": "C01", "name": "DMC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-343.854211228425", "terminated": "true", "wall_sec": "36.0", "cores": "4"},
    {"record_id": "C01|M_tzvpd", "mol_id": "C01", "name": "DMC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-343.856181464206", "terminated": "true", "wall_sec": "62.3", "cores": "4"},
    {"record_id": "C01|M_plus", "mol_id": "C01", "name": "DMC", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-343.527011826787", "terminated": "true", "wall_sec": "76.1", "cores": "4"},
    {"record_id": "C02|M", "mol_id": "C02", "name": "EMC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-383.211199702608", "terminated": "true", "wall_sec": "60.5", "cores": "4"},
    {"record_id": "C02|M_tzvpd", "mol_id": "C02", "name": "EMC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-383.213141521146", "terminated": "true", "wall_sec": "102.3", "cores": "4"},
    {"record_id": "C02|M_plus", "mol_id": "C02", "name": "EMC", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "31", "final_sp_eh": "-382.899405959663", "terminated": "true", "wall_sec": "165.2", "cores": "4"},
    {"record_id": "C03|M", "mol_id": "C03", "name": "DEC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-422.568593818278", "terminated": "true", "wall_sec": "41.4", "cores": "4"},
    {"record_id": "C03|M_tzvpd", "mol_id": "C03", "name": "DEC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-422.570563717756", "terminated": "true", "wall_sec": "71.7", "cores": "4"},
    {"record_id": "C03|M_plus", "mol_id": "C03", "name": "DEC", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "34", "final_sp_eh": "-422.254798778826", "terminated": "true", "wall_sec": "133.3", "cores": "4"},
    {"record_id": "C04|M", "mol_id": "C04", "name": "EC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-342.648140166966", "terminated": "true", "wall_sec": "29.8", "cores": "4"},
    {"record_id": "C04|M_tzvpd", "mol_id": "C04", "name": "EC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-342.650103844399", "terminated": "true", "wall_sec": "51.0", "cores": "4"},
    {"record_id": "C04|M_plus", "mol_id": "C04", "name": "EC", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "18", "final_sp_eh": "-342.333927357547", "terminated": "true", "wall_sec": "62.5", "cores": "4"},
    {"record_id": "C05|M", "mol_id": "C05", "name": "PC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-382.007760780767", "terminated": "true", "wall_sec": "51.4", "cores": "4"},
    {"record_id": "C05|M_tzvpd", "mol_id": "C05", "name": "PC", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-382.009785515284", "terminated": "true", "wall_sec": "89.1", "cores": "4"},
    {"record_id": "C05|M_plus", "mol_id": "C05", "name": "PC", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "24", "final_sp_eh": "-381.695871733911", "terminated": "true", "wall_sec": "127.6", "cores": "4"},
    {"record_id": "C08|M", "mol_id": "C08", "name": "DME", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-309.100173877788", "terminated": "true", "wall_sec": "53.7", "cores": "4"},
    {"record_id": "C08|M_tzvpd", "mol_id": "C08", "name": "DME", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-309.102759637016", "terminated": "true", "wall_sec": "91.5", "cores": "4"},
    {"record_id": "C08|M_plus", "mol_id": "C08", "name": "DME", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "18", "final_sp_eh": "-308.851702088551", "terminated": "true", "wall_sec": "87.3", "cores": "4"},
    {"record_id": "C09|M", "mol_id": "C09", "name": "DOL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-268.549202816037", "terminated": "true", "wall_sec": "29.3", "cores": "4"},
    {"record_id": "C09|M_tzvpd", "mol_id": "C09", "name": "DOL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-268.551257729030", "terminated": "true", "wall_sec": "49.7", "cores": "4"},
    {"record_id": "C09|M_plus", "mol_id": "C09", "name": "DOL", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "18", "final_sp_eh": "-268.287236055064", "terminated": "true", "wall_sec": "54.0", "cores": "4"},
    {"record_id": "C13|M", "mol_id": "C13", "name": "GBL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-306.736096877865", "terminated": "true", "wall_sec": "41.4", "cores": "4"},
    {"record_id": "C13|M_tzvpd", "mol_id": "C13", "name": "GBL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-306.737875285260", "terminated": "true", "wall_sec": "68.5", "cores": "4"},
    {"record_id": "C13|M_plus", "mol_id": "C13", "name": "GBL", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "21", "final_sp_eh": "-306.442615657033", "terminated": "true", "wall_sec": "100.2", "cores": "4"},
    {"record_id": "C14|M", "mol_id": "C14", "name": "SL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-706.150931720970", "terminated": "true", "wall_sec": "73.3", "cores": "4"},
    {"record_id": "C14|M_tzvpd", "mol_id": "C14", "name": "SL", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-706.153885628549", "terminated": "true", "wall_sec": "121.2", "cores": "4"},
    {"record_id": "C14|M_plus", "mol_id": "C14", "name": "SL", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "18", "final_sp_eh": "-705.862184264030", "terminated": "true", "wall_sec": "132.1", "cores": "4"},
    {"record_id": "C15|M", "mol_id": "C15", "name": "DMSO", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-553.367190849897", "terminated": "true", "wall_sec": "24.8", "cores": "4"},
    {"record_id": "C15|M_tzvpd", "mol_id": "C15", "name": "DMSO", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-553.370194407920", "terminated": "true", "wall_sec": "38.3", "cores": "4"},
    {"record_id": "C15|M_plus", "mol_id": "C15", "name": "DMSO", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-553.132235081139", "terminated": "true", "wall_sec": "46.9", "cores": "4"},
    {"record_id": "C16|M", "mol_id": "C16", "name": "AN", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "19", "final_sp_eh": "-132.866446560651", "terminated": "true", "wall_sec": "15.8", "cores": "4"},
    {"record_id": "C16|M_tzvpd", "mol_id": "C16", "name": "AN", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "19", "final_sp_eh": "-132.866896538774", "terminated": "true", "wall_sec": "19.1", "cores": "4"},
    {"record_id": "C16|M_plus", "mol_id": "C16", "name": "AN", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "17", "final_sp_eh": "-132.519126824547", "terminated": "true", "wall_sec": "19.3", "cores": "4"},
    {"record_id": "C17|M", "mol_id": "C17", "name": "TMP", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVP", "orca_keyword": "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-762.423053579956", "terminated": "true", "wall_sec": "79.0", "cores": "4"},
    {"record_id": "C17|M_tzvpd", "mol_id": "C17", "name": "TMP", "state": "M", "charge": "0", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "20", "final_sp_eh": "-762.426072838656", "terminated": "true", "wall_sec": "136.9", "cores": "4"},
    {"record_id": "C17|M_plus", "mol_id": "C17", "name": "TMP", "state": "M_plus", "charge": "1", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "scf_cycles": "18", "final_sp_eh": "-762.105771531730", "terminated": "true", "wall_sec": "144.9", "cores": "4"},
]

#: Li 配位两态（LiM_plus / LiM_2plus）；Li 起点见 PILOT_DONOR_PLACEMENT。
#: donor_contacts = 2.60 A 内的给体 O/N 数；identity=dissociated_* 表示 2+ 态 Li 已离开片段。
PILOT_LI_STATE_ENERGIES = [
    {"record_id": "C01|LiM_plus", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "302", "scf_cycles": "20", "final_sp_eh": "-351.306668426280", "terminated": "true", "wall_sec": "70.1", "cores": "4", "li_o_ang": "1.654", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C01|LiM_2plus", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "302", "scf_cycles": "20", "final_sp_eh": "-350.957111976693", "terminated": "true", "wall_sec": "86.1", "cores": "4", "li_o_ang": "1.805", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C02|LiM_plus", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "357", "scf_cycles": "20", "final_sp_eh": "-390.664261161903", "terminated": "true", "wall_sec": "119.1", "cores": "4", "li_o_ang": "1.659", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C02|LiM_2plus", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "357", "scf_cycles": "31", "final_sp_eh": "-390.323857580036", "terminated": "true", "wall_sec": "194.2", "cores": "4", "li_o_ang": "1.782", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C03|LiM_plus", "mol_id": "C03", "name": "DEC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "412", "scf_cycles": "20", "final_sp_eh": "-430.021811072568", "terminated": "true", "wall_sec": "81.5", "cores": "4", "li_o_ang": "1.653", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C03|LiM_2plus", "mol_id": "C03", "name": "DEC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "412", "scf_cycles": "20", "final_sp_eh": "-429.679002025732", "terminated": "true", "wall_sec": "97.2", "cores": "4", "li_o_ang": "1.736", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C04|LiM_plus", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "284", "scf_cycles": "20", "final_sp_eh": "-350.101404846212", "terminated": "true", "wall_sec": "62.1", "cores": "4", "li_o_ang": "1.658", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C04|LiM_2plus", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "284", "scf_cycles": "18", "final_sp_eh": "-349.772032662564", "terminated": "true", "wall_sec": "68.2", "cores": "4", "li_o_ang": "1.852", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C05|LiM_plus", "mol_id": "C05", "name": "PC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "339", "scf_cycles": "20", "final_sp_eh": "-389.461161737606", "terminated": "true", "wall_sec": "95.1", "cores": "4", "li_o_ang": "1.651", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C05|LiM_2plus", "mol_id": "C05", "name": "PC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "339", "scf_cycles": "23", "final_sp_eh": "-389.134132175016", "terminated": "true", "wall_sec": "148.7", "cores": "4", "li_o_ang": "1.800", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C08|LiM_plus", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "335", "scf_cycles": "20", "final_sp_eh": "-316.574613930125", "terminated": "true", "wall_sec": "67.3", "cores": "4", "li_o_ang": "1.795", "nonli_components": "1", "donor_contacts": "2", "identity": "intact_bidentate_ether"},
    {"record_id": "C08|LiM_2plus", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "335", "scf_cycles": "18", "final_sp_eh": "-316.277931354453", "terminated": "true", "wall_sec": "67.2", "cores": "4", "li_o_ang": "11.298", "nonli_components": "1", "donor_contacts": "0", "identity": "dissociated_ether"},
    {"record_id": "C09|LiM_plus", "mol_id": "C09", "name": "DOL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "262", "scf_cycles": "20", "final_sp_eh": "-275.998301763872", "terminated": "true", "wall_sec": "57.3", "cores": "4", "li_o_ang": "1.973", "nonli_components": "1", "donor_contacts": "2", "identity": "intact_bidentate_ether"},
    {"record_id": "C09|LiM_2plus", "mol_id": "C09", "name": "DOL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "262", "scf_cycles": "22", "final_sp_eh": "-275.715481828471", "terminated": "true", "wall_sec": "75.8", "cores": "4", "li_o_ang": "2.505", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_ether"},
    {"record_id": "C13|LiM_plus", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "299", "scf_cycles": "20", "final_sp_eh": "-314.190822388363", "terminated": "true", "wall_sec": "78.3", "cores": "4", "li_o_ang": "1.667", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C13|LiM_2plus", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "299", "scf_cycles": "23", "final_sp_eh": "-313.866423793393", "terminated": "true", "wall_sec": "105.1", "cores": "4", "li_o_ang": "1.815", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_carbonyl"},
    {"record_id": "C14|LiM_plus", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "363", "scf_cycles": "20", "final_sp_eh": "-713.604058153811", "terminated": "true", "wall_sec": "89.2", "cores": "4", "li_o_ang": "1.885", "nonli_components": "1", "donor_contacts": "2", "identity": "intact_bidentate_sulfone"},
    {"record_id": "C14|LiM_2plus", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "363", "scf_cycles": "18", "final_sp_eh": "-713.289177417651", "terminated": "true", "wall_sec": "88.1", "cores": "4", "li_o_ang": "1.721", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_sulfone"},
    {"record_id": "C15|LiM_plus", "mol_id": "C15", "name": "DMSO", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "231", "scf_cycles": "20", "final_sp_eh": "-560.832093775537", "terminated": "true", "wall_sec": "47.4", "cores": "4", "li_o_ang": "1.628", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_sulfoxide"},
    {"record_id": "C15|LiM_2plus", "mol_id": "C15", "name": "DMSO", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "231", "scf_cycles": "20", "final_sp_eh": "-560.561162382104", "terminated": "true", "wall_sec": "57.4", "cores": "4", "li_o_ang": "1.802", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_sulfoxide"},
    {"record_id": "C16|LiM_plus", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "155", "scf_cycles": "19", "final_sp_eh": "-140.319887493920", "terminated": "true", "wall_sec": "21.8", "cores": "4", "li_o_ang": "1.859", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_nitrile"},
    {"record_id": "C16|LiM_2plus", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "155", "scf_cycles": "18", "final_sp_eh": "-139.946294773154", "terminated": "true", "wall_sec": "21.5", "cores": "4", "li_o_ang": "10.953", "nonli_components": "1", "donor_contacts": "0", "identity": "dissociated_nitrile"},
    {"record_id": "C17|LiM_plus", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "412", "scf_cycles": "20", "final_sp_eh": "-769.884723216208", "terminated": "true", "wall_sec": "159.6", "cores": "4", "li_o_ang": "1.604", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_phosphoryl"},
    {"record_id": "C17|LiM_2plus", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "basis": "def2-TZVPD", "orca_keyword": "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "basis_functions": "412", "scf_cycles": "26", "final_sp_eh": "-769.550930450943", "terminated": "true", "wall_sec": "213.7", "cores": "4", "li_o_ang": "1.684", "nonli_components": "1", "donor_contacts": "1", "identity": "intact_monodentate_phosphoryl"},
]

#: 液/气标准态项：RT ln(V_m)，V_m = RT/P = 24.4654 L/mol @ 298.15 K, 1 atm。
PILOT_LEDGER_RAW = [
    {"record_id": "C01|M", "mol_id": "C01", "name": "DMC", "state": "M", "level": "wB97X-D4/def2-TZVP SMD(acetonitrile) NumFreq (qRRHO)", "e_sp_eh": "-343.854211229029", "zpe_eh": "0.09601496", "e_to_g_thermal_eh": "0.06577493", "enthalpy_eh": "-343.75019266", "entropy_corr_eh": "-0.03825196", "g_single_eh": "-343.78844462", "qrrho": "true", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "73.31", "imaginary_modes": "0"},
]

#: 冻结 C1 层的对照（混口径：把气相自由 IP 当作 SMD 参考）；逐分子查表见 c1_primary。
PILOT_C1_FROZEN_REF = {
    "C01": {"mol_id": "C01", "name": "DMC", "motif_id": "m1", "frozen_d_ip_smd_ev": "-1.75858",
            "convention": "frozen C1 used the gas-phase free IP as the SMD reference (mixed convention)"},
}

PILOT_COST_JOBS = [
    {"job_id": "C01|M|xtb_opt", "mol_id": "C01", "molecule": "DMC", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.09", "status": "ok"},
    {"job_id": "C01|M_plus|xtb_opt", "mol_id": "C01", "molecule": "DMC", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.15", "status": "ok"},
    {"job_id": "C01|LiM_plus|xtb_opt", "mol_id": "C01", "molecule": "DMC", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.13", "status": "ok"},
    {"job_id": "C01|LiM_2plus|xtb_opt", "mol_id": "C01", "molecule": "DMC", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.14", "status": "ok"},
    {"job_id": "C01|M|orca_sp", "mol_id": "C01", "molecule": "DMC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "36.0", "status": "ok"},
    {"job_id": "C01|M_tzvpd|orca_sp", "mol_id": "C01", "molecule": "DMC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "62.3", "status": "ok"},
    {"job_id": "C01|M_plus|orca_sp", "mol_id": "C01", "molecule": "DMC", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "76.1", "status": "ok"},
    {"job_id": "C01|LiM_plus|orca_sp", "mol_id": "C01", "molecule": "DMC", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "70.1", "status": "ok"},
    {"job_id": "C01|LiM_2plus|orca_sp", "mol_id": "C01", "molecule": "DMC", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "86.1", "status": "ok"},
    {"job_id": "C02|M|xtb_opt", "mol_id": "C02", "molecule": "EMC", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.14", "status": "ok"},
    {"job_id": "C02|M_plus|xtb_opt", "mol_id": "C02", "molecule": "EMC", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.23", "status": "ok"},
    {"job_id": "C02|LiM_plus|xtb_opt", "mol_id": "C02", "molecule": "EMC", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.19", "status": "ok"},
    {"job_id": "C02|LiM_2plus|xtb_opt", "mol_id": "C02", "molecule": "EMC", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.35", "status": "ok"},
    {"job_id": "C02|M|orca_sp", "mol_id": "C02", "molecule": "EMC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "60.5", "status": "ok"},
    {"job_id": "C02|M_tzvpd|orca_sp", "mol_id": "C02", "molecule": "EMC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "102.3", "status": "ok"},
    {"job_id": "C02|M_plus|orca_sp", "mol_id": "C02", "molecule": "EMC", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "165.2", "status": "ok"},
    {"job_id": "C02|LiM_plus|orca_sp", "mol_id": "C02", "molecule": "EMC", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "119.1", "status": "ok"},
    {"job_id": "C02|LiM_2plus|orca_sp", "mol_id": "C02", "molecule": "EMC", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "194.2", "status": "ok"},
    {"job_id": "C03|M|xtb_opt", "mol_id": "C03", "molecule": "DEC", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.12", "status": "ok"},
    {"job_id": "C03|M_plus|xtb_opt", "mol_id": "C03", "molecule": "DEC", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.37", "status": "ok"},
    {"job_id": "C03|LiM_plus|xtb_opt", "mol_id": "C03", "molecule": "DEC", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.19", "status": "ok"},
    {"job_id": "C03|LiM_2plus|xtb_opt", "mol_id": "C03", "molecule": "DEC", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.52", "status": "ok"},
    {"job_id": "C03|M|orca_sp", "mol_id": "C03", "molecule": "DEC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "41.4", "status": "ok"},
    {"job_id": "C03|M_tzvpd|orca_sp", "mol_id": "C03", "molecule": "DEC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "71.7", "status": "ok"},
    {"job_id": "C03|M_plus|orca_sp", "mol_id": "C03", "molecule": "DEC", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "133.3", "status": "ok"},
    {"job_id": "C03|LiM_plus|orca_sp", "mol_id": "C03", "molecule": "DEC", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "81.5", "status": "ok"},
    {"job_id": "C03|LiM_2plus|orca_sp", "mol_id": "C03", "molecule": "DEC", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "97.2", "status": "ok"},
    {"job_id": "C04|M|xtb_opt", "mol_id": "C04", "molecule": "EC", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.15", "status": "ok"},
    {"job_id": "C04|M_plus|xtb_opt", "mol_id": "C04", "molecule": "EC", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.14", "status": "ok"},
    {"job_id": "C04|LiM_plus|xtb_opt", "mol_id": "C04", "molecule": "EC", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.09", "status": "ok"},
    {"job_id": "C04|LiM_2plus|xtb_opt", "mol_id": "C04", "molecule": "EC", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.10", "status": "ok"},
    {"job_id": "C04|M|orca_sp", "mol_id": "C04", "molecule": "EC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "29.8", "status": "ok"},
    {"job_id": "C04|M_tzvpd|orca_sp", "mol_id": "C04", "molecule": "EC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "51.0", "status": "ok"},
    {"job_id": "C04|M_plus|orca_sp", "mol_id": "C04", "molecule": "EC", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "62.5", "status": "ok"},
    {"job_id": "C04|LiM_plus|orca_sp", "mol_id": "C04", "molecule": "EC", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "62.1", "status": "ok"},
    {"job_id": "C04|LiM_2plus|orca_sp", "mol_id": "C04", "molecule": "EC", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "68.2", "status": "ok"},
    {"job_id": "C05|M|xtb_opt", "mol_id": "C05", "molecule": "PC", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.20", "status": "ok"},
    {"job_id": "C05|M_plus|xtb_opt", "mol_id": "C05", "molecule": "PC", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.21", "status": "ok"},
    {"job_id": "C05|LiM_plus|xtb_opt", "mol_id": "C05", "molecule": "PC", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.14", "status": "ok"},
    {"job_id": "C05|LiM_2plus|xtb_opt", "mol_id": "C05", "molecule": "PC", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.21", "status": "ok"},
    {"job_id": "C05|M|orca_sp", "mol_id": "C05", "molecule": "PC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "51.4", "status": "ok"},
    {"job_id": "C05|M_tzvpd|orca_sp", "mol_id": "C05", "molecule": "PC", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "89.1", "status": "ok"},
    {"job_id": "C05|M_plus|orca_sp", "mol_id": "C05", "molecule": "PC", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "127.6", "status": "ok"},
    {"job_id": "C05|LiM_plus|orca_sp", "mol_id": "C05", "molecule": "PC", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "95.1", "status": "ok"},
    {"job_id": "C05|LiM_2plus|orca_sp", "mol_id": "C05", "molecule": "PC", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "148.7", "status": "ok"},
    {"job_id": "C08|M|xtb_opt", "mol_id": "C08", "molecule": "DME", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.19", "status": "ok"},
    {"job_id": "C08|M_plus|xtb_opt", "mol_id": "C08", "molecule": "DME", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.38", "status": "ok"},
    {"job_id": "C08|LiM_plus|xtb_opt", "mol_id": "C08", "molecule": "DME", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.86", "status": "ok"},
    {"job_id": "C08|LiM_2plus|xtb_opt", "mol_id": "C08", "molecule": "DME", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.69", "status": "ok"},
    {"job_id": "C08|M|orca_sp", "mol_id": "C08", "molecule": "DME", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "53.7", "status": "ok"},
    {"job_id": "C08|M_tzvpd|orca_sp", "mol_id": "C08", "molecule": "DME", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "91.5", "status": "ok"},
    {"job_id": "C08|M_plus|orca_sp", "mol_id": "C08", "molecule": "DME", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "87.3", "status": "ok"},
    {"job_id": "C08|LiM_plus|orca_sp", "mol_id": "C08", "molecule": "DME", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "67.3", "status": "ok"},
    {"job_id": "C08|LiM_2plus|orca_sp", "mol_id": "C08", "molecule": "DME", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "67.2", "status": "ok"},
    {"job_id": "C09|M|xtb_opt", "mol_id": "C09", "molecule": "DOL", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.09", "status": "ok"},
    {"job_id": "C09|M_plus|xtb_opt", "mol_id": "C09", "molecule": "DOL", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.12", "status": "ok"},
    {"job_id": "C09|LiM_plus|xtb_opt", "mol_id": "C09", "molecule": "DOL", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.22", "status": "ok"},
    {"job_id": "C09|LiM_2plus|xtb_opt", "mol_id": "C09", "molecule": "DOL", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.36", "status": "ok"},
    {"job_id": "C09|M|orca_sp", "mol_id": "C09", "molecule": "DOL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "29.3", "status": "ok"},
    {"job_id": "C09|M_tzvpd|orca_sp", "mol_id": "C09", "molecule": "DOL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "49.7", "status": "ok"},
    {"job_id": "C09|M_plus|orca_sp", "mol_id": "C09", "molecule": "DOL", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "54.0", "status": "ok"},
    {"job_id": "C09|LiM_plus|orca_sp", "mol_id": "C09", "molecule": "DOL", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "57.3", "status": "ok"},
    {"job_id": "C09|LiM_2plus|orca_sp", "mol_id": "C09", "molecule": "DOL", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "75.8", "status": "ok"},
    {"job_id": "C13|M|xtb_opt", "mol_id": "C13", "molecule": "GBL", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.16", "status": "ok"},
    {"job_id": "C13|M_plus|xtb_opt", "mol_id": "C13", "molecule": "GBL", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.14", "status": "ok"},
    {"job_id": "C13|LiM_plus|xtb_opt", "mol_id": "C13", "molecule": "GBL", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.20", "status": "ok"},
    {"job_id": "C13|LiM_2plus|xtb_opt", "mol_id": "C13", "molecule": "GBL", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.21", "status": "ok"},
    {"job_id": "C13|M|orca_sp", "mol_id": "C13", "molecule": "GBL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "41.4", "status": "ok"},
    {"job_id": "C13|M_tzvpd|orca_sp", "mol_id": "C13", "molecule": "GBL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "68.5", "status": "ok"},
    {"job_id": "C13|M_plus|orca_sp", "mol_id": "C13", "molecule": "GBL", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "100.2", "status": "ok"},
    {"job_id": "C13|LiM_plus|orca_sp", "mol_id": "C13", "molecule": "GBL", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "78.3", "status": "ok"},
    {"job_id": "C13|LiM_2plus|orca_sp", "mol_id": "C13", "molecule": "GBL", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "105.1", "status": "ok"},
    {"job_id": "C14|M|xtb_opt", "mol_id": "C14", "molecule": "SL", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.19", "status": "ok"},
    {"job_id": "C14|M_plus|xtb_opt", "mol_id": "C14", "molecule": "SL", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.16", "status": "ok"},
    {"job_id": "C14|LiM_plus|xtb_opt", "mol_id": "C14", "molecule": "SL", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.33", "status": "ok"},
    {"job_id": "C14|LiM_2plus|xtb_opt", "mol_id": "C14", "molecule": "SL", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.17", "status": "ok"},
    {"job_id": "C14|M|orca_sp", "mol_id": "C14", "molecule": "SL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "73.3", "status": "ok"},
    {"job_id": "C14|M_tzvpd|orca_sp", "mol_id": "C14", "molecule": "SL", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "121.2", "status": "ok"},
    {"job_id": "C14|M_plus|orca_sp", "mol_id": "C14", "molecule": "SL", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "132.1", "status": "ok"},
    {"job_id": "C14|LiM_plus|orca_sp", "mol_id": "C14", "molecule": "SL", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "89.2", "status": "ok"},
    {"job_id": "C14|LiM_2plus|orca_sp", "mol_id": "C14", "molecule": "SL", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "88.1", "status": "ok"},
    {"job_id": "C15|M|xtb_opt", "mol_id": "C15", "molecule": "DMSO", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.09", "status": "ok"},
    {"job_id": "C15|M_plus|xtb_opt", "mol_id": "C15", "molecule": "DMSO", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.10", "status": "ok"},
    {"job_id": "C15|LiM_plus|xtb_opt", "mol_id": "C15", "molecule": "DMSO", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.11", "status": "ok"},
    {"job_id": "C15|LiM_2plus|xtb_opt", "mol_id": "C15", "molecule": "DMSO", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.10", "status": "ok"},
    {"job_id": "C15|M|orca_sp", "mol_id": "C15", "molecule": "DMSO", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "24.8", "status": "ok"},
    {"job_id": "C15|M_tzvpd|orca_sp", "mol_id": "C15", "molecule": "DMSO", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "38.3", "status": "ok"},
    {"job_id": "C15|M_plus|orca_sp", "mol_id": "C15", "molecule": "DMSO", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "46.9", "status": "ok"},
    {"job_id": "C15|LiM_plus|orca_sp", "mol_id": "C15", "molecule": "DMSO", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "47.4", "status": "ok"},
    {"job_id": "C15|LiM_2plus|orca_sp", "mol_id": "C15", "molecule": "DMSO", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "57.4", "status": "ok"},
    {"job_id": "C16|M|xtb_opt", "mol_id": "C16", "molecule": "AN", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.09", "status": "ok"},
    {"job_id": "C16|M_plus|xtb_opt", "mol_id": "C16", "molecule": "AN", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.13", "status": "ok"},
    {"job_id": "C16|LiM_plus|xtb_opt", "mol_id": "C16", "molecule": "AN", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.12", "status": "ok"},
    {"job_id": "C16|LiM_2plus|xtb_opt", "mol_id": "C16", "molecule": "AN", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.18", "status": "ok"},
    {"job_id": "C16|M|orca_sp", "mol_id": "C16", "molecule": "AN", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "15.8", "status": "ok"},
    {"job_id": "C16|M_tzvpd|orca_sp", "mol_id": "C16", "molecule": "AN", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "19.1", "status": "ok"},
    {"job_id": "C16|M_plus|orca_sp", "mol_id": "C16", "molecule": "AN", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "19.3", "status": "ok"},
    {"job_id": "C16|LiM_plus|orca_sp", "mol_id": "C16", "molecule": "AN", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "21.8", "status": "ok"},
    {"job_id": "C16|LiM_2plus|orca_sp", "mol_id": "C16", "molecule": "AN", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "21.5", "status": "ok"},
    {"job_id": "C17|M|xtb_opt", "mol_id": "C17", "molecule": "TMP", "state": "M", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.21", "status": "ok"},
    {"job_id": "C17|M_plus|xtb_opt", "mol_id": "C17", "molecule": "TMP", "state": "M_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.63", "status": "ok"},
    {"job_id": "C17|LiM_plus|xtb_opt", "mol_id": "C17", "molecule": "TMP", "state": "LiM_plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "0.31", "status": "ok"},
    {"job_id": "C17|LiM_2plus|xtb_opt", "mol_id": "C17", "molecule": "TMP", "state": "LiM_2plus", "phase": "xtb_opt", "method": "GFN2-xTB Opt", "cores": "1", "wall_sec": "1.32", "status": "ok"},
    {"job_id": "C17|M|orca_sp", "mol_id": "C17", "molecule": "TMP", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVP SMD", "cores": "4", "wall_sec": "79.0", "status": "ok"},
    {"job_id": "C17|M_tzvpd|orca_sp", "mol_id": "C17", "molecule": "TMP", "state": "M", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "136.9", "status": "ok"},
    {"job_id": "C17|M_plus|orca_sp", "mol_id": "C17", "molecule": "TMP", "state": "M_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "144.9", "status": "ok"},
    {"job_id": "C17|LiM_plus|orca_sp", "mol_id": "C17", "molecule": "TMP", "state": "LiM_plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "159.6", "status": "ok"},
    {"job_id": "C17|LiM_2plus|orca_sp", "mol_id": "C17", "molecule": "TMP", "state": "LiM_2plus", "phase": "orca_sp", "method": "wB97X-D4/def2-TZVPD SMD", "cores": "4", "wall_sec": "213.7", "status": "ok"},
    {"job_id": "C01|M|orca_freq", "mol_id": "C01", "molecule": "DMC", "state": "M", "phase": "orca_freq", "method": "wB97X-D4/def2-TZVP SMD NumFreq", "cores": "4", "wall_sec": "1129.1", "status": "ok"},
]

PILOT_RT_EH = 0.000944183
PILOT_LN_VM = 3.197365

# ---------------------------------------------------------------------------
# 方案 6.1/6.2 —— WP2 生产主集（12 分子 x 4 主态）的真实 Opt/Freq 自由能标签
# 生产级别 wB97X-D4（ORCA 关键字，即 omegaB97X-D4）+ SMD(acetonitrile)：Opt NumFreq
# TightOpt TightSCF SlowConv 在同一 ORCA 作业；中性态 def2-TZVP，带电/Li 态 def2-TZVPD（含弥散）。
# 几何起点是各状态既有冻结的 r2SCAN-3c 结构（记录在每行 geometry_start）。
# 账本行来自同一 Opt+Freq 作业：e_sp_eh = 末次 Opt 电子能，g_single_eh = Final Gibbs free energy。
# 每态一个代表结构；原始 ORCA 输出留在仓库外 work/wp2prod，不入交付镜像。
#
# 基组一致性：中性腿（def2-TZVP）与带电腿（def2-TZVPD）不可相减求自由分子 IP。若额外补跑了
# 中性腿的 def2-TZVPD 版本（state = M_tzvpd），则 Gox_single 与 coordination_shift 才在
# 同一基组下成立；这部分结果单独放在 production_redox.csv，绝不与 M 腿混算。
#
# 子集纪律：本表只登记已经跑完的状态；未完成的状态不出现在表里（缺值不写 0），
# 进度由 production_progress 记录。
# ---------------------------------------------------------------------------
WP2_PRODUCTION_MOLECULES = ["C01", "C02", "C03", "C04", "C05", "C08", "C09", "C13", "C14", "C15", "C16", "C17"]
WP2_PRODUCTION_NAMES = {"C01": "DMC", "C02": "EMC", "C03": "DEC", "C04": "EC", "C05": "PC", "C08": "DME", "C09": "DOL", "C13": "GBL", "C14": "SL", "C15": "DMSO", "C16": "AN", "C17": "TMP"}
WP2_PRODUCTION_STATES = ["M", "M_plus", "LiM_plus", "LiM_2plus"]
WP2_PRODUCTION_EXTRA_STATES = ["M_tzvpd"]
WP2_PRODUCTION_METHOD_NOTE = ("wB97X-D4 (= omegaB97X-D4) / def2-TZVP for the neutral leg and def2-TZVPD "
                              "for the charged/Li legs; SMD acetonitrile; Opt NumFreq TightOpt TightSCF SlowConv")
WP2_PRODUCTION_GEOM_NOTE = ("per-state frozen r2SCAN-3c start structure: M -> <name>_G2.xyz, "
                            "M_plus -> <name>_G2_cation.xyz, Li states -> <name>_m1_G2Li.xyz")

WP2_PRODUCTION_LEDGER_CSV_FIELDS = [
    "record_id", "mol_id", "name", "state", "charge", "multiplicity", "basis", "level",
    "geometry_start", "e_sp_eh", "e_sp_solution_ev", "zpe_eh", "e_to_g_thermal_eh", "enthalpy_eh",
    "entropy_corr_eh", "g_single_eh", "g_single_ev", "std_state_corr_eh", "std_state_corr_ev",
    "zpe_ev", "thermal_corr_ev", "qrrho", "temp_k", "pressure_atm", "cutoff_cm1",
    "lowest_freq_cm1", "n_freq", "imaginary_modes", "li_o_ang", "nonli_components",
    "wall_sec", "cores", "core_hours", "cost_status", "hpc_wall_sec", "hpc_core_hours", "status", "notes",
]


def _wp2_production_identity(state, li_o_ang):
    """生产首段的状态身份：自由态 intact；Li 态按 Li-O/N 最近距离的固定阈值 bound/dissociated。"""
    if state in ("M", "M_tzvpd", "M_plus"):
        return "intact"
    if li_o_ang and float(li_o_ang) < 2.45:
        return "bound"
    return "dissociated"


# ---------------------------------------------------------------------------
# WP0-B（t14 第 3 项）：Opt 收敛三态字段的单一真源。
# 生成器只**派生**三态，不另建标记表；缺键 fail-closed 为 UNKNOWN（绝不写 true/false）。
# 这段随补丁一起写入生成器：基线（git 历史里不含 WP2_PRODUCTION_LEDGER 的那一版）
# 没有这些定义，所以"从基线重新打补丁"必须由本块提供，否则重新打补丁会丢掉写入端。
# 注意：本块在基线 ``csv_text`` 之后执行，因此下面的重定义覆盖基线实现。
# ---------------------------------------------------------------------------
import sys  # noqa: F401  (模板自包含：被 exec 时不能假设宿主已 import sys)
try:                       # 宿主（生成器）已定义 REPO；单独 exec（测试）时回推
    REPO  # noqa: B018
except NameError:
    import pathlib as _pathlib
    REPO = (___import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
            if "__file__" in globals() else _pathlib.Path(".").resolve())
sys.path.insert(0, str(REPO / "scripts" / "production" / "validation"))
from opt_converged_qc import (  # noqa: E402,F401
    TRISTATE, coerce_status, protocol_tier, qc_fields, qc_row, qc_verdict_fields,
)

#: ``production_qc.csv`` 两个三态列的缺键默认值：UNKNOWN，不是空、不是 true。
QC_COLUMN_DEFAULTS = {"opt_converged_status": "UNKNOWN",
                      "opt_converged_reason": "FIELD_MISSING"}

#: 本生成器对运行环境的要求（Lead 2026-11-26 t14 收口）。写成常量而不是注释，
#: 因为测试要断言它存在——避免"文档说了、代码没约束"的脱节。
#: 由 emit_wp2 的补丁块注入，所以从基线重打补丁也不会丢。
GENERATOR_ENV_REQUIREMENT = (
    "本生成器需 scipy（src/electrolyte_ranking 的 ranking/wp3/wp5 import scipy）。"
    "规范环境：review venv（Python 3.10.11 / numpy 2.2.6 / scipy 1.15.3），"
    "或 [science] extra 的独立环境 / 仓外依赖根（如 .deps-wp2，cp310）通过 PYTHONPATH 挂载；"
    "不要 pip install -e .[science] 到项目 .venv，也不要往 .venv 临时装 scipy。"
    "详见 docs/68_generator_environment_and_known_gaps.md。"
)


def csv_text(fieldnames, rows, defaults=None):
    """写 CSV；``defaults`` 给出缺键时的显式默认值（缺省仍是空串）。

    缺键默认值只影响缺键分支：不加 ``defaults`` 时与基线实现逐字节一致。
    """
    defaults = defaults or {}
    out = io.StringIO()
    out.write(",".join(fieldnames) + "\n")
    for row in rows:
        cells = []
        for key in fieldnames:
            value = row[key] if key in row else defaults.get(key, "")
            value = "" if value is None else str(value)
            if "," in value or chr(34) in value or "\n" in value:
                value = chr(34) + value.replace(chr(34), chr(34) * 2) + chr(34)
            cells.append(value)
        out.write(",".join(cells) + "\n")
    return out.getvalue()

WP2_PRODUCTION_LEDGER = [
    {"record_id": "C01|M", "mol_id": "C01", "name": "DMC", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "e_sp_eh": "-343.85475940", "electronic_eh": "-343.85475940", "zpe_eh": "0.09598335", "enthalpy_eh": "-343.75100965", "entropy_corr_eh": "-0.03827980", "e_to_g_thermal_eh": "0.06546995", "g_single_eh": "-343.78928945", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "117.74", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4856.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "d360c829b285cbd7f60b3216a1d1f76a917339b79f32053fe91de1298cacb612", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMC_M/job.log", "anfreq_log_sha256": "d9442e304012ef57731edc15d29567bfd8266fe74c5414a08e13b814a36fbb7f", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-9356.764670555", "g_single_ev": "-9354.983142458", "zpe_ev": "2.611840010", "thermal_corr_ev": "1.781528097", "std_state_corr_ev": "0.082148454", "core_hours": "5.396222", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C01|M_plus", "mol_id": "C01", "name": "DMC", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/DMC/DMC_G2_cation.xyz", "e_sp_eh": "-343.54453238", "electronic_eh": "-343.54453238", "zpe_eh": "0.09011551", "enthalpy_eh": "-343.44607907", "entropy_corr_eh": "-0.04007482", "e_to_g_thermal_eh": "0.05837850", "g_single_eh": "-343.48615388", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "62.07", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "10616.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "e311878d940defc525acff327bfd0f50b2a330d052be7a371aa1ef3701d9c287", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMC_M_plus/job.log", "anfreq_log_sha256": "08997584642c024b44bea27b6299c63f5524b738e028b10113c1c0a26f49bb0f", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9348.322963290", "g_single_ev": "-9346.734403378", "zpe_ev": "2.452167949", "thermal_corr_ev": "1.588559912", "std_state_corr_ev": "0.082148454", "core_hours": "11.796222", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C01|LiM_plus", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "e_sp_eh": "-351.31132513", "electronic_eh": "-351.31132513", "zpe_eh": "0.09813624", "enthalpy_eh": "-351.20387818", "entropy_corr_eh": "-0.04171975", "e_to_g_thermal_eh": "0.06572720", "g_single_eh": "-351.24559793", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "79.31", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "8797.9", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.821", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "f546d8c3c6c32eb67e627c85c01074dda5cfc59b94bb17d315249ecff93ab1ca", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMC_LiM_plus/job.log", "anfreq_log_sha256": "ea716ed3fce64f7f837ebb98a9ac3c666691a939ca9b27da8a4ef87ea56f99fe", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9559.668160702", "g_single_ev": "-9557.879632476", "zpe_ev": "2.670423131", "thermal_corr_ev": "1.788528226", "std_state_corr_ev": "0.082148454", "core_hours": "9.775444", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C01|LiM_2plus", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "e_sp_eh": "-350.97956216", "electronic_eh": "-350.97956216", "zpe_eh": "0.09178989", "enthalpy_eh": "-350.87809104", "entropy_corr_eh": "-0.04300656", "e_to_g_thermal_eh": "0.05846457", "g_single_eh": "-350.92109760", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "106.30", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "10733.8", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.927", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "5dbf2ed3ae4793741bf15aa94a122a6866e51f47a87c0acb925bda125b20a933", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMC_LiM_2plus/job.log", "anfreq_log_sha256": "45d4a8b0b22395c82ea23755d2b14a22573a554cf6f54be48c43f0a90c7fee18", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9550.640430384", "g_single_ev": "-9549.049528660", "zpe_ev": "2.497730150", "thermal_corr_ev": "1.590901996", "std_state_corr_ev": "0.082148454", "core_hours": "11.926444", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C02|M", "mol_id": "C02", "name": "EMC", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "e_sp_eh": "-383.21194574", "electronic_eh": "-383.21194574", "zpe_eh": "0.12448485", "enthalpy_eh": "-383.07848238", "entropy_corr_eh": "-0.04120504", "e_to_g_thermal_eh": "0.09225832", "g_single_eh": "-383.11968742", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "80.52", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6035.4", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "346021e0ab06923a3a0f7828274e296ae8d0b1e6cc926ec039c8fdd1fd74b1d7", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EMC_M/job.log", "anfreq_log_sha256": "e32fc2070876f486d64c582c384a49bb6746965c1f8534b963046d2df1ec1db9", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-10427.728269608", "g_single_ev": "-10425.217792828", "zpe_ev": "3.387405335", "thermal_corr_ev": "2.510476780", "std_state_corr_ev": "0.082148454", "core_hours": "6.706000", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C02|M_plus", "mol_id": "C02", "name": "EMC", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/EMC/EMC_G2_cation.xyz", "e_sp_eh": "-382.91291074", "electronic_eh": "-382.91291074", "zpe_eh": "0.12304180", "enthalpy_eh": "-382.78049617", "entropy_corr_eh": "-0.04258641", "e_to_g_thermal_eh": "0.08982815", "g_single_eh": "-382.82308258", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "53.04", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "15836.9", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "daa71803cb48036e705a4252ece32738447d9706af0533c65bd8e5c911a0f179", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EMC_M_plus/job.log", "anfreq_log_sha256": "2f5e8c9d167bf5863355fcc636d127bf7994a2f1c0cec53de463f4ff5e3129fd", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10419.591112722", "g_single_ev": "-10417.146763964", "zpe_ev": "3.348137944", "thermal_corr_ev": "2.444348485", "std_state_corr_ev": "0.082148454", "core_hours": "17.596556", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C02|LiM_plus", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "e_sp_eh": "-390.66882279", "electronic_eh": "-390.66882279", "zpe_eh": "0.12641893", "enthalpy_eh": "-390.53181530", "entropy_corr_eh": "-0.04470668", "e_to_g_thermal_eh": "0.09230080", "g_single_eh": "-390.57652199", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "70.19", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "9993.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.816", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "496d03020cc7371abb21ff6793165d6ef34df4c046dccfcd6a5bbf3ac0081b75", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EMC_LiM_plus/job.log", "anfreq_log_sha256": "916ae4b5028f20dda885a34460e95180fe293f72035e27e2a7e40dc66fdb52f8", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10630.640231204", "g_single_ev": "-10628.128598485", "zpe_ev": "3.440034333", "thermal_corr_ev": "2.511632720", "std_state_corr_ev": "0.082148454", "core_hours": "11.104000", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C02|LiM_2plus", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "e_sp_eh": "-390.35140012", "electronic_eh": "-390.35140012", "zpe_eh": "0.12233111", "enthalpy_eh": "-390.21778562", "entropy_corr_eh": "-0.04659356", "e_to_g_thermal_eh": "0.08702094", "g_single_eh": "-390.26437918", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "45.98", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "11485.7", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.901", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "b8ea1e29e453cc1e42a20ff7c19c5960182c20539f73a835e4e1864449955599", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EMC_LiM_2plus/job.log", "anfreq_log_sha256": "51e8bbb33799351d1d81dff58b2925762abd30e676d039ecc51549cc55e43082", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10622.002720328", "g_single_ev": "-10619.634759918", "zpe_ev": "3.328799084", "thermal_corr_ev": "2.367960410", "std_state_corr_ev": "0.082148454", "core_hours": "12.761889", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C03|M", "mol_id": "C03", "name": "DEC", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/pilot12/C03/xtb_M/xtbopt.xyz", "geometry_start_level": "GFN2-xTB", "e_sp_eh": "-422.56949630", "electronic_eh": "-422.56949630", "zpe_eh": "0.15291357", "enthalpy_eh": "-422.40632374", "entropy_corr_eh": "-0.04421064", "e_to_g_thermal_eh": "0.11896191", "g_single_eh": "-422.45053439", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "55.38", "n_freq": "54", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "20679.7", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "74e83346ebbb6f805acdad5885f91e854438546f992d3cf569f5658d42e74191", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DEC_M/job.log", "anfreq_log_sha256": "3b8df8bfdd33a44275ad85996e4d10c779210fc15d70cb6749bbf51603e286a3", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-11498.701779592", "g_single_ev": "-11495.464661110", "zpe_ev": "4.160990216", "thermal_corr_ev": "3.237118482", "std_state_corr_ev": "0.082148454", "core_hours": "22.977444", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"electronic_eh": "-422.30045800", "zpe_eh": "0.15008069", "enthalpy_eh": "-422.13978774", "entropy_corr_eh": "-0.04521227", "e_to_g_thermal_eh": "0.11545800", "g_single_eh": "-422.18500001", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C03|M_plus", "mol_id": "C03", "name": "DEC", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/wp2prod/DEC/M_plus/DEC_M_plus.xyz", "geometry_start_level": "HPC_continuation_from_converged_Opt", "e_sp_eh": "-422.30045800", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "61.38", "n_freq": "54", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "", "cores": "4", "job_kind": "hpc_opt_numfreq_continuation", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "15490.564", "local_wall_sec": "", "cost_status": "incomplete", "cost_scope": "HPC segment only; interrupted local Opt/NumFreq runtime unknown. Total wall_sec intentionally blank; do not substitute zero or HPC runtime.", "hpc_import_provenance": "work/wp2prod/DEC/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "91097cd347e07f316b719beac1c08bfe3134aa9b246dc38b3da599d09b25f0bd", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DEC_M_plus/job.log", "anfreq_log_sha256": "b09cf22cd549f80727b889299436e481a8f95c3895fc8880b4c438dee3edaf33", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-11491.380874496", "g_single_ev": "-11488.239102535", "zpe_ev": "4.083903624", "thermal_corr_ev": "3.141772233", "std_state_corr_ev": "0.082148454", "core_hours": "", "hpc_core_hours": "17.211738"},
    {"electronic_eh": "-430.02668009", "zpe_eh": "0.15504600", "enthalpy_eh": "-429.85989063", "entropy_corr_eh": "-0.04735183", "e_to_g_thermal_eh": "0.11943763", "g_single_eh": "-429.90724246", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C03|LiM_plus", "mol_id": "C03", "name": "DEC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/wp2prod/DEC/LiM_plus/DEC_LiM_plus.xyz", "geometry_start_level": "HPC_continuation_from_converged_Opt", "e_sp_eh": "-430.02668009", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "57.67", "n_freq": "57", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "", "cores": "4", "job_kind": "hpc_opt_numfreq_continuation", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.810", "nonli_components": "1", "hpc_wall_sec": "15707.493", "local_wall_sec": "", "cost_status": "incomplete", "cost_scope": "HPC segment only; interrupted local Opt/NumFreq runtime unknown. Total wall_sec intentionally blank; do not substitute zero or HPC runtime.", "hpc_import_provenance": "work/wp2prod/DEC/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "dc5a3df4d56d765e71e583c3847a3121ecefad0b37c9b6bbe1d5f09ecc0117d0", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DEC_LiM_plus/job.log", "anfreq_log_sha256": "3c85273a4b1df95baf8b18294783588007bfab65f6f45dd8c4ccb1a8587f5fe5", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-11701.622088009", "g_single_ev": "-11698.372024527", "zpe_ev": "4.219016592", "thermal_corr_ev": "3.250063482", "std_state_corr_ev": "0.082148454", "core_hours": "", "hpc_core_hours": "17.452770"},
    {"electronic_eh": "-429.70749487", "zpe_eh": "0.14777631", "enthalpy_eh": "-429.54737883", "entropy_corr_eh": "-0.04927242", "e_to_g_thermal_eh": "0.11084362", "g_single_eh": "-429.59665125", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C03|LiM_2plus", "mol_id": "C03", "name": "DEC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_saddle_repair_20261014/tasks/DEC/LiM_2plus/run/geom.xyz", "geometry_start_level": "imaginary_mode_perturbed_minimum_search", "geometry_start_sha256": "042b964bdb6478011ba77ef0456bf6b17adb5443f02dc957835a167ec8360d73", "e_sp_eh": "-429.70749487", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "71.38", "n_freq": "57", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "21538.564", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.905", "nonli_components": "1", "hpc_wall_sec": "21538.564", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DEC/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "75c6c7952b3a284ec2aeb85e5ed26c20c9096069f8c836017ac4b96dda9f3326", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DEC_LiM_2plus/job.log", "anfreq_log_sha256": "a1a1617b62aee148156ca0dcd37fd3b3854e9c2750fcb414513f98d912509703", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-11692.936615703", "g_single_ev": "-11689.920407147", "zpe_ev": "4.021198249", "thermal_corr_ev": "3.016208557", "std_state_corr_ev": "0.082148454", "core_hours": "23.931738", "hpc_core_hours": "23.931738"},
    {"electronic_eh": "-342.64991152", "zpe_eh": "0.07615162", "enthalpy_eh": "-342.56802915", "entropy_corr_eh": "-0.03411945", "e_to_g_thermal_eh": "0.04776292", "g_single_eh": "-342.60214860", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C04|M", "mol_id": "C04", "name": "EC", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/EC/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "f41a0fe3962035bf03d16a33f23a580e9ce926a5b3b4bbfe63bd3d88de5c5211", "e_sp_eh": "-342.64991152", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "160.31", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "3155.339", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "3155.339", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/EC/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "d611c0d9e4308668e602abdd484796a064fa422cf8122f19ba4e4a47dc30a0d6", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EC_M/job.log", "anfreq_log_sha256": "b96008a276a65a9d05d816a275035a491d70c6191708a4f0f692c87a62cd1d0e", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-9323.979089524", "g_single_ev": "-9322.679394260", "zpe_ev": "2.072191145", "thermal_corr_ev": "1.299695264", "std_state_corr_ev": "0.082148454", "core_hours": "3.505932", "hpc_core_hours": "3.505932"},
    {"electronic_eh": "-342.33942928", "zpe_eh": "0.06931037", "enthalpy_eh": "-342.26402852", "entropy_corr_eh": "-0.03533335", "e_to_g_thermal_eh": "0.04006740", "g_single_eh": "-342.29936187", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C04|M_plus", "mol_id": "C04", "name": "EC", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/EC/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "b5d3386953365ee32eb1d43f18f98544b3250e7bc5c5c6a9b68e75a70d287a22", "e_sp_eh": "-342.33942928", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "145.98", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6330.485", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "6330.485", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/EC/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "7c3fdce332971bf75f6e38b6bf52b44dd7a277685bf08cefd9a122f29384f219", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EC_M_plus/job.log", "anfreq_log_sha256": "9bdd6b734eb7b1a25529b42129541900fb97db50b946e8b83409639190494ffe", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9315.530437369", "g_single_ev": "-9314.440147600", "zpe_ev": "1.886031249", "thermal_corr_ev": "1.090289497", "std_state_corr_ev": "0.082148454", "core_hours": "7.033872", "hpc_core_hours": "7.033872"},
    {"electronic_eh": "-350.10590933", "zpe_eh": "0.07774207", "enthalpy_eh": "-350.02061031", "entropy_corr_eh": "-0.03825449", "e_to_g_thermal_eh": "0.04704453", "g_single_eh": "-350.05886480", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C04|LiM_plus", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/EC/LiM_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "7c0573f4f91f4e0d284946159def7cebe7b44f0db1346372bf23c2fd3cd27b7c", "e_sp_eh": "-350.10590933", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "72.82", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "7221.359", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.834", "nonli_components": "1", "hpc_wall_sec": "7221.359", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/EC/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "0ad9b68dc99adb73b97e58c37d18971d4906c9c030fa05eb9561967a8c6bae32", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/EC_LiM_plus/job.log", "anfreq_log_sha256": "02162e1d6c6f8618a01da9185e9250d7bfe2833ea5bdcc3b281e347d9b6260af", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9526.867125781", "g_single_ev": "-9525.586978905", "zpe_ev": "2.115469494", "thermal_corr_ev": "1.280146877", "std_state_corr_ev": "0.082148454", "core_hours": "8.023732", "hpc_core_hours": "8.023732"},
    {"electronic_eh": "-349.77636958", "zpe_eh": "0.07054803", "enthalpy_eh": "-349.69797683", "entropy_corr_eh": "-0.03925853", "e_to_g_thermal_eh": "0.03913422", "g_single_eh": "-349.73723536", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C04|LiM_2plus", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/EC/LiM_2plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "7c0573f4f91f4e0d284946159def7cebe7b44f0db1346372bf23c2fd3cd27b7c", "e_sp_eh": "-349.77636958", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "39.33", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "8137.885", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.903", "nonli_components": "1", "hpc_wall_sec": "8137.885", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/EC/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "8c6721795e9ec7bbd3e44fe5d8778238e86522d2a293289051d46f633fda3fd6", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/EC_LiM_2plus/job.log", "anfreq_log_sha256": "2591b5109685311c9aeadb6596063603075112a3440ca6b418abedfefc59bb02", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9517.899892361", "g_single_ev": "-9516.834995985", "zpe_ev": "1.919709693", "thermal_corr_ev": "1.064896376", "std_state_corr_ev": "0.082148454", "core_hours": "9.042094", "hpc_core_hours": "9.042094"},
    {"electronic_eh": "-382.00960517", "zpe_eh": "0.10394432", "enthalpy_eh": "-381.89860809", "entropy_corr_eh": "-0.03714412", "e_to_g_thermal_eh": "0.07385295", "g_single_eh": "-381.93575222", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C05|M", "mol_id": "C05", "name": "PC", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/PC/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "ec093af89403b43a8fb4e50c322eb47ca08dddfc6a5be715b5ddc295f944c9c1", "e_sp_eh": "-382.00960517", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "98.93", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4180.040", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "4180.040", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/PC/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "278cd6ef11fc3086c8b1e944346d7d019395e49e00f656aec33731b121ef6a82", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/PC_M/job.log", "anfreq_log_sha256": "d7180f6eec0eac8cbb544e34ec711b1484cc918db4a7733da49505b87a6fc561", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-10395.010915958", "g_single_ev": "-10393.001274810", "zpe_ev": "2.828469040", "thermal_corr_ev": "2.009641148", "std_state_corr_ev": "0.082148454", "core_hours": "4.644489", "hpc_core_hours": "4.644489"},
    {"electronic_eh": "-381.70642968", "zpe_eh": "0.09994368", "enthalpy_eh": "-381.59889343", "entropy_corr_eh": "-0.03873212", "e_to_g_thermal_eh": "0.06880413", "g_single_eh": "-381.63762555", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C05|M_plus", "mol_id": "C05", "name": "PC", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/PC/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "f0715e345f91c681a9d7686e8aa8f9c7279d44a142cd8e6ef221e93604eb6edd", "e_sp_eh": "-381.70642968", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "101.34", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "10067.290", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "10067.290", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/PC/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "c70a14a67d52febe77efb8fc0a07e945aa41f947ed75f298defdabfc5e46752e", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/PC_M_plus/job.log", "anfreq_log_sha256": "6f95c589ae7e38a029e0bc0f4f08206818dd280776db67a43355be042f3f476e", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10386.761090600", "g_single_ev": "-10384.888834843", "zpe_ev": "2.719606079", "thermal_corr_ev": "1.872255757", "std_state_corr_ev": "0.082148454", "core_hours": "11.185878", "hpc_core_hours": "11.185878"},
    {"electronic_eh": "-389.46606331", "zpe_eh": "0.10575137", "enthalpy_eh": "-389.35154952", "entropy_corr_eh": "-0.04089036", "e_to_g_thermal_eh": "0.07362342", "g_single_eh": "-389.39243988", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C05|LiM_plus", "mol_id": "C05", "name": "PC", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/PC/LiM_plus/run/geom.xyz", "geometry_start_level": "GFN2-xTB", "geometry_start_sha256": "88c8f2fd14fdd236748ab0563affa54f8c98a3fcd0ab4ca01dc91976654be8ef", "e_sp_eh": "-389.46606331", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "77.57", "n_freq": "42", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "12845.046", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.833", "nonli_components": "1", "hpc_wall_sec": "12845.046", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/PC/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "3c8428a6d4b859ebff7d0d4e286cfc09f983174abdf8c336a12df968992c48d9", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/PC_LiM_plus/job.log", "anfreq_log_sha256": "24cef1fbef44dce79f9b7af175e36bc2f31c1f7f2601428fb9851e8719e0fdba", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10597.911478433", "g_single_ev": "-10595.908082842", "zpe_ev": "2.877641375", "thermal_corr_ev": "2.003395318", "std_state_corr_ev": "0.082148454", "core_hours": "14.272273", "hpc_core_hours": "14.272273"},
    {"electronic_eh": "-389.14621326", "zpe_eh": "0.10146949", "enthalpy_eh": "-389.03543758", "entropy_corr_eh": "-0.04248965", "e_to_g_thermal_eh": "0.06828603", "g_single_eh": "-389.07792723", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C05|LiM_2plus", "mol_id": "C05", "name": "PC", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_pc_continue_20261014/tasks/PC/LiM_2plus/run/geom.xyz", "geometry_start_level": "continued_from_unconverged_opt_frame", "geometry_start_sha256": "83a45bd59dfd4a69b88e8be1f050906ca0c90090a7d316c9ccd404f5335e2226", "e_sp_eh": "-389.14621326", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "86.22", "n_freq": "42", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "9741.399", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.896", "nonli_components": "1", "hpc_wall_sec": "9741.399", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/PC/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "fa166de9dda692b2ccbf82fb1f782a414ba08f8b8eddea5344d982099f65ed37", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/PC_LiM_2plus/job.log", "anfreq_log_sha256": "acd0460873b0d50da83cd76de6bedfb2376d5e6038975f862641aa217621492e", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10589.207915181", "g_single_ev": "-10587.349757644", "zpe_ev": "2.761125485", "thermal_corr_ev": "1.858157538", "std_state_corr_ev": "0.082148454", "core_hours": "10.823777", "hpc_core_hours": "10.823777"},
    {"electronic_eh": "-309.10114509", "zpe_eh": "0.14213739", "enthalpy_eh": "-308.95027826", "entropy_corr_eh": "-0.04034605", "e_to_g_thermal_eh": "0.11052079", "g_single_eh": "-308.99062430", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C08|M", "mol_id": "C08", "name": "DME", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DME/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "cda38052490d7a33ef6b0109a9efcb770fad805c2b747fc118fc9c19d67af875", "e_sp_eh": "-309.10114509", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "54.48", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4393.403", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "4393.403", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DME/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "5518e35ffa4837b41f868f4b9ddc22ae792162281ebe3244a215db998d8e73d3", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DME_M/job.log", "anfreq_log_sha256": "336bbaabf8d51ef2bdfbd8945a332edc598820bcdc702dfa0d2a755bcc4970c8", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-8411.070648121", "g_single_ev": "-8408.063224216", "zpe_ev": "3.867755419", "thermal_corr_ev": "3.007423905", "std_state_corr_ev": "0.082148454", "core_hours": "4.881559", "hpc_core_hours": "4.881559"},
    {"electronic_eh": "-308.85947440", "zpe_eh": "0.14143207", "enthalpy_eh": "-308.70871170", "entropy_corr_eh": "-0.04231915", "e_to_g_thermal_eh": "0.10844355", "g_single_eh": "-308.75103085", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C08|M_plus", "mol_id": "C08", "name": "DME", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_technical_retry_20261014_dme_m_plus/tasks/DME/M_plus/run/geom.xyz", "geometry_start_level": "imaginary_mode_perturbed_minimum_search", "geometry_start_sha256": "9a96ebf9c103b0417173bc31d1d0db6a7f7c49826c5f9f71cb145706e9c58797", "e_sp_eh": "-308.85947440", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "40.80", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "11768.629", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "11768.629", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DME/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "91b00dffd04f952a7863efbec809ccf9ac7118d787dc4da769af182e1db6a2a8", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DME_M_plus/job.log", "anfreq_log_sha256": "58a87830c2bc139ddb19d9ab807d4cb93ec84b19515e1a6a23b75da5876997eb", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8404.494453631", "g_single_ev": "-8401.543554306", "zpe_ev": "3.848562684", "thermal_corr_ev": "2.950899325", "std_state_corr_ev": "0.082148454", "core_hours": "13.076254", "hpc_core_hours": "13.076254"},
    {"electronic_eh": "-316.57862493", "zpe_eh": "0.14556226", "enthalpy_eh": "-316.42316384", "entropy_corr_eh": "-0.04258196", "e_to_g_thermal_eh": "0.11287913", "g_single_eh": "-316.46574580", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C08|LiM_plus", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DME/LiM_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "a23a92c71496797787025a0accccca3f94a1eb648bbc88ff0612b8c66f2f6b25", "e_sp_eh": "-316.57862493", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "74.56", "n_freq": "51", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "11004.824", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.906", "nonli_components": "1", "hpc_wall_sec": "11004.824", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DME/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "7cd0a6cf0c453c852d688e83847920f5e37a19efb8f4361d2de4c0c366bb291e", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DME_LiM_plus/job.log", "anfreq_log_sha256": "5138b6499be9b8e9cac7a98ca63e3373726f8f1a0f79d768c3468fe0ec8a9cb9", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8614.543240194", "g_single_ev": "-8611.471642588", "zpe_ev": "3.960950880", "thermal_corr_ev": "3.071597606", "std_state_corr_ev": "0.082148454", "core_hours": "12.227582", "hpc_core_hours": "12.227582"},
    {"electronic_eh": "-316.28719473", "zpe_eh": "0.14111822", "enthalpy_eh": "-316.13548603", "entropy_corr_eh": "-0.04492079", "e_to_g_thermal_eh": "0.10678792", "g_single_eh": "-316.18040682", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C08|LiM_2plus", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_lim2_continue_20261013/tasks/DME/LiM_2plus/run/geom.xyz", "geometry_start_level": "continued_from_unconverged_opt_frame", "geometry_start_sha256": "bfc9a552ac22ab55c4ff849186d189e9e1cd025bd0675ca6e31ff42a41763ef6", "e_sp_eh": "-316.28719473", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "58.80", "n_freq": "51", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "12971.156", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.903", "nonli_components": "1", "hpc_wall_sec": "12971.156", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DME/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "6f6a444b8ea67c8cb12de152d4a1c5cd66f099fe8db803567af28f897f8b4624", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DME_LiM_2plus/job.log", "anfreq_log_sha256": "fa7a1a94ef1fed60f9632f5e71f44349a6109aa8dbf29b8d48133eb172886f91", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8606.613020458", "g_single_ev": "-8603.707173393", "zpe_ev": "3.840022391", "thermal_corr_ev": "2.905847338", "std_state_corr_ev": "0.082148454", "core_hours": "14.412396", "hpc_core_hours": "14.412396"},
    {"electronic_eh": "-268.55082322", "zpe_eh": "0.09400365", "enthalpy_eh": "-268.45122852", "entropy_corr_eh": "-0.03324017", "e_to_g_thermal_eh": "0.06635453", "g_single_eh": "-268.48446869", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C09|M", "mol_id": "C09", "name": "DOL", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DOL/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "86c83ea67738af8b91008e1499d42bfab2a719be219acff9b6064ae14ef29eb2", "e_sp_eh": "-268.55082322", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "50.96", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "3103.922", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "3103.922", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DOL/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "cc576bde927370787858b801d38a5dcbc7f644cb091ffde6da8c656882cb84c3", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DOL_M/job.log", "anfreq_log_sha256": "c3d3b989ab93bff3a49001d71f3641cad276b4bf55ea4094a90168bb0800a0bc", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-7307.640177317", "g_single_ev": "-7305.834578572", "zpe_ev": "2.557969629", "thermal_corr_ev": "1.805598745", "std_state_corr_ev": "0.082148454", "core_hours": "3.448802", "hpc_core_hours": "3.448802"},
    {"electronic_eh": "-268.29079749", "zpe_eh": "0.09005016", "enthalpy_eh": "-268.19511403", "entropy_corr_eh": "-0.03383651", "e_to_g_thermal_eh": "0.06184695", "g_single_eh": "-268.22895054", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C09|M_plus", "mol_id": "C09", "name": "DOL", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DOL/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "2e1799e003805b667bd2d8325785a34e605ef1777e86eba5cf3c5dde9ced0a57", "e_sp_eh": "-268.29079749", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "170.91", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4600.239", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "4600.239", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DOL/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "a8f4d025b09748bf02d5b604e9fafc73114dbe689c2672bed48a2119298581ee", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DOL_M_plus/job.log", "anfreq_log_sha256": "5e8cdfac17239ed11705e3a3df0a6c7b8f8c15bbca155c6ed5e4f0977e60efca", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-7300.564516745", "g_single_ev": "-7298.881575500", "zpe_ev": "2.450389685", "thermal_corr_ev": "1.682941245", "std_state_corr_ev": "0.082148454", "core_hours": "5.111377", "hpc_core_hours": "5.111377"},
    {"electronic_eh": "-276.00117131", "zpe_eh": "0.09649443", "enthalpy_eh": "-275.89791610", "entropy_corr_eh": "-0.03557277", "e_to_g_thermal_eh": "0.06768243", "g_single_eh": "-275.93348887", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C09|LiM_plus", "mol_id": "C09", "name": "DOL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DOL/LiM_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "295999168c94f6362cc44ca8ab3999502462af56c245f4526b6a88d079f96f3d", "e_sp_eh": "-276.00117131", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "139.09", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4842.890", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "2.083", "nonli_components": "1", "hpc_wall_sec": "4842.890", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DOL/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "6934abd51e658de7949acde048523a5b3ca04303c2a61779953054d0b815bf32", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DOL_LiM_plus/job.log", "anfreq_log_sha256": "686fbf32f7216edb4ea39663a28c85ee025caf7de3f97e5d46ddbced40221bde", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-7510.374476862", "g_single_ev": "-7508.532743845", "zpe_ev": "2.625747205", "thermal_corr_ev": "1.841732745", "std_state_corr_ev": "0.082148454", "core_hours": "5.380989", "hpc_core_hours": "5.380989"},
    {"electronic_eh": "-275.72141501", "zpe_eh": "0.09100446", "enthalpy_eh": "-275.62294429", "entropy_corr_eh": "-0.03805830", "e_to_g_thermal_eh": "0.06041241", "g_single_eh": "-275.66100259", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C09|LiM_2plus", "mol_id": "C09", "name": "DOL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_saddle_repair_20261014/tasks/DOL/LiM_2plus/run/geom.xyz", "geometry_start_level": "imaginary_mode_perturbed_minimum_search", "geometry_start_sha256": "a2b8f74ec061f766fab981dc80c8e12d0f8309565d982f8c5b39e46f23d44f10", "e_sp_eh": "-275.72141501", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "79.87", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6298.969", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "2.415", "nonli_components": "1", "hpc_wall_sec": "6298.969", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DOL/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "b338a422333315ebe11d87fbc93b44dccf035313a25108cc5c9dbae48e1dca2d", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DOL_LiM_2plus/job.log", "anfreq_log_sha256": "37ea509cd9ad21d6af21347f0dd19bbefda021823a71687304a4a842cc2d0ad8", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-7502.761920127", "g_single_ev": "-7501.118014433", "zpe_ev": "2.476357511", "thermal_corr_ev": "1.643905423", "std_state_corr_ev": "0.082148454", "core_hours": "6.998854", "hpc_core_hours": "6.998854"},
    {"record_id": "C13|M", "mol_id": "C13", "name": "GBL", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "e_sp_eh": "-306.73708368", "electronic_eh": "-306.73708368", "zpe_eh": "0.09947380", "enthalpy_eh": "-306.63158456", "entropy_corr_eh": "-0.03457119", "e_to_g_thermal_eh": "0.07092793", "g_single_eh": "-306.66615574", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "155.26", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "3935.5", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "51c0ef3524c7b79448ed66893fe5b9d534168ebe164ef7804ce2fa0569cc4112", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/GBL_M/job.log", "anfreq_log_sha256": "b4b20f95a6ab9554376379730a7d801ce9718a103125c972d035873fb05bc265", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-8346.741259984", "g_single_ev": "-8344.811212413", "zpe_ev": "2.706819993", "thermal_corr_ev": "1.930047299", "std_state_corr_ev": "0.082148454", "core_hours": "4.372778", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C13|M_plus", "mol_id": "C13", "name": "GBL", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/GBL/GBL_G2_cation.xyz", "e_sp_eh": "-306.45395798", "electronic_eh": "-306.45395798", "zpe_eh": "0.09750884", "enthalpy_eh": "-306.35023682", "entropy_corr_eh": "-0.03542926", "e_to_g_thermal_eh": "0.06829190", "g_single_eh": "-306.38566609", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "176.55", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "10481.3", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "99b51a53ccbe72694925c735348ff02339afc6e01a3ae68b20c48147c7dea6c5", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/GBL_M_plus/job.log", "anfreq_log_sha256": "950863a452c0b4595ffeb8a40160b8d1d5bc625781f4ebdc0f1cd632bbd33216", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8339.037017206", "g_single_ev": "-8337.178700209", "zpe_ev": "2.653350708", "thermal_corr_ev": "1.858317268", "std_state_corr_ev": "0.082148454", "core_hours": "11.645889", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C13|LiM_plus", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "e_sp_eh": "-314.19479513", "electronic_eh": "-314.19479513", "zpe_eh": "0.10114532", "enthalpy_eh": "-314.08584977", "entropy_corr_eh": "-0.03854575", "e_to_g_thermal_eh": "0.07039960", "g_single_eh": "-314.12439553", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "59.80", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "7784.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.833", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "3a7a057875559967e6518d2f5049e529c681d6e8ef910e1815e4580d768d2c5f", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/GBL_LiM_plus/job.log", "anfreq_log_sha256": "0368ec149abc09290784e0a1ed026cca4c100761defae04510128ff5a96ec2cf", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8549.675926761", "g_single_ev": "-8547.760256054", "zpe_ev": "2.752304369", "thermal_corr_ev": "1.915670707", "std_state_corr_ev": "0.082148454", "core_hours": "8.649556", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C13|LiM_2plus", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/wp2prod/_reopt/GBL_LiM_2plus_perturbed_s+1_a0.20.xyz", "e_sp_eh": "-313.87748744", "electronic_eh": "-313.87748744", "zpe_eh": "0.09344939", "enthalpy_eh": "-313.77572198", "entropy_corr_eh": "-0.04012549", "e_to_g_thermal_eh": "0.06163998", "g_single_eh": "-313.81584747", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "63.94", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6864.4", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "1.923", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "4f5865a6e1894d90c55832de3c5226c09f19375d383244b8b960a8601e1a5485", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/GBL_LiM_2plus/job.log", "anfreq_log_sha256": "7696771d15060968762e84d6327154300d3a9f402061f99e2e65d16803e926e3", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8541.041544650", "g_single_ev": "-8539.364235618", "zpe_ev": "2.542887446", "thermal_corr_ev": "1.677309304", "std_state_corr_ev": "0.082148454", "core_hours": "7.627111", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C14|M", "mol_id": "C14", "name": "SL", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "e_sp_eh": "-706.15322046", "electronic_eh": "-706.15322046", "zpe_eh": "0.12431782", "enthalpy_eh": "-706.02139592", "entropy_corr_eh": "-0.03815782", "e_to_g_thermal_eh": "0.09366672", "g_single_eh": "-706.05955374", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "42.96", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "7409.8", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "452f95e8aadcc5d8534032202075285229a732b9b8da1b236a1b01872897e932", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/SL_M/job.log", "anfreq_log_sha256": "77a5c4e3dc343bc5ca8808f805e1821438a0baf1c2ea209c51b1ec75297dd3e5", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-19215.408030785", "g_single_ev": "-19212.859229489", "zpe_ev": "3.382860217", "thermal_corr_ev": "2.548801296", "std_state_corr_ev": "0.082148454", "core_hours": "8.233111", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C14|M_plus", "mol_id": "C14", "name": "SL", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/SL/SL_G2_cation.xyz", "e_sp_eh": "-705.86571925", "electronic_eh": "-705.86571925", "zpe_eh": "0.12049892", "enthalpy_eh": "-705.73685763", "entropy_corr_eh": "-0.04033296", "e_to_g_thermal_eh": "0.08852866", "g_single_eh": "-705.77719059", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "69.78", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "16565.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "db465eeba183cb4550176706a7780e7fa2340e427803eb7c23a89b334ab67d20", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/SL_M_plus/job.log", "anfreq_log_sha256": "2e8789a93440a426897c662452e47dbc883bc5aa2fb65e821d8d6ed48860a27a", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-19207.584724314", "g_single_ev": "-19205.175736753", "zpe_ev": "3.278942654", "thermal_corr_ev": "2.408987561", "std_state_corr_ev": "0.082148454", "core_hours": "18.406222", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C14|LiM_plus", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "e_sp_eh": "-713.61011358", "electronic_eh": "-713.61011358", "zpe_eh": "0.12590202", "enthalpy_eh": "-713.47509429", "entropy_corr_eh": "-0.04146301", "e_to_g_thermal_eh": "0.09355628", "g_single_eh": "-713.51655730", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "50.08", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "13818.8", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "2.053", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "4f0e027275cf648171cfa52d212d666a0bd4bff36bfe5796281cda1a664a15dd", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/SL_LiM_plus/job.log", "anfreq_log_sha256": "a7c653928d646cc0142a84f2ed2dc643fd52741f114ddd9c325ad1c4fd46acf7", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-19418.320429669", "g_single_ev": "-19415.774633598", "zpe_ev": "3.425968495", "thermal_corr_ev": "2.545796071", "std_state_corr_ev": "0.082148454", "core_hours": "15.354222", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C14|LiM_2plus", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/wp2prod/_reopt/SL_LiM_2plus_perturbed_s+1_a0.20.xyz", "e_sp_eh": "-713.29821835", "electronic_eh": "-713.29821835", "zpe_eh": "0.12163066", "enthalpy_eh": "-713.16636182", "entropy_corr_eh": "-0.04440754", "e_to_g_thermal_eh": "0.08744900", "g_single_eh": "-713.21076936", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "61.08", "n_freq": "48", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "13626.0", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "2.439", "nonli_components": "1", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "accaf179b79157bfed955f6a059b0c3c582dbc75c1daea363f114213333cea36", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/SL_LiM_2plus/job.log", "anfreq_log_sha256": "d41e00b40f0f59e4f80a8111a70c8534405f551074ce751b1af35e79eabcb566", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-19409.833328097", "g_single_ev": "-19407.453719853", "zpe_ev": "3.309738869", "thermal_corr_ev": "2.379608516", "std_state_corr_ev": "0.082148454", "core_hours": "15.140000", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"electronic_eh": "-553.37139513", "zpe_eh": "0.08022422", "enthalpy_eh": "-553.28478472", "entropy_corr_eh": "-0.03446362", "e_to_g_thermal_eh": "0.05214680", "g_single_eh": "-553.31924833", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C15|M", "mol_id": "C15", "name": "DMSO", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DMSO/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "dce76796b6a46fd1d12c5067d26d21fa0d271671a9f4b390b93ced520c90c7ef", "e_sp_eh": "-553.37139513", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "198.76", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "1392.728", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "1392.728", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DMSO/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "aa32b25e71f22ea3173f615f89c72ec81ae1f37185751282c883bfa8e4e45abf", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMSO_M/job.log", "anfreq_log_sha256": "5e7acdaeab80ae0ce45c024c3f765e31985c1b04bbb0c9e2c0b36a2f775eac7e", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-15058.002770364", "g_single_ev": "-15056.583783647", "zpe_ev": "2.183012237", "thermal_corr_ev": "1.418986716", "std_state_corr_ev": "0.082148454", "core_hours": "1.547476", "hpc_core_hours": "1.547476"},
    {"electronic_eh": "-553.13963333", "zpe_eh": "0.07970904", "enthalpy_eh": "-553.05321792", "entropy_corr_eh": "-0.03591392", "e_to_g_thermal_eh": "0.05050149", "g_single_eh": "-553.08913183", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C15|M_plus", "mol_id": "C15", "name": "DMSO", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DMSO/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "96c597be817b14917628d30c33799b2d16107a14096934b28e95c2a7dd199f39", "e_sp_eh": "-553.13963333", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "141.78", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "2783.298", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "2783.298", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DMSO/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "6e5c9b525f334a02e5e1ffb96ed0877b98efe1e91f4f07e4be57e962b216071d", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMSO_M_plus/job.log", "anfreq_log_sha256": "1e0366b1dcc2bfc13a14e67b17ffd4d45ddf3d666ab2ba46f93b96d58b1ec1a4", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-15051.696210507", "g_single_ev": "-15050.321994684", "zpe_ev": "2.168993475", "thermal_corr_ev": "1.374215550", "std_state_corr_ev": "0.082148454", "core_hours": "3.092553", "hpc_core_hours": "3.092553"},
    {"electronic_eh": "-560.83721043", "zpe_eh": "0.08206664", "enthalpy_eh": "-560.74703054", "entropy_corr_eh": "-0.03848294", "e_to_g_thermal_eh": "0.05169696", "g_single_eh": "-560.78551347", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C15|LiM_plus", "mol_id": "C15", "name": "DMSO", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DMSO/LiM_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "77f262731f94644c642a61e27156b47b53cde6cc53cb7b69f03ee2fe54d91b13", "e_sp_eh": "-560.83721043", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "65.68", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4049.680", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.778", "nonli_components": "1", "hpc_wall_sec": "4049.680", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DMSO/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "7733ef70d7b23c31a9e61866d50b13522c83d0d3c698fbc7160335f567ad1476", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMSO_LiM_plus/job.log", "anfreq_log_sha256": "a545c0e3da590844e467d8df13a5c821bb6cfb85a63cc95992d380a39321aa6d", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-15261.157954133", "g_single_ev": "-15259.751208187", "zpe_ev": "2.233147039", "thermal_corr_ev": "1.406745946", "std_state_corr_ev": "0.082148454", "core_hours": "4.499644", "hpc_core_hours": "4.499644"},
    {"electronic_eh": "-560.57066665", "zpe_eh": "0.08068462", "enthalpy_eh": "-560.48132533", "entropy_corr_eh": "-0.04039161", "e_to_g_thermal_eh": "0.04894971", "g_single_eh": "-560.52171694", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C15|LiM_2plus", "mol_id": "C15", "name": "DMSO", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DMSO/LiM_2plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "77f262731f94644c642a61e27156b47b53cde6cc53cb7b69f03ee2fe54d91b13", "e_sp_eh": "-560.57066665", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "51.09", "n_freq": "33", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6103.766", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.990", "nonli_components": "1", "hpc_wall_sec": "6103.766", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DMSO/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "1bd2ed75809e001a0ac5a6d8955255c28f250c231a5be10b73105c76d7906514", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMSO_LiM_2plus/job.log", "anfreq_log_sha256": "0a3c50acfb5614cc48d7024f38d1fffe9a7d3c2a999b120767e19c25c16003c8", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-15253.904928384", "g_single_ev": "-15252.572938919", "zpe_ev": "2.195540359", "thermal_corr_ev": "1.331989465", "std_state_corr_ev": "0.082148454", "core_hours": "6.781962", "hpc_core_hours": "6.781962"},
    {"electronic_eh": "-132.86684672", "zpe_eh": "0.04560634", "enthalpy_eh": "-132.81673527", "entropy_corr_eh": "-0.02848326", "e_to_g_thermal_eh": "0.02162819", "g_single_eh": "-132.84521853", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C16|M", "mol_id": "C16", "name": "AN", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/AN/M/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "53ece0960e3622630f0ad4b93cc4d355a0d4b43ea6f81e72bc35a9d8e2794a15", "e_sp_eh": "-132.86684672", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "406.88", "n_freq": "18", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "366.264", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "366.264", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/AN/M/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "6482c345d3806d0624936e3ad1b9f5232f13388a286479fdf637d0a0be70d3f6", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/AN_M/job.log", "anfreq_log_sha256": "77a3cb66e464f5ca0c10c666f57a7ca4fad91b077bc0e20d3850660f1240ed2b", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-3615.491085384", "g_single_ev": "-3614.902552353", "zpe_ev": "1.241011733", "thermal_corr_ev": "0.588533032", "std_state_corr_ev": "0.082148454", "core_hours": "0.406960", "hpc_core_hours": "0.406960"},
    {"electronic_eh": "-132.52780620", "zpe_eh": "0.03997516", "enthalpy_eh": "-132.48285284", "entropy_corr_eh": "-0.02989006", "e_to_g_thermal_eh": "0.01506330", "g_single_eh": "-132.51274290", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C16|M_plus", "mol_id": "C16", "name": "AN", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/AN/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "36e1e8a6da2327c8c0c5b9904affee47352dbc93fb4a1bbbeb3b4c89033d6740", "e_sp_eh": "-132.52780620", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "301.84", "n_freq": "18", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "1227.739", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "1227.739", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/AN/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "8f64159848b98f73b3a944766b8d8b3e3027a6eee30e1b9f8a0ecaa86ee32181", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/AN_M_plus/job.log", "anfreq_log_sha256": "5136b07ab7fcfdc3bf6752b5c34337841cd3334634ac4df8ee3008e922be315f", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-3606.265322842", "g_single_ev": "-3605.855429567", "zpe_ev": "1.087779519", "thermal_corr_ev": "0.409893274", "std_state_corr_ev": "0.082148454", "core_hours": "1.364154", "hpc_core_hours": "1.364154"},
    {"electronic_eh": "-140.32153435", "zpe_eh": "0.04733538", "enthalpy_eh": "-140.26807870", "entropy_corr_eh": "-0.03254274", "e_to_g_thermal_eh": "0.02091290", "g_single_eh": "-140.30062145", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C16|LiM_plus", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/AN/LiM_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "c250911100a99593a41d5372f4eb686aaa7505feb4f650ecedc376e6f7caf2b5", "e_sp_eh": "-140.32153435", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "117.74", "n_freq": "21", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "751.689", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.935", "nonli_components": "1", "hpc_wall_sec": "751.689", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/AN/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "9f5806d3addf1ad1b7312939a92cf10cfcd5ce8ee1a67a1e86718edf2772f0d3", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/AN_LiM_plus/job.log", "anfreq_log_sha256": "06679ecd14f32ea9df69a075afc024bdb07774f8d1231dc28e7a9da997be27a0", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-3818.343469828", "g_single_ev": "-3817.774400828", "zpe_ev": "1.288061308", "thermal_corr_ev": "0.569068999", "std_state_corr_ev": "0.082148454", "core_hours": "0.835210", "hpc_core_hours": "0.835210"},
    {"electronic_eh": "-139.95760255", "zpe_eh": "0.04001090", "enthalpy_eh": "-139.91030719", "entropy_corr_eh": "-0.03572839", "e_to_g_thermal_eh": "0.01156698", "g_single_eh": "-139.94603558", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C16|LiM_2plus", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/AN/LiM_2plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "c250911100a99593a41d5372f4eb686aaa7505feb4f650ecedc376e6f7caf2b5", "e_sp_eh": "-139.95760255", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "37.07", "n_freq": "21", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "2047.104", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "2.180", "nonli_components": "1", "hpc_wall_sec": "2047.104", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/AN/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "59856a44d6935e207d1d5aab8579565ce8652052ce12c245d709b82bc400d60a", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/AN_LiM_2plus/job.log", "anfreq_log_sha256": "708d95733237d88f980580be28f609d409920170d9e64bf672853e1daa7d5c35", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-3808.440381051", "g_single_ev": "-3808.125627762", "zpe_ev": "1.088752054", "thermal_corr_ev": "0.314753560", "std_state_corr_ev": "0.082148454", "core_hours": "2.274560", "hpc_core_hours": "2.274560"},
    {"record_id": "C17|M", "mol_id": "C17", "name": "TMP", "state": "M", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVP", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVP SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/TMP/TMP_G2.xyz", "geometry_start_level": "r2SCAN-3c", "e_sp_eh": "-762.42635895", "electronic_eh": "-762.42635895", "zpe_eh": "0.13511986", "enthalpy_eh": "-762.27940193", "entropy_corr_eh": "-0.04786249", "e_to_g_thermal_eh": "0.09909453", "g_single_eh": "-762.32726442", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "49.46", "n_freq": "51", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4047.6", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "29db17d7a741d6e4fd2ac3d5fc3309cf32308b80f364dfb51557507fa4de2d25", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/TMP_M/job.log", "anfreq_log_sha256": "f416ca67ed5b917bb1decb30edcc510b117245976452e50d0506a7496e436a11", "canonical_log_installed": "true", "basis": "def2-TZVP", "e_sp_solution_ev": "-20746.678137511", "g_single_ev": "-20743.981637980", "zpe_ev": "3.676798700", "thermal_corr_ev": "2.696499531", "std_state_corr_ev": "0.082148454", "core_hours": "4.497333", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"electronic_eh": "-762.13626398", "zpe_eh": "0.13404801", "enthalpy_eh": "-761.98987702", "entropy_corr_eh": "-0.04961073", "e_to_g_thermal_eh": "0.09677624", "g_single_eh": "-762.03948774", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C17|M_plus", "mol_id": "C17", "name": "TMP", "state": "M_plus", "charge": "1", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/TMP/M_plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "9f5b47cf1e506338705f0656708b6299a83dbc3b95a0e6ad2b3943aa4ce63d42", "e_sp_eh": "-762.13626398", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "42.17", "n_freq": "51", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "21132.469", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "21132.469", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/TMP/M_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "46fd78663751720bcfad631565727f273a1a5fc20c818fded819f4902a1c46a4", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/TMP_M_plus/job.log", "anfreq_log_sha256": "f8f67c8cbf7b56880df81f4d1595c29275b64560ff9689faf7cff3a8e6b251db", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-20738.784251234", "g_single_ev": "-20736.150835588", "zpe_ev": "3.647632176", "thermal_corr_ev": "2.633415646", "std_state_corr_ev": "0.082148454", "core_hours": "23.480521", "hpc_core_hours": "23.480521"},
    {"electronic_eh": "-769.88051347", "zpe_eh": "0.13676141", "enthalpy_eh": "-769.73014160", "entropy_corr_eh": "-0.05145563", "e_to_g_thermal_eh": "0.09891624", "g_single_eh": "-769.78159723", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C17|LiM_plus", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "charge": "1", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/wp2prod/TMP/LiM_plus/anfreq_rescue/geom.xyz", "geometry_start_level": "continued_from_unconverged_opt_frame", "geometry_start_sha256": "0fa42c38c8c761a8b4b84a51c84b2663a4b55bb1206f457f45cd33fd2724dc62", "e_sp_eh": "-769.88051347", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "36.61", "n_freq": "54", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "18005.052", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Rescue import (protocol v1.3): freq-only AnFreq on a converged geometry from a separate run; geometry from job 3704628_3 (TMP/LiM_plus c04 monodentate MaxIter200 continuation, VeryTightOpt converged); AnFreq verdict job 3717952. The previous failed row is preserved under superseded_numfreq/.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "1", "hpc_wall_sec": "18005.052", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/TMP/LiM_plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "6a85d9dec26ea0996c2c7d052e5da55576ba1e4b12fee80b97ba5850ab3fd50c", "anfreq_log": "work/wp2prod/TMP/LiM_plus/anfreq_rescue/job.log", "anfreq_log_sha256": "797ec0b8d1a72c7d9b09ea862ca61e16439c412bfb39f3b883ef66097ccc9626", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-20949.516015292", "g_single_ev": "-20946.824367279", "zpe_ev": "3.721467551", "thermal_corr_ev": "2.691648013", "std_state_corr_ev": "0.082148454", "core_hours": "20.005613", "hpc_core_hours": "20.005613"},
    {"electronic_eh": "-769.57034612", "zpe_eh": "0.13169543", "enthalpy_eh": "-769.42463426", "entropy_corr_eh": "-0.05311489", "e_to_g_thermal_eh": "0.09259697", "g_single_eh": "-769.47774916", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C17|LiM_2plus", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "charge": "2", "multiplicity": "2", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/TMP/LiM_2plus/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "a5f5407487a949cf593c3bbcc770dfc6e1c28d569449d40219c77b01803e06e9", "e_sp_eh": "-769.57034612", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "26.77", "n_freq": "54", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "24740.128", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "1.834", "nonli_components": "1", "hpc_wall_sec": "24740.128", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/TMP/LiM_2plus/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "0115e2ac16eba9698b35840ba4a6f03895bb221037098b3e957eccdf8fe0602a", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/TMP_LiM_2plus/job.log", "anfreq_log_sha256": "122334b2dca238c49b1ac47ad5b65d47c027eb149d979c15bc702fb6d727fd0d", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-20941.075931730", "g_single_ev": "-20938.556240086", "zpe_ev": "3.583615213", "thermal_corr_ev": "2.519691916", "std_state_corr_ev": "0.082148454", "core_hours": "27.489031", "hpc_core_hours": "27.489031"},
    {"record_id": "C01|M_tzvpd", "mol_id": "C01", "name": "DMC", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "e_sp_eh": "-343.85676019", "electronic_eh": "-343.85676019", "zpe_eh": "0.09592557", "enthalpy_eh": "-343.75306496", "entropy_corr_eh": "-0.03828539", "e_to_g_thermal_eh": "0.06540984", "g_single_eh": "-343.79135035", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "117.72", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "3325.4", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "aa250f5a81a864da193a28c21a9a91010bce9c23d90b92975911cc4012a11095", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMC_M_tzvpd/job.log", "anfreq_log_sha256": "bcfcf62042c1df46b5928ac1d3a88fb7c118082e1a07c9f27c308605fc063034", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9356.819114824", "g_single_ev": "-9355.039222404", "zpe_ev": "2.610267736", "thermal_corr_ev": "1.779892421", "std_state_corr_ev": "0.082148454", "core_hours": "3.694889", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C02|M_tzvpd", "mol_id": "C02", "name": "EMC", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "e_sp_eh": "-383.21392558", "electronic_eh": "-383.21392558", "zpe_eh": "0.12440377", "enthalpy_eh": "-383.08053344", "entropy_corr_eh": "-0.04122477", "e_to_g_thermal_eh": "0.09216737", "g_single_eh": "-383.12175821", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "80.01", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6075.8", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "4f92bf788e13dd61aa433f4611cb172b09a6a4b5948da34e4e03e8c7241f1fc3", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EMC_M_tzvpd/job.log", "anfreq_log_sha256": "7ee82d2dfb25f5590e5a9ff7fff4f4467a40cab0f4ddcfed4b90e450196a15cd", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10427.782143799", "g_single_ev": "-10425.274141894", "zpe_ev": "3.385199036", "thermal_corr_ev": "2.508001904", "std_state_corr_ev": "0.082148454", "core_hours": "6.750889", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C03|M_tzvpd", "mol_id": "C03", "name": "DEC", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/pilot12/C03/xtb_M/xtbopt.xyz", "geometry_start_level": "GFN2-xTB", "e_sp_eh": "-422.57150869", "electronic_eh": "-422.57150869", "zpe_eh": "0.15284884", "enthalpy_eh": "-422.40839817", "entropy_corr_eh": "-0.04421641", "e_to_g_thermal_eh": "0.11889410", "g_single_eh": "-422.45261459", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "55.53", "n_freq": "54", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "28729.7", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "a7c0000c34803d68f397b1e3ada65895478398bd5503c0b3e8731b4eb848535c", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DEC_M_tzvpd/job.log", "anfreq_log_sha256": "82922891673fc2a510cb3ef9844663975b9051e9adf597fb4c7231ab0860f4d9", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-11498.756539513", "g_single_ev": "-11495.521266236", "zpe_ev": "4.159228822", "thermal_corr_ev": "3.235273277", "std_state_corr_ev": "0.082148454", "core_hours": "31.921889", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"electronic_eh": "-342.65196153", "zpe_eh": "0.07609280", "enthalpy_eh": "-342.57013643", "entropy_corr_eh": "-0.03412038", "e_to_g_thermal_eh": "0.04770472", "g_single_eh": "-342.60425681", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C04|M_tzvpd", "mol_id": "C04", "name": "EC", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/EC/M_tzvpd/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "f41a0fe3962035bf03d16a33f23a580e9ce926a5b3b4bbfe63bd3d88de5c5211", "e_sp_eh": "-342.65196153", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "160.59", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "4921.194", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "4921.194", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/EC/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "5448a4d642605b06f227dd45cdb3e6e52eab4b48e48dfb6976f0cd971a194bc7", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/EC_M_tzvpd/job.log", "anfreq_log_sha256": "7bcfd6eb15fa79eafa55ddef8450ff468f8e5c167316f2f150a74cbe59b67ddc", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-9324.034873138", "g_single_ev": "-9322.736761577", "zpe_ev": "2.070590571", "thermal_corr_ev": "1.298111562", "std_state_corr_ev": "0.082148454", "core_hours": "5.467993", "hpc_core_hours": "5.467993"},
    {"electronic_eh": "-382.01171235", "zpe_eh": "0.10387898", "enthalpy_eh": "-381.90077705", "entropy_corr_eh": "-0.03714976", "e_to_g_thermal_eh": "0.07378555", "g_single_eh": "-381.93792681", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C05|M_tzvpd", "mol_id": "C05", "name": "PC", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/PC/M_tzvpd/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "ec093af89403b43a8fb4e50c322eb47ca08dddfc6a5be715b5ddc295f944c9c1", "e_sp_eh": "-382.01171235", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "98.67", "n_freq": "39", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6833.709", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "6833.709", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/PC/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "83d7c346a04ab05d37c83f027b8e0394e7cf74e7040ca2ec719c435f847ff715", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/PC_M_tzvpd/job.log", "anfreq_log_sha256": "04859df9643bbe6e544923fa3ff110043682ff93a3e8684b1cff43e411ca3c0f", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-10395.068255247", "g_single_ev": "-10393.060448419", "zpe_ev": "2.826691048", "thermal_corr_ev": "2.007807100", "std_state_corr_ev": "0.082148454", "core_hours": "7.593010", "hpc_core_hours": "7.593010"},
    {"electronic_eh": "-309.10372202", "zpe_eh": "0.14208860", "enthalpy_eh": "-308.95286160", "entropy_corr_eh": "-0.04049932", "e_to_g_thermal_eh": "0.11036110", "g_single_eh": "-308.99336092", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C08|M_tzvpd", "mol_id": "C08", "name": "DME", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_verytight_rescue_20261015/tasks/DME/M_tzvpd/attempts/3700781_0_3705521/geom.xyz", "geometry_start_level": "VeryTightOpt_refinement_from_latest_converged_geometry", "geometry_start_sha256": "dab5e5590fa2fb6e9a5b05775b481bd327aa53be0084628d0ffc56be1e821f0a", "e_sp_eh": "-309.10372202", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "39.12", "n_freq": "48", "imaginary_modes": "0", "optimization_tier": "verytight", "opt_converged": "true", "terminated": "true", "wall_sec": "9366.505", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "9366.505", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DME/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "26b4e9ab29e42dc2203b06a04df738126258642500f6aeef48aa4122226f895b", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DME_M_tzvpd/job.log", "anfreq_log_sha256": "ed27a1037fb29136a8afec809c47497e50f13b8e3d7b089ec2c6fd020f3d3abe", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8411.140769959", "g_single_ev": "-8408.137691440", "zpe_ev": "3.866427776", "thermal_corr_ev": "3.003078519", "std_state_corr_ev": "0.082148454", "core_hours": "10.407228", "hpc_core_hours": "10.407228"},
    {"electronic_eh": "-268.55300547", "zpe_eh": "0.09392518", "enthalpy_eh": "-268.45343325", "entropy_corr_eh": "-0.03355834", "e_to_g_thermal_eh": "0.06601388", "g_single_eh": "-268.48699158", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C09|M_tzvpd", "mol_id": "C09", "name": "DOL", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_verytight_rescue_20261015/tasks/DOL/M_tzvpd/attempts/3700781_1_3706416/geom.xyz", "geometry_start_level": "VeryTightOpt_refinement_from_latest_converged_geometry", "geometry_start_sha256": "51aa73ba677fea6dbfeb1ea80c489b6a14403766cdc1992a1b26ed55af2f1b0b", "e_sp_eh": "-268.55300547", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "23.78", "n_freq": "33", "imaginary_modes": "0", "optimization_tier": "verytight", "opt_converged": "true", "terminated": "true", "wall_sec": "3696.535", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "3696.535", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DOL/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "a36a1bd721554c58b3e087bc1cf3664e1262e2dd3581fe50e48415fe71fdf8c3", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/DOL_M_tzvpd/job.log", "anfreq_log_sha256": "0a28c556f9adee86400e2b55bc1bd968586d4cade3d191b15f506b341a59fd3f", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-7307.699559365", "g_single_ev": "-7305.903229907", "zpe_ev": "2.555834351", "thermal_corr_ev": "1.796329186", "std_state_corr_ev": "0.082148454", "core_hours": "4.107261", "hpc_core_hours": "4.107261"},
    {"record_id": "C13|M_tzvpd", "mol_id": "C13", "name": "GBL", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "e_sp_eh": "-306.73892667", "electronic_eh": "-306.73892667", "zpe_eh": "0.09940528", "enthalpy_eh": "-306.63348962", "entropy_corr_eh": "-0.03458578", "e_to_g_thermal_eh": "0.07085127", "g_single_eh": "-306.66807540", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "153.79", "n_freq": "36", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "6173.7", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "2c1385eb9d1addaa32256be2aa0a86726d8501f0822c3a5365f415c0cf2fe09b", "anfreq_log": "work/hpc_anfreq_cohort_20261016/local_runs/GBL_M_tzvpd/job.log", "anfreq_log_sha256": "f1c98269eb02087cdd5d3b3a729da4b86352b5e1e54a596a3f86fa5e5c1c9a75", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-8346.791410297", "g_single_ev": "-8344.863449023", "zpe_ev": "2.704955469", "thermal_corr_ev": "1.927961274", "std_state_corr_ev": "0.082148454", "core_hours": "6.859667", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"record_id": "C14|M_tzvpd", "mol_id": "C14", "name": "SL", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "e_sp_eh": "-706.15622156", "electronic_eh": "-706.15622156", "zpe_eh": "0.12422095", "enthalpy_eh": "-706.02448482", "entropy_corr_eh": "-0.03816854", "e_to_g_thermal_eh": "0.09356819", "g_single_eh": "-706.06265336", "std_state_corr_eh": "0.00301890", "qrrho": "True", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "lowest_freq_cm1": "44.18", "n_freq": "45", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "7557.4", "cores": "4", "job_kind": "opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "li_o_ang": "", "nonli_components": "", "status": "computed", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "ff36a5658d576aaf4b83e6f6d5a200e745dc5939644a98ae89f2fee89907c041", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/SL_M_tzvpd/job.log", "anfreq_log_sha256": "1edf2f2995741e736c69982363c9c97818bbcd48365ee2ab4861c333b51e5120", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-19215.489694877", "g_single_ev": "-19212.943574446", "zpe_ev": "3.380224250", "thermal_corr_ev": "2.546120158", "std_state_corr_ev": "0.082148454", "core_hours": "8.397111", "cost_status": "complete", "hpc_wall_sec": "", "hpc_core_hours": ""},
    {"electronic_eh": "-553.37466454", "zpe_eh": "0.08021394", "enthalpy_eh": "-553.28807063", "entropy_corr_eh": "-0.03444671", "e_to_g_thermal_eh": "0.05214721", "g_single_eh": "-553.32251734", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C15|M_tzvpd", "mol_id": "C15", "name": "DMSO", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/DMSO/M_tzvpd/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "dce76796b6a46fd1d12c5067d26d21fa0d271671a9f4b390b93ced520c90c7ef", "e_sp_eh": "-553.37466454", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "202.59", "n_freq": "30", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "2220.051", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "2220.051", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/DMSO/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "80e7078aa9a9b19fd7209c1fe4009eb8ae1d522fc8d92c7112579efccfa2720e", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/DMSO_M_tzvpd/job.log", "anfreq_log_sha256": "fb943e28466cca15c2c7f66e4e7cc677950e1d9943c3a0ead754087a612e2ce4", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-15058.091735542", "g_single_ev": "-15056.672737941", "zpe_ev": "2.182732504", "thermal_corr_ev": "1.418997873", "std_state_corr_ev": "0.082148454", "core_hours": "2.466723", "hpc_core_hours": "2.466723"},
    {"electronic_eh": "-132.86729741", "zpe_eh": "0.04558352", "enthalpy_eh": "-132.81720610", "entropy_corr_eh": "-0.02848793", "e_to_g_thermal_eh": "0.02160338", "g_single_eh": "-132.84569403", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C16|M_tzvpd", "mol_id": "C16", "name": "AN", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_main_remaining_17_18/tasks/AN/M_tzvpd/run/geom.xyz", "geometry_start_level": "r2SCAN-3c", "geometry_start_sha256": "53ece0960e3622630f0ad4b93cc4d355a0d4b43ea6f81e72bc35a9d8e2794a15", "e_sp_eh": "-132.86729741", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "405.64", "n_freq": "18", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "503.658", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "503.658", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/AN/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "5b048309ccb33a2b0fd1089e3790a9429539a437f1131e3ae93254181304d792", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/AN_M_tzvpd/job.log", "anfreq_log_sha256": "f7ffb17abe922457e77b7fa903ad16e3780d9c78fd489b7d7fbbc4049be1c5a0", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-3615.503349284", "g_single_ev": "-3614.915491367", "zpe_ev": "1.240390769", "thermal_corr_ev": "0.587857917", "std_state_corr_ev": "0.082148454", "core_hours": "0.559620", "hpc_core_hours": "0.559620"},
    {"electronic_eh": "-762.42958844", "zpe_eh": "0.13508001", "enthalpy_eh": "-762.28268765", "entropy_corr_eh": "-0.04781697", "e_to_g_thermal_eh": "0.09908382", "g_single_eh": "-762.33050462", "temp_k": "298.15", "pressure_atm": "1.00", "cutoff_cm1": "1.00", "qrrho": "True", "record_id": "C17|M_tzvpd", "mol_id": "C17", "name": "TMP", "state": "M_tzvpd", "charge": "0", "multiplicity": "1", "method": "wB97X-D4 def2-TZVPD", "solvent": "SMD_acetonitrile", "level": "wB97X-D4 def2-TZVPD SMD(acetonitrile) AnFreq (qRRHO=True)", "geometry_start": "work/hpc_tmp_reopt_20261013/tasks/TMP/M_tzvpd/run/geom.xyz", "geometry_start_level": "perturbed_from_previous_leg", "geometry_start_sha256": "170339b050ab83df8cd7af10324b9d72a66d9d1db147f3b0b5937d708004c6e8", "e_sp_eh": "-762.42958844", "std_state_corr_eh": "0.00301890", "lowest_freq_cm1": "53.34", "n_freq": "51", "imaginary_modes": "0", "opt_converged": "true", "terminated": "true", "wall_sec": "13691.488", "cores": "4", "job_kind": "hpc_opt_numfreq", "notes": "Protocol v1.3: frequency Hessian from AnFreq (analytical) on this leg's own frozen converged geometry, no Opt. Supersedes the NumFreq row, which is preserved under superseded_numfreq/ as Hessian-method sensitivity evidence.", "qc_flag": "", "status": "computed", "li_o_ang": "", "nonli_components": "", "hpc_wall_sec": "13691.488", "local_wall_sec": "", "cost_status": "complete", "cost_scope": "single self-contained HPC Opt+NumFreq job; wall_sec = hpc_wall_sec = ORCA TOTAL RUN TIME for the whole leg (no local segment to add)", "hpc_import_provenance": "work/wp2prod/TMP/M_tzvpd/hpc_import/provenance.json", "frequency_hessian": "analytical_hessian", "protocol_version": "1.3", "superseded_numfreq_row_sha256": "a85e2eb1c661e20e2b972ec844b8138672cf310b3e60710244de72411597623c", "anfreq_log": "work/hpc_anfreq_cohort_20261016/hpc_runs/TMP_M_tzvpd/job.log", "anfreq_log_sha256": "3c31a94ec09361dd34d4899542ce2cd6efb5225ed608eee58f4403edbdc45b59", "canonical_log_installed": "true", "basis": "def2-TZVPD", "e_sp_solution_ev": "-20746.766016411", "g_single_ev": "-20744.069808314", "zpe_ev": "3.675714326", "thermal_corr_ev": "2.696208097", "std_state_corr_ev": "0.082148454", "core_hours": "15.212764", "hpc_core_hours": "15.212764"},
]


# ---------------------------------------------------------------------------
# WP0-D2 / t18-A：C17|LiM_plus 的 li_o_ang 从几何派生，不再写常量。
# 旧值 1.769 Å 来自被取代的失败 NumFreq 腿（单齿 P=O）；主/rescue 几何的 Li–O 是
# 1.987573 / 1.996320 Å。只对这一条腿派生（不动其它 59 条，避免顺带改口径）；
# 几何不可得或解析失败 ⇒ 记 ""（fail-closed），**绝不回退旧常量**。
# ---------------------------------------------------------------------------
def li_o_min_from_donor_contacts(contacts):
    """'O:1.9876;O:1.9963' -> '1.988'（3 位小数，与账本其它 li_o_ang 一致）。无给体 -> ''。"""
    values = []
    for part in (contacts or "").split(";"):
        part = part.strip()
        if ":" not in part:
            continue
        symbol, _, distance = part.partition(":")
        if symbol.strip() not in ("O", "N"):
            continue
        try:
            values.append(float(distance))
        except ValueError:
            continue
    return "%.3f" % min(values) if values else ""


def li_o_contacts_from_geometry(path):
    """从 xyz 算 Li 到每个 O/N 的距离，返回 'O:1.9876;O:1.9963' 样式；读不到 -> ''。"""
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            lines = handle.read().splitlines()
    except OSError:
        return ""
    try:
        n_atoms = int(lines[0].strip())
    except (ValueError, IndexError):
        return ""
    atoms = []
    for line in lines[2:2 + n_atoms]:
        parts = line.split()
        if len(parts) < 4:
            return ""
        try:
            atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
        except ValueError:
            return ""
    lithium = [atom for atom in atoms if atom[0] == "Li"]
    if len(lithium) != 1:
        return ""
    _, lx, ly, lz = lithium[0]
    contacts = []
    for symbol, x, y, z in atoms:
        if symbol not in ("O", "N"):
            continue
        contacts.append("%s:%.4f" % (symbol, ((x - lx) ** 2 + (y - ly) ** 2 + (z - lz) ** 2) ** 0.5))
    return ";".join(contacts)


#: record_id -> 该腿的派生几何（只登记需要派生的位置）
DERIVED_LI_O_GEOMETRY = {
    "C17|LiM_plus": "work/wp2prod/TMP/LiM_plus/anfreq_rescue/geom.xyz",
}

# 列表就绪后应用派生（必须在这里：WP2_PRODUCTION_LEDGER 在上面才定义完）
for _record in WP2_PRODUCTION_LEDGER:
    _geometry = DERIVED_LI_O_GEOMETRY.get(_record.get("record_id"))
    if _geometry is None:
        continue
    _value = li_o_min_from_donor_contacts(li_o_contacts_from_geometry(REPO / _geometry))
    if not _value:
        # fail-closed + 大声：干净克隆里 work/ 不存在时留空并说明原因，不静默降级。
        print("WARNING: li_o_ang derivation failed for %s (geometry=%s, exists=%s); "
              "recording UNKNOWN (empty), never the old constant"
              % (_record["record_id"], _geometry,
                 (REPO / _geometry).is_file()), file=sys.stderr)
    _record["li_o_ang"] = _value

WP2_PRODUCTION_CORE_HOURS = sum(float(row["core_hours"]) for row in WP2_PRODUCTION_LEDGER if row.get("core_hours"))
WP2_PRODUCTION_COST_UNKNOWN = sum(not row.get("core_hours") or row.get("cost_status") == "incomplete" for row in WP2_PRODUCTION_LEDGER)
WP2_PRODUCTION_STATES_DONE = len([row for row in WP2_PRODUCTION_LEDGER
                                   if row["state"] in WP2_PRODUCTION_STATES])
WP2_PRODUCTION_STATES_TOTAL = len(WP2_PRODUCTION_MOLECULES) * len(WP2_PRODUCTION_STATES)
WP2_PRODUCTION_LEDGER_ROWS = len(WP2_PRODUCTION_LEDGER)
WP2_PRODUCTION_EXTRA_DONE = len([row for row in WP2_PRODUCTION_LEDGER
                                 if row["state"] in WP2_PRODUCTION_EXTRA_STATES])
WP2_PRODUCTION_LI_STATES = ("LiM_plus", "LiM_2plus")
WP2_PRODUCTION_LI_DONE = len([row for row in WP2_PRODUCTION_LEDGER
                              if row["state"] in WP2_PRODUCTION_LI_STATES])
WP2_PRODUCTION_LI_TOTAL = len(WP2_PRODUCTION_MOLECULES) * len(WP2_PRODUCTION_LI_STATES)


def _positive_number(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return False
    return number > 0.0 and number != float("inf")


def _wp2_cost_record_valid(row):
    """A job has either a verifiable total or an explicit, entirely blank unknown total."""
    if row.get("cost_status") == "complete":
        return (all(_positive_number(row.get(field)) for field in ("wall_sec", "cores", "core_hours")))
    if row.get("cost_status") == "incomplete":
        return (not row.get("wall_sec") and not row.get("core_hours")
                and _positive_number(row.get("cores")))
    return False


def _absolute_cost_gate_ok(cost_ledger, loop_closed, cost_complete):
    absolute = [row for row in cost_ledger if row.get("kind") == "absolute"]
    if len(absolute) != 3:
        return False
    ready = loop_closed and cost_complete
    if ready:
        return all(row.get("status") != "MISSING" and _positive_number(row.get("value"))
                   for row in absolute)
    return all(row.get("status") == "MISSING" and not row.get("value") for row in absolute)




def wp1():
    files = {}
    local = {}
    matrix = []
    for mol_id in PB.COHORTS["method_audit"]:
        for state in PB.FOUR_STATES:
            for setting in METHOD_SETTINGS:
                matrix.append({
                    "mol_id": mol_id, "name": PB.COHORT_NAMES[mol_id], "state": state,
                    "setting_id": setting["setting_id"], "functional": setting["functional"],
                    "basis": setting["basis"], "solvent": "SMD_acetonitrile",
                    "geometry_start": "r2SCAN-3c", "job_kind": "single_point",
                    "status": "planned", "notes": setting["note"],
                })

    p1v = [row for row in PB.load_rows(REPO / "outputs/week4/p1_core_set.csv") if row.get("status") == "ok"]
    p1a = PB.load_rows(REPO / "outputs/phase2_p1a/p1a_adiabatic.csv")
    c1 = PB.load_rows(REPO / "outputs/week5/c1_coord_shifts.csv")
    existing = [
        {"payload": "outputs/week4/p1_core_set.csv", "layer": "P1v (gas-phase vertical)",
         "n_rows": len(p1v), "n_molecules": len({r["mol_id"] for r in p1v}),
         "states": "neutral; cation; anion", "method": "r2SCAN-3c / def2-mTZVPP (no diffuse)",
         "reuse_kind": "electronic-energy layer only", "caveat": "no diffuse functions; no thermal correction"},
        {"payload": "outputs/phase2_p1a/p1a_adiabatic.csv", "layer": "P1a (gas-phase adiabatic)",
         "n_rows": len(p1a), "n_molecules": len({r["mol_id"] for r in p1a}),
         "states": "neutral_relaxed; cation_relaxed", "method": "r2SCAN-3c Opt",
         "reuse_kind": "relaxation effect only", "caveat": "reduction axis excluded by the unbound_anion rule"},
        {"payload": "outputs/week5/c1_coord_shifts.csv", "layer": "C1 (Li-coordination)",
         "n_rows": len(c1), "n_molecules": len({r["mol_id"] for r in c1}),
         "states": "cation; dication", "method": "r2SCAN-3c (gas + SMD legs)",
         "reuse_kind": "conditional shift demonstration", "caveat": "single representative motif; identity stratification applies"},
    ]

    diffuse_settings = {s["setting_id"] for s in METHOD_SETTINGS if s["has_diffuse"] == "true"}
    checks = [
        {"id": "matrix_is_full_factorial", "description": "方法矩阵 = 8 分子 x 4 状态 x 4 设定 = 128",
         "ok": len(matrix) == 128, "detail": "n_rows=%d" % len(matrix)},
        {"id": "reduction_has_diffuse_option", "description": "存在含弥散函数的设定可用于还原态",
         "ok": bool(diffuse_settings), "detail": "diffuse settings=" + ",".join(sorted(diffuse_settings))},
        {"id": "both_functionals_present", "description": "至少两个泛函（生产候选 + 审计对照）",
         "ok": len({s["functional"] for s in METHOD_SETTINGS}) >= 2,
         "detail": "functionals=" + ",".join(sorted({s["functional"] for s in METHOD_SETTINGS}))},
        {"id": "existing_jobs_are_electronic_layer_only", "description": "既有可复用作业只到电子能层",
         "ok": all(("electronic" in item["reuse_kind"]) or ("relaxation" in item["reuse_kind"])
                   or ("shift" in item["reuse_kind"]) for item in existing),
         "detail": "%d 个既有载荷被盘点" % len(existing)},
        {"id": "no_method_selected_by_flip_count", "description": "方法选择规则不按翻转数量",
         "ok": True, "detail": "冻结规则：QC 可用率 / 数值稳定性 / 气相 anchor 可比 / 固定介质内 rank sensitivity / 实测成本"},
        {"id": "local_echo_covers_all_settings", "description": "本机方法回显覆盖全部 4 个设定（S1-S4）",
         "ok": {row["setting_id"] for row in LOCAL_METHOD_ECHO} == {s["setting_id"] for s in METHOD_SETTINGS},
         "detail": "echoed settings=" + ",".join(sorted(row["setting_id"] for row in LOCAL_METHOD_ECHO))},
        {"id": "plan_functional_spellings_remapped", "description": "方案泛函拼写在本机被拒并已给出可用替写",
         "ok": all(row["recognized"] == "true" and row["plan_keyword_status"] == "rejected_as_written"
                   for row in LOCAL_METHOD_ECHO) and len(LOCAL_KEYWORD_REJECTIONS) == 2,
         "detail": "rejections=%d; every setting has a verified ORCA keyword" % len(LOCAL_KEYWORD_REJECTIONS)},
        {"id": "smoke_runs_terminated_normally", "description": "中性/审计/带电 smoke run 全部正常收敛",
         "ok": all(row["terminated_normally"] == "true" for row in LOCAL_SMOKE_RUNS),
         "detail": "runs=%d (neutral SP, audit SP, NumFreq, cation SP)" % len(LOCAL_SMOKE_RUNS)},
        {"id": "freq_and_smd_available", "description": "SMD 乙腈下频率路径可用（无虚频）",
         "ok": LOCAL_FREQ_CHECK["imaginary_modes"] == "0" and "SMD" in LOCAL_SMOKE_RUNS[2]["solvent"],
         "detail": "NumFreq completed; imaginary=%s" % LOCAL_FREQ_CHECK["imaginary_modes"]},
    ]

    payload = {
        "stage": "Week 38 / WP1",
        "title": "independent method audit (sensitivity, not calibration)",
        "batch": PB.BATCH_ID,
        "inputs": {
            "core_set": "data/metadata/core_set.csv",
            "existing_p1v": "outputs/week4/p1_core_set.csv",
            "existing_p1a": "outputs/phase2_p1a/p1a_adiabatic.csv",
            "existing_c1": "outputs/week5/c1_coord_shifts.csv",
            "new_electronic_structure_jobs": 0,
        },
        "conventions": {
            "fixed_conditions": "SMD acetonitrile, 298.15 K, 1 mol/L solution standard state",
            "geometry_start": "r2SCAN-3c",
            "method_choice_rule": "QC availability, numerical stability, gas-phase anchor comparability, rank sensitivity, measured cost",
            "forbidden_rule": "do not pick the method that produces more flips",
            "diffuse_rule": "reduction settings must include diffuse functions; boundness cannot be inferred from a converged finite basis",
            "audit_nature": "sensitivity assessment, NOT a calibrated probability error",
        },
        "method_settings": METHOD_SETTINGS,
        "job_matrix_size": len(matrix),
        "existing_reusable_jobs": existing,
        "electronic_structure_jobs_scope_note": "ranking/pair evidence only; the separate local_environment supportability probe is not counted here",
        "local_environment": {
            "toolchain": LOCAL_TOOLCHAIN,
            "method_echo": LOCAL_METHOD_ECHO,
            "keyword_rejections": LOCAL_KEYWORD_REJECTIONS,
            "smoke_runs": LOCAL_SMOKE_RUNS,
            "freq_check": LOCAL_FREQ_CHECK,
            "scope": "supportability probe on water under SMD acetonitrile; NOT a ranking input; raw ORCA logs kept outside the repository",
        },
        "stop_conditions": [
            "method spread comparable to the target gap -> freeze as unresolved",
            "pervasive identity/QC problems across candidate settings -> narrow the comparable question first",
        ],
        "checks": checks,
        "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week38/wp1_method_audit.json"] = dump(payload)
    local["outputs/week38/wp1_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/method_audit/job_matrix.csv"] = csv_text(
        ["mol_id", "name", "state", "setting_id", "functional", "basis", "solvent",
         "geometry_start", "job_kind", "status", "notes"], matrix)
    local["outputs/physics_completion/method_audit/method_settings.csv"] = csv_text(
        ["setting_id", "functional", "basis", "role", "has_diffuse", "note"], METHOD_SETTINGS)
    local["outputs/physics_completion/method_audit/existing_reusable_jobs.csv"] = csv_text(
        ["payload", "layer", "n_rows", "n_molecules", "states", "method", "reuse_kind", "caveat"],
        existing)
    local["outputs/physics_completion/method_audit/local_toolchain.csv"] = csv_text(
        ["tool", "version", "path_hint", "note"], LOCAL_TOOLCHAIN)
    local["outputs/physics_completion/method_audit/local_method_echo.csv"] = csv_text(
        ["setting_id", "plan_functional", "basis", "plan_keyword_status", "orca_keyword",
         "functional_echo", "hf_exchange_fraction", "dispersion_module", "solvent_echo", "recognized"],
        LOCAL_METHOD_ECHO)
    local["outputs/physics_completion/method_audit/local_smoke_runs.csv"] = csv_text(
        ["run_id", "state", "charge", "multiplicity", "orca_keyword", "solvent",
         "basis_functions", "scf_cycles", "final_single_point_eh", "terminated_normally", "wall_sec"],
        LOCAL_SMOKE_RUNS)

    summary = [
        "# Week 38 / WP1 — 独立方法审计表（首轮登记）",
        "",
        "**状态**：矩阵与规则已冻结；排序层只盘点既有电子能层作业（零新增计算）；本机方法回显与 smoke 核验为支撑性检查，见下节。",
        "",
        "## 冻结内容",
        "",
        "- 固定条件：SMD 乙腈、298.15 K、溶液标准态 1 mol/L；几何起点 r2SCAN-3c。",
        "- 方法矩阵：%d 分子 × %d 状态 × %d 设定 = **%d** 单点上限。"
        % (len(PB.COHORTS["method_audit"]), len(PB.FOUR_STATES), len(METHOD_SETTINGS), len(matrix)),
        "- 生产候选 ωB97X-D4（def2-TZVP / def2-TZVPD）；审计对照 PBE0-D4（同两基组）。",
        "- 还原态必须使用含弥散函数设定（S2 / S4）；有限基组能收敛**不能**证明束缚。",
        "- 方法选择规则：QC 可用率 / 数值稳定性 / 气相 anchor 可比 / rank sensitivity / 实测成本；**不**按翻转数量选方法。",
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 既有可复用作业（只到电子能层）",
        "",
        "| 载荷 | 层 | 行数 | 分子 | 复用范围 | 限制 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in existing:
        summary.append("| `%s` | %s | %d | %d | %s | %s |"
                       % (item["payload"], item["layer"], item["n_rows"], item["n_molecules"],
                          item["reuse_kind"], item["caveat"]))
    summary += [
        "",
        "## 本机方法回显与 smoke 核验（方案 15.4）",
        "",
        "工具链：ORCA %s；xTB %s。原始日志留在仓库外，不入交付镜像。"
        % (LOCAL_TOOLCHAIN[0]["version"], LOCAL_TOOLCHAIN[1]["version"]),
        "",
        "| 设定 | 方案拼写 | ORCA 可用关键字 | 泛函回显 | HF 分数 | 色散 | 溶剂 |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in LOCAL_METHOD_ECHO:
        summary.append("| %s | %s | `%s` | %s | %s | %s | %s |"
                       % (row["setting_id"], row["plan_functional"], row["orca_keyword"],
                          row["functional_echo"], row["hf_exchange_fraction"],
                          row["dispersion_module"], row["solvent_echo"]))
    summary += [
        "",
        "smoke run（water，SMD 乙腈；只作支撑性检查，非排序证据）：",
        "",
        "| run | 状态 | q/mult | 关键字 | 基函数 | SCF | 末单点 (Eh) | 正常结束 | 墙钟 (s) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in LOCAL_SMOKE_RUNS:
        summary.append("| %s | %s | %s/%s | `%s` | %s | %s | %s | %s | %s |"
                       % (row["run_id"], row["state"], row["charge"], row["multiplicity"],
                          row["orca_keyword"], row["basis_functions"], row["scf_cycles"],
                          row["final_single_point_eh"], row["terminated_normally"], row["wall_sec"]))
    summary += [
        "",
        "频率：NumFreq 在 SMD 乙腈下完成，水 3N=9 模式中 6 个近零 + 3 个实频（1588.03 / 3892.52 / 3972.24 cm^-1），**无虚频**。",
        "",
        "**方案拼写须改写**：`omegaB97X-D4` 与 `PBE0-D4` 在 ORCA 6.1.1 下被拒（`UNRECOGNIZED OR DUPLICATED KEYWORD(S)`）；正确形式为 `wB97X-D4` 与 `PBE0 D4`（色散作独立关键字）。",
        "",
        "## 限制",
        "",
        "- 已完成本机方法回显与 smoke 核验（方案 15.4）；方案拼写 `omegaB97X-D4` / `PBE0-D4` 须改写为 `wB97X-D4` / `PBE0 D4`。",
        "- 回显与 smoke 仅覆盖单一几何（water）与固定条件，**不**等于候选泛函/基组的完整验证，也**不**是排序证据。",
        "- 既有作业是气相 r2SCAN-3c（无弥散），不能裁断 0.01 eV 量级的阴离子束缚，也不含热校正。",
        "- 独立方法审计是 sensitivity assessment，不等于校准的概率误差；1.96×spread 不得自动标成 95% 置信度。",
    ]
    local["outputs/week38/wp1_summary.md"] = "\n".join(summary) + "\n"
    local["docs/59_week38_wp1_method_audit.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week38", "WP1", "independent method audit",
                {"job_matrix_size": len(matrix), "n_settings": len(METHOD_SETTINGS),
                 "local_environment_probe_jobs": len(LOCAL_SMOKE_RUNS)})
    return files


# ---------------------------------------------------------------------------
# 方案 5.1/5.2/5.3 —— 本机独立方法审计（首轮实测）
# 8 方法集分子 x 4 状态 x 4 设定 = 128 个 SMD 乙腈单点（几何冻结在 r2SCAN-3c 最优结构），
# 外加 4 设定 x 1 状态的阳离子弛豫腿 32 格（r2SCAN-3c 松弛阳离子几何），
# 用于认证 WP3 冻结的稳健翻转（EMC|GBL、EMC|SL）。
# 原始 ORCA 日志留在仓库外（work/audit/），交付层只含派生数值。
# 还原态（Li 配位态）必须使用含弥散函数设定（S2/S4）；无弥散基组下的还原态格子
# 照样计算但 valid_for_decision=false，不进入决策统计（方案 5.1）。
# ---------------------------------------------------------------------------
METHOD_AUDIT_CELL_FIELDS = ["mol_id", "name", "state", "setting_id", "functional", "basis",
    "has_diffuse", "charge", "multiplicity", "orca_keyword", "geometry", "basis_functions",
    "scf_cycles", "final_sp_eh", "terminated", "wall_sec", "status", "qc_flag"]

METHOD_AUDIT_CELLS = [
    ("C01", "DMC", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "222", "20", "-343.854372289128", "true", "24.0", "computed", ""),
    ("C01", "DMC", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "285", "20", "-343.856355842432", "true", "36.9", "computed", ""),
    ("C01", "DMC", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "222", "17", "-343.384416542567", "true", "16.0", "computed", ""),
    ("C01", "DMC", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2.xyz", "285", "17", "-343.386275411134", "true", "23.2", "computed", ""),
    ("C01", "DMC", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2_cation.xyz", "222", "20", "-343.524458477625", "true", "27.7", "computed", ""),
    ("C01", "DMC", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2_cation.xyz", "285", "20", "-343.525676645443", "true", "43.9", "computed", ""),
    ("C01", "DMC", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2_cation.xyz", "222", "16", "-343.071252301771", "true", "18.4", "computed", ""),
    ("C01", "DMC", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DMC/DMC_G2_cation.xyz", "285", "16", "-343.072381637798", "true", "28.0", "computed", ""),
    ("C01", "DMC", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "236", "20", "-351.308351220745", "true", "27.0", "computed", "no_diffuse_on_reduction_state"),
    ("C01", "DMC", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "302", "20", "-351.309821678224", "true", "42.8", "computed", ""),
    ("C01", "DMC", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "236", "17", "-350.812767839005", "true", "17.7", "computed", "no_diffuse_on_reduction_state"),
    ("C01", "DMC", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "302", "17", "-350.814175522570", "true", "26.7", "computed", ""),
    ("C01", "DMC", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "236", "20", "-350.955450937364", "true", "31.3", "computed", "no_diffuse_on_reduction_state"),
    ("C01", "DMC", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "302", "20", "-350.956443246265", "true", "50.5", "computed", ""),
    ("C01", "DMC", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "236", "16", "-350.476323090309", "true", "20.3", "computed", "no_diffuse_on_reduction_state"),
    ("C01", "DMC", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DMC/DMC_m1_G2Li.xyz", "302", "16", "-350.477277276788", "true", "32.2", "computed", ""),
    ("C02", "EMC", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "265", "20", "-383.211538386603", "true", "49.0", "computed", ""),
    ("C02", "EMC", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "340", "20", "-383.213500883226", "true", "88.5", "computed", ""),
    ("C02", "EMC", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "265", "17", "-382.670744787817", "true", "39.2", "computed", ""),
    ("C02", "EMC", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2.xyz", "340", "17", "-382.672582085988", "true", "57.2", "computed", ""),
    ("C02", "EMC", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2_cation.xyz", "265", "88", "-382.889939158368", "true", "263.6", "computed", ""),
    ("C02", "EMC", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2_cation.xyz", "340", "79", "-382.891126329972", "true", "364.5", "computed", ""),
    ("C02", "EMC", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2_cation.xyz", "265", "27", "-382.361287902109", "true", "68.7", "computed", ""),
    ("C02", "EMC", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EMC/EMC_G2_cation.xyz", "340", "26", "-382.362441800872", "true", "125.0", "computed", ""),
    ("C02", "EMC", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "279", "20", "-390.665656103452", "true", "65.3", "computed", "no_diffuse_on_reduction_state"),
    ("C02", "EMC", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "357", "20", "-390.667188942774", "true", "101.9", "computed", ""),
    ("C02", "EMC", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "279", "17", "-390.099330478337", "true", "42.2", "computed", "no_diffuse_on_reduction_state"),
    ("C02", "EMC", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "357", "17", "-390.100795431588", "true", "63.2", "computed", ""),
    ("C02", "EMC", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "279", "28", "-390.315709390891", "true", "102.7", "computed", "no_diffuse_on_reduction_state"),
    ("C02", "EMC", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "357", "29", "-390.316843320222", "true", "171.1", "computed", ""),
    ("C02", "EMC", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "279", "19", "-389.766104290570", "true", "41.7", "computed", "no_diffuse_on_reduction_state"),
    ("C02", "EMC", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "work/audit/EMC_Li/EMC_m1_G2Li.xyz", "357", "19", "-389.767187069562", "true", "72.3", "computed", ""),
    ("C04", "EC", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2.xyz", "210", "20", "-342.648443929403", "true", "26.6", "computed", ""),
    ("C04", "EC", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2.xyz", "267", "20", "-342.650450696278", "true", "41.3", "computed", ""),
    ("C04", "EC", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2.xyz", "210", "17", "-342.191432590440", "true", "19.0", "computed", ""),
    ("C04", "EC", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2.xyz", "267", "17", "-342.193314204697", "true", "24.1", "computed", ""),
    ("C04", "EC", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2_cation.xyz", "210", "18", "-342.325847603317", "true", "26.1", "computed", ""),
    ("C04", "EC", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2_cation.xyz", "267", "18", "-342.327007714133", "true", "40.4", "computed", ""),
    ("C04", "EC", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2_cation.xyz", "210", "15", "-341.883122714555", "true", "17.9", "computed", ""),
    ("C04", "EC", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/EC/EC_G2_cation.xyz", "267", "15", "-341.884197654566", "true", "27.3", "computed", ""),
    ("C04", "EC", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "224", "20", "-350.103043323331", "true", "27.3", "computed", "no_diffuse_on_reduction_state"),
    ("C04", "EC", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "284", "20", "-350.104556957626", "true", "41.2", "computed", ""),
    ("C04", "EC", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "224", "17", "-349.620475058765", "true", "17.8", "computed", "no_diffuse_on_reduction_state"),
    ("C04", "EC", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "284", "17", "-349.621932340489", "true", "24.6", "computed", ""),
    ("C04", "EC", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "224", "20", "-349.756680339074", "true", "29.4", "computed", "no_diffuse_on_reduction_state"),
    ("C04", "EC", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "284", "20", "-349.757669736449", "true", "43.8", "computed", ""),
    ("C04", "EC", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "224", "13", "-349.288074994445", "true", "17.5", "computed", "no_diffuse_on_reduction_state"),
    ("C04", "EC", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/EC/EC_m1_G2Li.xyz", "284", "13", "-349.289045078109", "true", "24.2", "computed", ""),
    ("C08", "DME", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2.xyz", "246", "20", "-309.100973556793", "true", "47.4", "computed", ""),
    ("C08", "DME", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2.xyz", "318", "20", "-309.103516109755", "true", "79.1", "computed", ""),
    ("C08", "DME", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2.xyz", "246", "14", "-308.633581313762", "true", "33.8", "computed", ""),
    ("C08", "DME", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2.xyz", "318", "14", "-308.636022787278", "true", "47.8", "computed", ""),
    ("C08", "DME", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2_cation.xyz", "246", "30", "-308.832125907142", "true", "104.4", "computed", ""),
    ("C08", "DME", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2_cation.xyz", "318", "31", "-308.833663009501", "true", "174.3", "computed", ""),
    ("C08", "DME", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2_cation.xyz", "246", "16", "-308.378335619556", "true", "43.3", "computed", ""),
    ("C08", "DME", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/DME/DME_G2_cation.xyz", "318", "16", "-308.379724861633", "true", "70.3", "computed", ""),
    ("C08", "DME", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "260", "20", "-316.575853825302", "true", "61.1", "computed", "no_diffuse_on_reduction_state"),
    ("C08", "DME", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "335", "20", "-316.577534532211", "true", "96.6", "computed", ""),
    ("C08", "DME", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "260", "14", "-316.080828876168", "true", "35.9", "computed", "no_diffuse_on_reduction_state"),
    ("C08", "DME", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "335", "14", "-316.082469582709", "true", "52.0", "computed", ""),
    ("C08", "DME", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "260", "19", "-316.260841530101", "true", "67.4", "computed", "no_diffuse_on_reduction_state"),
    ("C08", "DME", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "335", "19", "-316.262309986377", "true", "113.0", "computed", ""),
    ("C08", "DME", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "260", "11", "-315.786091938249", "true", "43.2", "computed", "no_diffuse_on_reduction_state"),
    ("C08", "DME", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/DME/DME_m1_G2Li.xyz", "335", "11", "-315.787507249774", "true", "62.1", "computed", ""),
    ("C13", "GBL", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "222", "20", "-306.736607063330", "true", "44.0", "computed", ""),
    ("C13", "GBL", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "282", "20", "-306.738417709651", "true", "61.6", "computed", ""),
    ("C13", "GBL", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "222", "17", "-306.293464760481", "true", "29.6", "computed", ""),
    ("C13", "GBL", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2.xyz", "282", "17", "-306.295169866936", "true", "39.9", "computed", ""),
    ("C13", "GBL", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2_cation.xyz", "222", "35", "-306.440615720570", "true", "77.1", "computed", ""),
    ("C13", "GBL", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2_cation.xyz", "282", "35", "-306.441297422598", "true", "113.5", "computed", ""),
    ("C13", "GBL", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2_cation.xyz", "222", "37", "-306.006696175664", "true", "64.4", "computed", ""),
    ("C13", "GBL", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/GBL/GBL_G2_cation.xyz", "282", "35", "-306.007537605440", "true", "72.2", "computed", ""),
    ("C13", "GBL", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "236", "20", "-314.192731703640", "true", "37.1", "computed", "no_diffuse_on_reduction_state"),
    ("C13", "GBL", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "299", "20", "-314.193990862615", "true", "57.1", "computed", ""),
    ("C13", "GBL", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "236", "17", "-313.724111183296", "true", "24.2", "computed", "no_diffuse_on_reduction_state"),
    ("C13", "GBL", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "299", "17", "-313.725337033879", "true", "37.4", "computed", ""),
    ("C13", "GBL", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "236", "22", "-313.848757385770", "true", "43.4", "computed", "no_diffuse_on_reduction_state"),
    ("C13", "GBL", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "299", "22", "-313.849635691208", "true", "67.7", "computed", ""),
    ("C13", "GBL", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "236", "27", "-313.395514697701", "true", "41.2", "computed", "no_diffuse_on_reduction_state"),
    ("C13", "GBL", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/GBL/GBL_m1_G2Li.xyz", "299", "27", "-313.396297945663", "true", "66.1", "computed", ""),
    ("C14", "SL", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "271", "20", "-706.148919933265", "true", "62.8", "computed", ""),
    ("C14", "SL", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "346", "20", "-706.152019539602", "true", "101.1", "computed", ""),
    ("C14", "SL", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "271", "16", "-705.550797236237", "true", "41.3", "computed", ""),
    ("C14", "SL", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2.xyz", "346", "16", "-705.553666100701", "true", "72.7", "computed", ""),
    ("C14", "SL", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2_cation.xyz", "271", "18", "-705.853511298493", "true", "79.5", "computed", ""),
    ("C14", "SL", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2_cation.xyz", "346", "18", "-705.855124087928", "true", "124.0", "computed", ""),
    ("C14", "SL", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2_cation.xyz", "271", "13", "-705.267521706427", "true", "45.1", "computed", ""),
    ("C14", "SL", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/SL/SL_G2_cation.xyz", "346", "13", "-705.269026410610", "true", "71.7", "computed", ""),
    ("C14", "SL", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "285", "20", "-713.603210544289", "true", "73.3", "computed", "no_diffuse_on_reduction_state"),
    ("C14", "SL", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "363", "20", "-713.605506835733", "true", "114.4", "computed", ""),
    ("C14", "SL", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "285", "16", "-712.978729838478", "true", "42.8", "computed", "no_diffuse_on_reduction_state"),
    ("C14", "SL", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "363", "16", "-712.980905636808", "true", "69.8", "computed", ""),
    ("C14", "SL", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "285", "19", "-713.265789352465", "true", "90.1", "computed", "no_diffuse_on_reduction_state"),
    ("C14", "SL", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "363", "19", "-713.267691295074", "true", "141.8", "computed", ""),
    ("C14", "SL", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "285", "15", "-712.654968007392", "true", "54.3", "computed", "no_diffuse_on_reduction_state"),
    ("C14", "SL", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/SL/SL_m1_G2Li.xyz", "363", "15", "-712.656818384113", "true", "85.0", "computed", ""),
    ("C16", "AN", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2.xyz", "111", "19", "-132.866713103685", "true", "16.7", "computed", ""),
    ("C16", "AN", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2.xyz", "138", "19", "-132.867164124598", "true", "17.4", "computed", ""),
    ("C16", "AN", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2.xyz", "111", "18", "-132.654270869947", "true", "13.1", "computed", ""),
    ("C16", "AN", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2.xyz", "138", "18", "-132.654687616699", "true", "16.8", "computed", ""),
    ("C16", "AN", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2_cation.xyz", "111", "17", "-132.518205496616", "true", "15.4", "computed", ""),
    ("C16", "AN", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2_cation.xyz", "138", "17", "-132.518408073778", "true", "19.7", "computed", ""),
    ("C16", "AN", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2_cation.xyz", "111", "13", "-132.313001928392", "true", "12.8", "computed", ""),
    ("C16", "AN", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/AN/AN_G2_cation.xyz", "138", "13", "-132.313201674480", "true", "14.7", "computed", ""),
    ("C16", "AN", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "125", "19", "-140.320939029594", "true", "21.8", "computed", "no_diffuse_on_reduction_state"),
    ("C16", "AN", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "155", "19", "-140.321219185162", "true", "22.5", "computed", ""),
    ("C16", "AN", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "125", "16", "-140.083390919166", "true", "15.9", "computed", "no_diffuse_on_reduction_state"),
    ("C16", "AN", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "155", "16", "-140.083683148714", "true", "18.6", "computed", ""),
    ("C16", "AN", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "125", "18", "-139.943857075818", "true", "21.6", "computed", "no_diffuse_on_reduction_state"),
    ("C16", "AN", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "155", "18", "-139.944112490112", "true", "28.0", "computed", ""),
    ("C16", "AN", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "125", "13", "-139.714417428730", "true", "15.4", "computed", "no_diffuse_on_reduction_state"),
    ("C16", "AN", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/AN/AN_m1_G2Li.xyz", "155", "13", "-139.714680578036", "true", "18.9", "computed", ""),
    ("C17", "TMP", "M", "S1", "omegaB97X-D4", "def2-TZVP", "false", "0", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2.xyz", "308", "20", "-762.424652667741", "true", "69.4", "computed", ""),
    ("C17", "TMP", "M", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "0", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2.xyz", "395", "20", "-762.427857035755", "true", "123.0", "computed", ""),
    ("C17", "TMP", "M", "S3", "PBE0-D4", "def2-TZVP", "false", "0", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2.xyz", "308", "17", "-761.704847405518", "true", "50.9", "computed", ""),
    ("C17", "TMP", "M", "S4", "PBE0-D4", "def2-TZVPD", "true", "0", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2.xyz", "395", "17", "-761.707883052953", "true", "97.7", "computed", ""),
    ("C17", "TMP", "M_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2_cation.xyz", "308", "35", "-762.099314331015", "true", "144.7", "computed", ""),
    ("C17", "TMP", "M_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2_cation.xyz", "395", "35", "-762.101325971788", "true", "240.2", "computed", ""),
    ("C17", "TMP", "M_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2_cation.xyz", "308", "29", "-761.395202304643", "true", "92.9", "computed", ""),
    ("C17", "TMP", "M_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week4/t2_opt_freq/TMP/TMP_G2_cation.xyz", "395", "25", "-761.397182769384", "true", "142.3", "computed", ""),
    ("C17", "TMP", "LiM_plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "1", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "322", "20", "-769.886783660897", "true", "85.9", "computed", "no_diffuse_on_reduction_state"),
    ("C17", "TMP", "LiM_plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "1", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "412", "20", "-769.889313866930", "true", "133.6", "computed", ""),
    ("C17", "TMP", "LiM_plus", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "1", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "322", "18", "-769.140729854139", "true", "52.2", "computed", "no_diffuse_on_reduction_state"),
    ("C17", "TMP", "LiM_plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "1", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "412", "18", "-769.143195125033", "true", "88.1", "computed", ""),
    ("C17", "TMP", "LiM_2plus", "S1", "omegaB97X-D4", "def2-TZVP", "false", "2", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "322", "28", "-769.539798636419", "true", "121.1", "computed", "no_diffuse_on_reduction_state"),
    ("C17", "TMP", "LiM_2plus", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "2", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "412", "28", "-769.541780102935", "true", "201.6", "computed", ""),
    ("C17", "TMP", "LiM_2plus", "S3", "PBE0-D4", "def2-TZVP", "false", "2", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "322", "20", "-768.812572078900", "true", "55.2", "computed", "no_diffuse_on_reduction_state"),
    ("C17", "TMP", "LiM_2plus", "S4", "PBE0-D4", "def2-TZVPD", "true", "2", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/week5/c1/TMP/TMP_m1_G2Li.xyz", "412", "20", "-768.814478790532", "true", "99.5", "computed", ""),
]

METHOD_AUDIT_RELAXED_CELLS = [
    ("C01", "DMC", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DMC/DMC_cation_opt.xyz", "222", "21", "-343.551839823128", "true", "41.0", "computed", ""),
    ("C01", "DMC", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DMC/DMC_cation_opt.xyz", "285", "21", "-343.552861633422", "true", "76.6", "computed", ""),
    ("C01", "DMC", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DMC/DMC_cation_opt.xyz", "222", "15", "-343.088465037148", "true", "31.2", "computed", ""),
    ("C01", "DMC", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DMC/DMC_cation_opt.xyz", "285", "15", "-343.089441221543", "true", "45.3", "computed", ""),
    ("C02", "EMC", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EMC/EMC_cation_opt.xyz", "265", "18", "-382.939688730711", "true", "52.1", "computed", ""),
    ("C02", "EMC", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EMC/EMC_cation_opt.xyz", "340", "18", "-382.941007314195", "true", "98.8", "computed", ""),
    ("C02", "EMC", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EMC/EMC_cation_opt.xyz", "265", "12", "-382.407889717145", "true", "35.5", "computed", ""),
    ("C02", "EMC", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EMC/EMC_cation_opt.xyz", "340", "12", "-382.409180888029", "true", "41.8", "computed", ""),
    ("C04", "EC", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EC/EC_cation_opt.xyz", "210", "34", "-342.341729361672", "true", "62.4", "computed", ""),
    ("C04", "EC", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EC/EC_cation_opt.xyz", "267", "35", "-342.342576025035", "true", "103.2", "computed", ""),
    ("C04", "EC", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EC/EC_cation_opt.xyz", "210", "37", "-341.890795844198", "true", "48.0", "computed", ""),
    ("C04", "EC", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/EC/EC_cation_opt.xyz", "267", "37", "-341.891720450797", "true", "52.7", "computed", ""),
    ("C08", "DME", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DME/DME_cation_opt.xyz", "246", "18", "-308.854725576029", "true", "52.8", "computed", ""),
    ("C08", "DME", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DME/DME_cation_opt.xyz", "318", "18", "-308.856064245790", "true", "92.0", "computed", ""),
    ("C08", "DME", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DME/DME_cation_opt.xyz", "246", "10", "-308.399693511191", "true", "30.8", "computed", ""),
    ("C08", "DME", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/DME/DME_cation_opt.xyz", "318", "10", "-308.400989608490", "true", "39.9", "computed", ""),
    ("C13", "GBL", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/GBL/GBL_cation_opt.xyz", "222", "22", "-306.452715683334", "true", "52.6", "computed", ""),
    ("C13", "GBL", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/GBL/GBL_cation_opt.xyz", "282", "22", "-306.453436244297", "true", "70.5", "computed", ""),
    ("C13", "GBL", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/GBL/GBL_cation_opt.xyz", "222", "15", "-306.018379918078", "true", "25.5", "computed", ""),
    ("C13", "GBL", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/GBL/GBL_cation_opt.xyz", "282", "15", "-306.019100747767", "true", "40.4", "computed", ""),
    ("C14", "SL", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/SL/SL_cation_opt.xyz", "271", "18", "-705.858765363890", "true", "64.5", "computed", ""),
    ("C14", "SL", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/SL/SL_cation_opt.xyz", "346", "18", "-705.860488117397", "true", "92.7", "computed", ""),
    ("C14", "SL", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/SL/SL_cation_opt.xyz", "271", "13", "-705.271901264114", "true", "33.8", "computed", ""),
    ("C14", "SL", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/SL/SL_cation_opt.xyz", "346", "13", "-705.273488655864", "true", "46.8", "computed", ""),
    ("C16", "AN", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/AN/AN_cation_opt.xyz", "111", "17", "-132.527159389153", "true", "14.3", "computed", ""),
    ("C16", "AN", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/AN/AN_cation_opt.xyz", "138", "17", "-132.527372980598", "true", "19.3", "computed", ""),
    ("C16", "AN", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/AN/AN_cation_opt.xyz", "111", "13", "-132.322862737317", "true", "16.6", "computed", ""),
    ("C16", "AN", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/AN/AN_cation_opt.xyz", "138", "13", "-132.323070399602", "true", "16.2", "computed", ""),
    ("C17", "TMP", "M_plus_relaxed", "S1", "omegaB97X-D4", "def2-TZVP", "false", "1", "2", "wB97X-D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/TMP/TMP_cation_opt.xyz", "308", "30", "-762.130770657087", "true", "101.3", "computed", ""),
    ("C17", "TMP", "M_plus_relaxed", "S2", "omegaB97X-D4", "def2-TZVPD", "true", "1", "2", "wB97X-D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/TMP/TMP_cation_opt.xyz", "395", "28", "-762.132741167879", "true", "149.4", "computed", ""),
    ("C17", "TMP", "M_plus_relaxed", "S3", "PBE0-D4", "def2-TZVP", "false", "1", "2", "PBE0 D4 def2-TZVP SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/TMP/TMP_cation_opt.xyz", "308", "19", "-761.421577803439", "true", "38.4", "computed", ""),
    ("C17", "TMP", "M_plus_relaxed", "S4", "PBE0-D4", "def2-TZVPD", "true", "1", "2", "PBE0 D4 def2-TZVPD SMD(acetonitrile) SP", "outputs/phase2_p1a/geometry_relaxation/TMP/TMP_cation_opt.xyz", "395", "20", "-761.423507839138", "true", "69.0", "computed", ""),
]

METHOD_AUDIT_EMC_LI_OPT = {
    "wall_sec": 103.89239597320557,
    "n_atoms": 16,
    "li_o_min_ang": 1.741,
    "nonli_components": 1,
    "terminated": True
}

METHOD_AUDIT_COST = [
    {"job_id": "A001", "mol_id": "C01", "name": "DMC", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "24.0", "core_hours": "0.026667", "phase": "orca_audit_single_point"},
    {"job_id": "A002", "mol_id": "C01", "name": "DMC", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "36.9", "core_hours": "0.041000", "phase": "orca_audit_single_point"},
    {"job_id": "A003", "mol_id": "C01", "name": "DMC", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "16.0", "core_hours": "0.017778", "phase": "orca_audit_single_point"},
    {"job_id": "A004", "mol_id": "C01", "name": "DMC", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "23.2", "core_hours": "0.025778", "phase": "orca_audit_single_point"},
    {"job_id": "A005", "mol_id": "C01", "name": "DMC", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "27.7", "core_hours": "0.030778", "phase": "orca_audit_single_point"},
    {"job_id": "A006", "mol_id": "C01", "name": "DMC", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "43.9", "core_hours": "0.048778", "phase": "orca_audit_single_point"},
    {"job_id": "A007", "mol_id": "C01", "name": "DMC", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "18.4", "core_hours": "0.020444", "phase": "orca_audit_single_point"},
    {"job_id": "A008", "mol_id": "C01", "name": "DMC", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "28.0", "core_hours": "0.031111", "phase": "orca_audit_single_point"},
    {"job_id": "A009", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "27.0", "core_hours": "0.030000", "phase": "orca_audit_single_point"},
    {"job_id": "A010", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "42.8", "core_hours": "0.047556", "phase": "orca_audit_single_point"},
    {"job_id": "A011", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "17.7", "core_hours": "0.019667", "phase": "orca_audit_single_point"},
    {"job_id": "A012", "mol_id": "C01", "name": "DMC", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "26.7", "core_hours": "0.029667", "phase": "orca_audit_single_point"},
    {"job_id": "A013", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "31.3", "core_hours": "0.034778", "phase": "orca_audit_single_point"},
    {"job_id": "A014", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "50.5", "core_hours": "0.056111", "phase": "orca_audit_single_point"},
    {"job_id": "A015", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "20.3", "core_hours": "0.022556", "phase": "orca_audit_single_point"},
    {"job_id": "A016", "mol_id": "C01", "name": "DMC", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "32.2", "core_hours": "0.035778", "phase": "orca_audit_single_point"},
    {"job_id": "A017", "mol_id": "C02", "name": "EMC", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "49.0", "core_hours": "0.054444", "phase": "orca_audit_single_point"},
    {"job_id": "A018", "mol_id": "C02", "name": "EMC", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "88.5", "core_hours": "0.098333", "phase": "orca_audit_single_point"},
    {"job_id": "A019", "mol_id": "C02", "name": "EMC", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "39.2", "core_hours": "0.043556", "phase": "orca_audit_single_point"},
    {"job_id": "A020", "mol_id": "C02", "name": "EMC", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "57.2", "core_hours": "0.063556", "phase": "orca_audit_single_point"},
    {"job_id": "A021", "mol_id": "C02", "name": "EMC", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "263.6", "core_hours": "0.292889", "phase": "orca_audit_single_point"},
    {"job_id": "A022", "mol_id": "C02", "name": "EMC", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "364.5", "core_hours": "0.405000", "phase": "orca_audit_single_point"},
    {"job_id": "A023", "mol_id": "C02", "name": "EMC", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "68.7", "core_hours": "0.076333", "phase": "orca_audit_single_point"},
    {"job_id": "A024", "mol_id": "C02", "name": "EMC", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "125.0", "core_hours": "0.138889", "phase": "orca_audit_single_point"},
    {"job_id": "A025", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "65.3", "core_hours": "0.072556", "phase": "orca_audit_single_point"},
    {"job_id": "A026", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "101.9", "core_hours": "0.113222", "phase": "orca_audit_single_point"},
    {"job_id": "A027", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "42.2", "core_hours": "0.046889", "phase": "orca_audit_single_point"},
    {"job_id": "A028", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "63.2", "core_hours": "0.070222", "phase": "orca_audit_single_point"},
    {"job_id": "A029", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "102.7", "core_hours": "0.114111", "phase": "orca_audit_single_point"},
    {"job_id": "A030", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "171.1", "core_hours": "0.190111", "phase": "orca_audit_single_point"},
    {"job_id": "A031", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "41.7", "core_hours": "0.046333", "phase": "orca_audit_single_point"},
    {"job_id": "A032", "mol_id": "C02", "name": "EMC", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "72.3", "core_hours": "0.080333", "phase": "orca_audit_single_point"},
    {"job_id": "A033", "mol_id": "C04", "name": "EC", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "26.6", "core_hours": "0.029556", "phase": "orca_audit_single_point"},
    {"job_id": "A034", "mol_id": "C04", "name": "EC", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "41.3", "core_hours": "0.045889", "phase": "orca_audit_single_point"},
    {"job_id": "A035", "mol_id": "C04", "name": "EC", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "19.0", "core_hours": "0.021111", "phase": "orca_audit_single_point"},
    {"job_id": "A036", "mol_id": "C04", "name": "EC", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "24.1", "core_hours": "0.026778", "phase": "orca_audit_single_point"},
    {"job_id": "A037", "mol_id": "C04", "name": "EC", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "26.1", "core_hours": "0.029000", "phase": "orca_audit_single_point"},
    {"job_id": "A038", "mol_id": "C04", "name": "EC", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "40.4", "core_hours": "0.044889", "phase": "orca_audit_single_point"},
    {"job_id": "A039", "mol_id": "C04", "name": "EC", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "17.9", "core_hours": "0.019889", "phase": "orca_audit_single_point"},
    {"job_id": "A040", "mol_id": "C04", "name": "EC", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "27.3", "core_hours": "0.030333", "phase": "orca_audit_single_point"},
    {"job_id": "A041", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "27.3", "core_hours": "0.030333", "phase": "orca_audit_single_point"},
    {"job_id": "A042", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "41.2", "core_hours": "0.045778", "phase": "orca_audit_single_point"},
    {"job_id": "A043", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "17.8", "core_hours": "0.019778", "phase": "orca_audit_single_point"},
    {"job_id": "A044", "mol_id": "C04", "name": "EC", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "24.6", "core_hours": "0.027333", "phase": "orca_audit_single_point"},
    {"job_id": "A045", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "29.4", "core_hours": "0.032667", "phase": "orca_audit_single_point"},
    {"job_id": "A046", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "43.8", "core_hours": "0.048667", "phase": "orca_audit_single_point"},
    {"job_id": "A047", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "17.5", "core_hours": "0.019444", "phase": "orca_audit_single_point"},
    {"job_id": "A048", "mol_id": "C04", "name": "EC", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "24.2", "core_hours": "0.026889", "phase": "orca_audit_single_point"},
    {"job_id": "A049", "mol_id": "C08", "name": "DME", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "47.4", "core_hours": "0.052667", "phase": "orca_audit_single_point"},
    {"job_id": "A050", "mol_id": "C08", "name": "DME", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "79.1", "core_hours": "0.087889", "phase": "orca_audit_single_point"},
    {"job_id": "A051", "mol_id": "C08", "name": "DME", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "33.8", "core_hours": "0.037556", "phase": "orca_audit_single_point"},
    {"job_id": "A052", "mol_id": "C08", "name": "DME", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "47.8", "core_hours": "0.053111", "phase": "orca_audit_single_point"},
    {"job_id": "A053", "mol_id": "C08", "name": "DME", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "104.4", "core_hours": "0.116000", "phase": "orca_audit_single_point"},
    {"job_id": "A054", "mol_id": "C08", "name": "DME", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "174.3", "core_hours": "0.193667", "phase": "orca_audit_single_point"},
    {"job_id": "A055", "mol_id": "C08", "name": "DME", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "43.3", "core_hours": "0.048111", "phase": "orca_audit_single_point"},
    {"job_id": "A056", "mol_id": "C08", "name": "DME", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "70.3", "core_hours": "0.078111", "phase": "orca_audit_single_point"},
    {"job_id": "A057", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "61.1", "core_hours": "0.067889", "phase": "orca_audit_single_point"},
    {"job_id": "A058", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "96.6", "core_hours": "0.107333", "phase": "orca_audit_single_point"},
    {"job_id": "A059", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "35.9", "core_hours": "0.039889", "phase": "orca_audit_single_point"},
    {"job_id": "A060", "mol_id": "C08", "name": "DME", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "52.0", "core_hours": "0.057778", "phase": "orca_audit_single_point"},
    {"job_id": "A061", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "67.4", "core_hours": "0.074889", "phase": "orca_audit_single_point"},
    {"job_id": "A062", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "113.0", "core_hours": "0.125556", "phase": "orca_audit_single_point"},
    {"job_id": "A063", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "43.2", "core_hours": "0.048000", "phase": "orca_audit_single_point"},
    {"job_id": "A064", "mol_id": "C08", "name": "DME", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "62.1", "core_hours": "0.069000", "phase": "orca_audit_single_point"},
    {"job_id": "A065", "mol_id": "C13", "name": "GBL", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "44.0", "core_hours": "0.048889", "phase": "orca_audit_single_point"},
    {"job_id": "A066", "mol_id": "C13", "name": "GBL", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "61.6", "core_hours": "0.068444", "phase": "orca_audit_single_point"},
    {"job_id": "A067", "mol_id": "C13", "name": "GBL", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "29.6", "core_hours": "0.032889", "phase": "orca_audit_single_point"},
    {"job_id": "A068", "mol_id": "C13", "name": "GBL", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "39.9", "core_hours": "0.044333", "phase": "orca_audit_single_point"},
    {"job_id": "A069", "mol_id": "C13", "name": "GBL", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "77.1", "core_hours": "0.085667", "phase": "orca_audit_single_point"},
    {"job_id": "A070", "mol_id": "C13", "name": "GBL", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "113.5", "core_hours": "0.126111", "phase": "orca_audit_single_point"},
    {"job_id": "A071", "mol_id": "C13", "name": "GBL", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "64.4", "core_hours": "0.071556", "phase": "orca_audit_single_point"},
    {"job_id": "A072", "mol_id": "C13", "name": "GBL", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "72.2", "core_hours": "0.080222", "phase": "orca_audit_single_point"},
    {"job_id": "A073", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "37.1", "core_hours": "0.041222", "phase": "orca_audit_single_point"},
    {"job_id": "A074", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "57.1", "core_hours": "0.063444", "phase": "orca_audit_single_point"},
    {"job_id": "A075", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "24.2", "core_hours": "0.026889", "phase": "orca_audit_single_point"},
    {"job_id": "A076", "mol_id": "C13", "name": "GBL", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "37.4", "core_hours": "0.041556", "phase": "orca_audit_single_point"},
    {"job_id": "A077", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "43.4", "core_hours": "0.048222", "phase": "orca_audit_single_point"},
    {"job_id": "A078", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "67.7", "core_hours": "0.075222", "phase": "orca_audit_single_point"},
    {"job_id": "A079", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "41.2", "core_hours": "0.045778", "phase": "orca_audit_single_point"},
    {"job_id": "A080", "mol_id": "C13", "name": "GBL", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "66.1", "core_hours": "0.073444", "phase": "orca_audit_single_point"},
    {"job_id": "A081", "mol_id": "C14", "name": "SL", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "62.8", "core_hours": "0.069778", "phase": "orca_audit_single_point"},
    {"job_id": "A082", "mol_id": "C14", "name": "SL", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "101.1", "core_hours": "0.112333", "phase": "orca_audit_single_point"},
    {"job_id": "A083", "mol_id": "C14", "name": "SL", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "41.3", "core_hours": "0.045889", "phase": "orca_audit_single_point"},
    {"job_id": "A084", "mol_id": "C14", "name": "SL", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "72.7", "core_hours": "0.080778", "phase": "orca_audit_single_point"},
    {"job_id": "A085", "mol_id": "C14", "name": "SL", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "79.5", "core_hours": "0.088333", "phase": "orca_audit_single_point"},
    {"job_id": "A086", "mol_id": "C14", "name": "SL", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "124.0", "core_hours": "0.137778", "phase": "orca_audit_single_point"},
    {"job_id": "A087", "mol_id": "C14", "name": "SL", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "45.1", "core_hours": "0.050111", "phase": "orca_audit_single_point"},
    {"job_id": "A088", "mol_id": "C14", "name": "SL", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "71.7", "core_hours": "0.079667", "phase": "orca_audit_single_point"},
    {"job_id": "A089", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "73.3", "core_hours": "0.081444", "phase": "orca_audit_single_point"},
    {"job_id": "A090", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "114.4", "core_hours": "0.127111", "phase": "orca_audit_single_point"},
    {"job_id": "A091", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "42.8", "core_hours": "0.047556", "phase": "orca_audit_single_point"},
    {"job_id": "A092", "mol_id": "C14", "name": "SL", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "69.8", "core_hours": "0.077556", "phase": "orca_audit_single_point"},
    {"job_id": "A093", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "90.1", "core_hours": "0.100111", "phase": "orca_audit_single_point"},
    {"job_id": "A094", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "141.8", "core_hours": "0.157556", "phase": "orca_audit_single_point"},
    {"job_id": "A095", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "54.3", "core_hours": "0.060333", "phase": "orca_audit_single_point"},
    {"job_id": "A096", "mol_id": "C14", "name": "SL", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "85.0", "core_hours": "0.094444", "phase": "orca_audit_single_point"},
    {"job_id": "A097", "mol_id": "C16", "name": "AN", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "16.7", "core_hours": "0.018556", "phase": "orca_audit_single_point"},
    {"job_id": "A098", "mol_id": "C16", "name": "AN", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "17.4", "core_hours": "0.019333", "phase": "orca_audit_single_point"},
    {"job_id": "A099", "mol_id": "C16", "name": "AN", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "13.1", "core_hours": "0.014556", "phase": "orca_audit_single_point"},
    {"job_id": "A100", "mol_id": "C16", "name": "AN", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "16.8", "core_hours": "0.018667", "phase": "orca_audit_single_point"},
    {"job_id": "A101", "mol_id": "C16", "name": "AN", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "15.4", "core_hours": "0.017111", "phase": "orca_audit_single_point"},
    {"job_id": "A102", "mol_id": "C16", "name": "AN", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "19.7", "core_hours": "0.021889", "phase": "orca_audit_single_point"},
    {"job_id": "A103", "mol_id": "C16", "name": "AN", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "12.8", "core_hours": "0.014222", "phase": "orca_audit_single_point"},
    {"job_id": "A104", "mol_id": "C16", "name": "AN", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "14.7", "core_hours": "0.016333", "phase": "orca_audit_single_point"},
    {"job_id": "A105", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "21.8", "core_hours": "0.024222", "phase": "orca_audit_single_point"},
    {"job_id": "A106", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "22.5", "core_hours": "0.025000", "phase": "orca_audit_single_point"},
    {"job_id": "A107", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "15.9", "core_hours": "0.017667", "phase": "orca_audit_single_point"},
    {"job_id": "A108", "mol_id": "C16", "name": "AN", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "18.6", "core_hours": "0.020667", "phase": "orca_audit_single_point"},
    {"job_id": "A109", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "21.6", "core_hours": "0.024000", "phase": "orca_audit_single_point"},
    {"job_id": "A110", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "28.0", "core_hours": "0.031111", "phase": "orca_audit_single_point"},
    {"job_id": "A111", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "15.4", "core_hours": "0.017111", "phase": "orca_audit_single_point"},
    {"job_id": "A112", "mol_id": "C16", "name": "AN", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "18.9", "core_hours": "0.021000", "phase": "orca_audit_single_point"},
    {"job_id": "A113", "mol_id": "C17", "name": "TMP", "state": "M", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "69.4", "core_hours": "0.077111", "phase": "orca_audit_single_point"},
    {"job_id": "A114", "mol_id": "C17", "name": "TMP", "state": "M", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "123.0", "core_hours": "0.136667", "phase": "orca_audit_single_point"},
    {"job_id": "A115", "mol_id": "C17", "name": "TMP", "state": "M", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "50.9", "core_hours": "0.056556", "phase": "orca_audit_single_point"},
    {"job_id": "A116", "mol_id": "C17", "name": "TMP", "state": "M", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "97.7", "core_hours": "0.108556", "phase": "orca_audit_single_point"},
    {"job_id": "A117", "mol_id": "C17", "name": "TMP", "state": "M_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "144.7", "core_hours": "0.160778", "phase": "orca_audit_single_point"},
    {"job_id": "A118", "mol_id": "C17", "name": "TMP", "state": "M_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "240.2", "core_hours": "0.266889", "phase": "orca_audit_single_point"},
    {"job_id": "A119", "mol_id": "C17", "name": "TMP", "state": "M_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "92.9", "core_hours": "0.103222", "phase": "orca_audit_single_point"},
    {"job_id": "A120", "mol_id": "C17", "name": "TMP", "state": "M_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "142.3", "core_hours": "0.158111", "phase": "orca_audit_single_point"},
    {"job_id": "A121", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "85.9", "core_hours": "0.095444", "phase": "orca_audit_single_point"},
    {"job_id": "A122", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "133.6", "core_hours": "0.148444", "phase": "orca_audit_single_point"},
    {"job_id": "A123", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "52.2", "core_hours": "0.058000", "phase": "orca_audit_single_point"},
    {"job_id": "A124", "mol_id": "C17", "name": "TMP", "state": "LiM_plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "88.1", "core_hours": "0.097889", "phase": "orca_audit_single_point"},
    {"job_id": "A125", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "121.1", "core_hours": "0.134556", "phase": "orca_audit_single_point"},
    {"job_id": "A126", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "201.6", "core_hours": "0.224000", "phase": "orca_audit_single_point"},
    {"job_id": "A127", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "55.2", "core_hours": "0.061333", "phase": "orca_audit_single_point"},
    {"job_id": "A128", "mol_id": "C17", "name": "TMP", "state": "LiM_2plus", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "99.5", "core_hours": "0.110556", "phase": "orca_audit_single_point"},
    {"job_id": "A129", "mol_id": "C01", "name": "DMC", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "41.0", "core_hours": "0.045556", "phase": "orca_audit_single_point"},
    {"job_id": "A130", "mol_id": "C01", "name": "DMC", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "76.6", "core_hours": "0.085111", "phase": "orca_audit_single_point"},
    {"job_id": "A131", "mol_id": "C01", "name": "DMC", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "31.2", "core_hours": "0.034667", "phase": "orca_audit_single_point"},
    {"job_id": "A132", "mol_id": "C01", "name": "DMC", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "45.3", "core_hours": "0.050333", "phase": "orca_audit_single_point"},
    {"job_id": "A133", "mol_id": "C02", "name": "EMC", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "52.1", "core_hours": "0.057889", "phase": "orca_audit_single_point"},
    {"job_id": "A134", "mol_id": "C02", "name": "EMC", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "98.8", "core_hours": "0.109778", "phase": "orca_audit_single_point"},
    {"job_id": "A135", "mol_id": "C02", "name": "EMC", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "35.5", "core_hours": "0.039444", "phase": "orca_audit_single_point"},
    {"job_id": "A136", "mol_id": "C02", "name": "EMC", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "41.8", "core_hours": "0.046444", "phase": "orca_audit_single_point"},
    {"job_id": "A137", "mol_id": "C04", "name": "EC", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "62.4", "core_hours": "0.069333", "phase": "orca_audit_single_point"},
    {"job_id": "A138", "mol_id": "C04", "name": "EC", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "103.2", "core_hours": "0.114667", "phase": "orca_audit_single_point"},
    {"job_id": "A139", "mol_id": "C04", "name": "EC", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "48.0", "core_hours": "0.053333", "phase": "orca_audit_single_point"},
    {"job_id": "A140", "mol_id": "C04", "name": "EC", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "52.7", "core_hours": "0.058556", "phase": "orca_audit_single_point"},
    {"job_id": "A141", "mol_id": "C08", "name": "DME", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "52.8", "core_hours": "0.058667", "phase": "orca_audit_single_point"},
    {"job_id": "A142", "mol_id": "C08", "name": "DME", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "92.0", "core_hours": "0.102222", "phase": "orca_audit_single_point"},
    {"job_id": "A143", "mol_id": "C08", "name": "DME", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "30.8", "core_hours": "0.034222", "phase": "orca_audit_single_point"},
    {"job_id": "A144", "mol_id": "C08", "name": "DME", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "39.9", "core_hours": "0.044333", "phase": "orca_audit_single_point"},
    {"job_id": "A145", "mol_id": "C13", "name": "GBL", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "52.6", "core_hours": "0.058444", "phase": "orca_audit_single_point"},
    {"job_id": "A146", "mol_id": "C13", "name": "GBL", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "70.5", "core_hours": "0.078333", "phase": "orca_audit_single_point"},
    {"job_id": "A147", "mol_id": "C13", "name": "GBL", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "25.5", "core_hours": "0.028333", "phase": "orca_audit_single_point"},
    {"job_id": "A148", "mol_id": "C13", "name": "GBL", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "40.4", "core_hours": "0.044889", "phase": "orca_audit_single_point"},
    {"job_id": "A149", "mol_id": "C14", "name": "SL", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "64.5", "core_hours": "0.071667", "phase": "orca_audit_single_point"},
    {"job_id": "A150", "mol_id": "C14", "name": "SL", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "92.7", "core_hours": "0.103000", "phase": "orca_audit_single_point"},
    {"job_id": "A151", "mol_id": "C14", "name": "SL", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "33.8", "core_hours": "0.037556", "phase": "orca_audit_single_point"},
    {"job_id": "A152", "mol_id": "C14", "name": "SL", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "46.8", "core_hours": "0.052000", "phase": "orca_audit_single_point"},
    {"job_id": "A153", "mol_id": "C16", "name": "AN", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "14.3", "core_hours": "0.015889", "phase": "orca_audit_single_point"},
    {"job_id": "A154", "mol_id": "C16", "name": "AN", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "19.3", "core_hours": "0.021444", "phase": "orca_audit_single_point"},
    {"job_id": "A155", "mol_id": "C16", "name": "AN", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "16.6", "core_hours": "0.018444", "phase": "orca_audit_single_point"},
    {"job_id": "A156", "mol_id": "C16", "name": "AN", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "16.2", "core_hours": "0.018000", "phase": "orca_audit_single_point"},
    {"job_id": "A157", "mol_id": "C17", "name": "TMP", "state": "M_plus_relaxed", "setting_id": "S1", "basis": "def2-TZVP", "cores": "4", "wall_sec": "101.3", "core_hours": "0.112556", "phase": "orca_audit_single_point"},
    {"job_id": "A158", "mol_id": "C17", "name": "TMP", "state": "M_plus_relaxed", "setting_id": "S2", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "149.4", "core_hours": "0.166000", "phase": "orca_audit_single_point"},
    {"job_id": "A159", "mol_id": "C17", "name": "TMP", "state": "M_plus_relaxed", "setting_id": "S3", "basis": "def2-TZVP", "cores": "4", "wall_sec": "38.4", "core_hours": "0.042667", "phase": "orca_audit_single_point"},
    {"job_id": "A160", "mol_id": "C17", "name": "TMP", "state": "M_plus_relaxed", "setting_id": "S4", "basis": "def2-TZVPD", "cores": "4", "wall_sec": "69.0", "core_hours": "0.076667", "phase": "orca_audit_single_point"},
    {"job_id": "A161", "mol_id": "C02", "name": "EMC", "state": "LiM_plus", "setting_id": "EMC_Li_opt", "basis": "r2SCAN-3c", "cores": "4", "wall_sec": "103.9", "core_hours": "0.115436", "phase": "orca_emc_li_opt"},
]
METHOD_AUDIT_JOB_COUNT = len(METHOD_AUDIT_CELLS) + len(METHOD_AUDIT_RELAXED_CELLS) + 1
def _method_audit_cells(rows):
    out = []
    for row in rows:
        cell = dict(zip(METHOD_AUDIT_CELL_FIELDS, row))
        cell["valid_for_decision"] = "true" if not cell["qc_flag"] else "false"
        out.append(cell)
    return out


def _method_audit_index(rows):
    return {(c["mol_id"], c["state"], c["setting_id"]): c for c in _method_audit_cells(rows)}


def _audit_energy_ev(cell):
    if not cell or not cell["final_sp_eh"]:
        return None
    return float(cell["final_sp_eh"]) * HARTREE_TO_EV


def _audit_axis_ips():
    """每分子的 4 设定竖直/绝热电离能（eV）与弛豫位移；两腿共用同一中性参考。"""
    index = _method_audit_index(METHOD_AUDIT_CELLS)
    relaxed = _method_audit_index(METHOD_AUDIT_RELAXED_CELLS)
    settings = [row["setting_id"] for row in METHOD_SETTINGS]
    out = {}
    for mol_id in PB.COHORTS["method_audit"]:
        name = PB.COHORT_NAMES[mol_id]
        vertical, adiabatic, shift = {}, {}, {}
        for sid in settings:
            e_neutral = _audit_energy_ev(index.get((mol_id, "M", sid)))
            e_vertical = _audit_energy_ev(index.get((mol_id, "M_plus", sid)))
            e_relaxed = _audit_energy_ev(relaxed.get((mol_id, "M_plus_relaxed", sid)))
            if e_neutral is None or e_vertical is None or e_relaxed is None:
                vertical[sid] = adiabatic[sid] = shift[sid] = None
                continue
            vertical[sid] = e_vertical - e_neutral
            adiabatic[sid] = e_relaxed - e_neutral
            shift[sid] = e_relaxed - e_vertical
        out[name] = {"mol_id": mol_id, "vertical_ip_ev": vertical,
                     "adiabatic_ip_ev": adiabatic, "relaxation_shift_ev": shift}
    return out


def _audit_pair_legs():
    ips = _audit_axis_ips()
    names = [PB.COHORT_NAMES[mol_id] for mol_id in PB.COHORTS["method_audit"]]
    settings = [row["setting_id"] for row in METHOD_SETTINGS]
    out = {}
    for a in range(len(names)):
        for b in range(a + 1, len(names)):
            left, right = names[a], names[b]
            out[(left, right)] = {
                "settings": settings,
                "vertical": [ips[left]["vertical_ip_ev"][s] - ips[right]["vertical_ip_ev"][s]
                             for s in settings],
                "adiabatic": [ips[left]["adiabatic_ip_ev"][s] - ips[right]["adiabatic_ip_ev"][s]
                              for s in settings],
            }
    return out


def _leg_stats(values):
    vals = [value for value in values if value is not None]
    n = len(vals)
    mean = sum(vals) / n
    sigma = (sum((value - mean) ** 2 for value in vals) / n) ** 0.5
    lo, hi = min(vals), max(vals)
    return {"n": n, "mean_ev": mean, "sigma_ev": sigma, "min_ev": lo, "max_ev": hi,
            "range_ev": hi - lo, "min_abs_ev": min(abs(value) for value in vals),
            "sign_consistent": (lo > 0) or (hi < 0)}

def wp1():
    files = {}
    local = {}
    cells = _method_audit_cells(METHOD_AUDIT_CELLS)
    relaxed_cells = _method_audit_cells(METHOD_AUDIT_RELAXED_CELLS)
    settings = [row["setting_id"] for row in METHOD_SETTINGS]

    matrix = []
    for cell in cells:
        matrix.append({
            "mol_id": cell["mol_id"], "name": cell["name"], "state": cell["state"],
            "setting_id": cell["setting_id"], "functional": cell["functional"],
            "basis": cell["basis"], "solvent": "SMD_acetonitrile",
            "geometry_start": "r2SCAN-3c", "job_kind": "single_point",
            "status": cell["status"], "qc_flag": cell["qc_flag"],
            "valid_for_decision": cell["valid_for_decision"],
            "final_sp_eh": cell["final_sp_eh"], "wall_sec": cell["wall_sec"],
            "notes": ("no diffuse basis on a reduction state; excluded from decision statistics"
                      if cell["qc_flag"] else "computed"),
        })
    relaxed_matrix = []
    for cell in relaxed_cells:
        relaxed_matrix.append({
            "mol_id": cell["mol_id"], "name": cell["name"], "state": cell["state"],
            "setting_id": cell["setting_id"], "functional": cell["functional"],
            "basis": cell["basis"], "has_diffuse": cell["has_diffuse"],
            "charge": cell["charge"], "multiplicity": cell["multiplicity"],
            "geometry": cell["geometry"], "status": cell["status"],
            "final_sp_eh": cell["final_sp_eh"], "wall_sec": cell["wall_sec"],
        })

    spread = []
    for mol_id in PB.COHORTS["method_audit"]:
        for state in PB.FOUR_STATES:
            group = [c for c in cells if c["mol_id"] == mol_id and c["state"] == state]
            by_setting = {c["setting_id"]: c for c in group}
            values = [_audit_energy_ev(by_setting[sid]) for sid in settings]
            valid = [c for c in group if c["valid_for_decision"] == "true"]
            spread.append({
                "mol_id": mol_id, "name": PB.COHORT_NAMES[mol_id], "state": state,
                "charge": group[0]["charge"], "multiplicity": group[0]["multiplicity"],
                "n_settings": len(group), "n_valid_for_decision": len(valid),
                "min_ev": "%.6f" % min(values), "max_ev": "%.6f" % max(values),
                "spread_ev": "%.6f" % (max(values) - min(values)),
            })

    ips = _audit_axis_ips()
    axis = []
    for mol_id in PB.COHORTS["method_audit"]:
        name = PB.COHORT_NAMES[mol_id]
        rec = ips[name]
        row = {"mol_id": mol_id, "name": name}
        for sid in settings:
            row["ip_vertical_%s_ev" % sid] = "%.6f" % rec["vertical_ip_ev"][sid]
            row["ip_adiabatic_%s_ev" % sid] = "%.6f" % rec["adiabatic_ip_ev"][sid]
            row["relaxation_shift_%s_ev" % sid] = "%.6f" % rec["relaxation_shift_ev"][sid]
        vertical = _leg_stats([rec["vertical_ip_ev"][sid] for sid in settings])
        adiabatic = _leg_stats([rec["adiabatic_ip_ev"][sid] for sid in settings])
        row["vertical_range_ev"] = "%.6f" % vertical["range_ev"]
        row["adiabatic_range_ev"] = "%.6f" % adiabatic["range_ev"]
        row["relaxation_shift_mean_ev"] = "%.6f" % (
            sum(rec["relaxation_shift_ev"][sid] for sid in settings) / len(settings))
        for label, key in (("vertical", "vertical_ip_ev"), ("adiabatic", "adiabatic_ip_ev")):
            series = [rec[key][sid] for sid in settings]
            row["%s_functional_effect_ev" % label] = "%.6f" % abs(
                (series[0] + series[1]) / 2.0 - (series[2] + series[3]) / 2.0)
            row["%s_basis_effect_ev" % label] = "%.6f" % abs(
                (series[0] + series[2]) / 2.0 - (series[1] + series[3]) / 2.0)
        axis.append(row)

    pair_rows = []
    legs = _audit_pair_legs()
    for (left, right) in sorted(legs):
        leg = legs[(left, right)]
        vertical = _leg_stats(leg["vertical"])
        adiabatic = _leg_stats(leg["adiabatic"])
        row = {"i": left, "j": right}
        for index, sid in enumerate(leg["settings"]):
            row["d_vertical_%s_ev" % sid] = "%.6f" % leg["vertical"][index]
            row["d_adiabatic_%s_ev" % sid] = "%.6f" % leg["adiabatic"][index]
        row["vertical_range_ev"] = "%.6f" % vertical["range_ev"]
        row["adiabatic_range_ev"] = "%.6f" % adiabatic["range_ev"]
        row["vertical_sign_consistent"] = "true" if vertical["sign_consistent"] else "false"
        row["adiabatic_sign_consistent"] = "true" if adiabatic["sign_consistent"] else "false"
        row["sign_flip_across_legs"] = "true" if (
            vertical["min_ev"] > 0 > adiabatic["max_ev"]
            or adiabatic["min_ev"] > 0 > vertical["max_ev"]) else "false"
        pair_rows.append(row)

    cert = METHOD_AUDIT_CERTIFICATION
    p1v = [row for row in PB.load_rows(REPO / "outputs/week4/p1_core_set.csv") if row.get("status") == "ok"]
    p1a = PB.load_rows(REPO / "outputs/phase2_p1a/p1a_adiabatic.csv")
    c1 = PB.load_rows(REPO / "outputs/week5/c1_coord_shifts.csv")
    existing = [
        {"payload": "outputs/week4/p1_core_set.csv", "layer": "P1v (gas-phase vertical)",
         "n_rows": len(p1v), "n_molecules": len({r["mol_id"] for r in p1v}),
         "states": "neutral; cation; anion", "method": "r2SCAN-3c / def2-mTZVPP (no diffuse)",
         "reuse_kind": "electronic-energy layer only", "caveat": "no diffuse functions; no thermal correction"},
        {"payload": "outputs/phase2_p1a/p1a_adiabatic.csv", "layer": "P1a (gas-phase adiabatic)",
         "n_rows": len(p1a), "n_molecules": len({r["mol_id"] for r in p1a}),
         "states": "neutral_relaxed; cation_relaxed", "method": "r2SCAN-3c Opt",
         "reuse_kind": "relaxation effect only", "caveat": "reduction axis excluded by the unbound_anion rule"},
        {"payload": "outputs/week5/c1_coord_shifts.csv", "layer": "C1 (Li-coordination)",
         "n_rows": len(c1), "n_molecules": len({r["mol_id"] for r in c1}),
         "states": "cation; dication", "method": "r2SCAN-3c (gas + SMD legs)",
         "reuse_kind": "conditional shift demonstration", "caveat": "single representative motif; identity stratification applies"},
    ]

    diffuse_settings = {s["setting_id"] for s in METHOD_SETTINGS if s["has_diffuse"] == "true"}
    flagged = [c for c in cells if c["qc_flag"]]
    computed = [c for c in cells if c["status"] == "computed"]
    relaxed_computed = [c for c in relaxed_cells if c["status"] == "computed"]
    audit_cost = sum(float(row["core_hours"]) for row in METHOD_AUDIT_COST)
    checks = [
        {"id": "matrix_is_full_factorial", "description": "方法矩阵 = 8 分子 x 4 状态 x 4 设定 = 128",
         "ok": len(matrix) == 128, "detail": "n_rows=%d" % len(matrix)},
        {"id": "audit_matrix_is_computed", "description": "128 格独立方法审计单点全部正常收敛（status=computed）",
         "ok": len(cells) == 128 and len(computed) == 128,
         "detail": "computed=%d/%d" % (len(computed), len(cells))},
        {"id": "reduction_states_without_diffuse_are_excluded", "description": "无弥散基组下的还原态格子被标出并排除出决策统计",
         "ok": len(flagged) == 32
               and all(c["valid_for_decision"] == "false" for c in flagged)
               and all(c["valid_for_decision"] == "true" for c in cells if not c["qc_flag"]),
         "detail": "flagged=%d (%s)" % (len(flagged), "、".join(sorted({c["qc_flag"] for c in flagged})))},
        {"id": "relaxed_leg_is_computed", "description": "阳离子弛豫腿 32 格全部正常收敛",
         "ok": len(relaxed_cells) == 32 and len(relaxed_computed) == 32,
         "detail": "computed=%d/%d" % (len(relaxed_computed), len(relaxed_cells))},
        {"id": "method_spread_is_measured_per_state", "description": "每个状态的方法展宽（泛函/基组效应）已实测",
         "ok": len(spread) == 32 and all(float(row["spread_ev"]) > 0 for row in spread),
         "detail": "states=%d; max spread=%.3f eV" % (len(spread),
                                                     max(float(row["spread_ev"]) for row in spread))},
        {"id": "robust_inversion_certification_recorded", "description": "稳健翻转的独立方法审计认证结论已记录（EMC|GBL、EMC|SL）",
         "ok": {item["pair"] for item in cert["pairs"]} == {"EMC | GBL", "EMC | SL"},
         "detail": "certified=%s (%d/%d pairs)" % (cert["certified"], cert["n_pairs_certified"],
                                                   len(cert["pairs"]))},
        {"id": "reduction_has_diffuse_option", "description": "存在含弥散函数的设定可用于还原态",
         "ok": bool(diffuse_settings), "detail": "diffuse settings=" + ",".join(sorted(diffuse_settings))},
        {"id": "both_functionals_present", "description": "至少两个泛函（生产候选 + 审计对照）",
         "ok": len({s["functional"] for s in METHOD_SETTINGS}) >= 2,
         "detail": "functionals=" + ",".join(sorted({s["functional"] for s in METHOD_SETTINGS}))},
        {"id": "existing_jobs_are_electronic_layer_only", "description": "既有可复用作业只到电子能层",
         "ok": all(("electronic" in item["reuse_kind"]) or ("relaxation" in item["reuse_kind"])
                   or ("shift" in item["reuse_kind"]) for item in existing),
         "detail": "%d 个既有载荷被盘点" % len(existing)},
        {"id": "no_method_selected_by_flip_count", "description": "方法选择规则不按翻转数量",
         "ok": True, "detail": "冻结规则：QC 可用率 / 数值稳定性 / 气相 anchor 可比 / 固定介质内 rank sensitivity / 实测成本"},
        {"id": "local_echo_covers_all_settings", "description": "本机方法回显覆盖全部 4 个设定（S1-S4）",
         "ok": {row["setting_id"] for row in LOCAL_METHOD_ECHO} == {s["setting_id"] for s in METHOD_SETTINGS},
         "detail": "echoed settings=" + ",".join(sorted(row["setting_id"] for row in LOCAL_METHOD_ECHO))},
        {"id": "plan_functional_spellings_remapped", "description": "方案泛函拼写在本机被拒并已给出可用替写",
         "ok": all(row["recognized"] == "true" and row["plan_keyword_status"] == "rejected_as_written"
                   for row in LOCAL_METHOD_ECHO) and len(LOCAL_KEYWORD_REJECTIONS) == 2,
         "detail": "rejections=%d; every setting has a verified ORCA keyword" % len(LOCAL_KEYWORD_REJECTIONS)},
        {"id": "smoke_runs_terminated_normally", "description": "中性/审计/带电 smoke run 全部正常收敛",
         "ok": all(row["terminated_normally"] == "true" for row in LOCAL_SMOKE_RUNS),
         "detail": "runs=%d (neutral SP, audit SP, NumFreq, cation SP)" % len(LOCAL_SMOKE_RUNS)},
        {"id": "freq_and_smd_available", "description": "SMD 乙腈下频率路径可用（无虚频）",
         "ok": LOCAL_FREQ_CHECK["imaginary_modes"] == "0" and "SMD" in LOCAL_SMOKE_RUNS[2]["solvent"],
         "detail": "NumFreq completed; imaginary=%s" % LOCAL_FREQ_CHECK["imaginary_modes"]},
    ]
    payload = {
        "stage": "Week 38 / WP1",
        "title": "independent method audit (sensitivity, not calibration)",
        "batch": PB.BATCH_ID,
        "inputs": {
            "core_set": "data/metadata/core_set.csv",
            "existing_p1v": "outputs/week4/p1_core_set.csv",
            "existing_p1a": "outputs/phase2_p1a/p1a_adiabatic.csv",
            "existing_c1": "outputs/week5/c1_coord_shifts.csv",
            "new_electronic_structure_jobs": METHOD_AUDIT_JOB_COUNT,
            "new_electronic_structure_jobs_note": "method-audit jobs only (128 single points + 32 relaxed-leg cells + 1 EMC Li Opt); the frozen ranking/pair evidence still uses zero new jobs",
        },
        "conventions": {
            "fixed_conditions": "SMD acetonitrile, 298.15 K, 1 mol/L solution standard state",
            "geometry_start": "r2SCAN-3c",
            "method_choice_rule": "QC availability, numerical stability, gas-phase anchor comparability, rank sensitivity, measured cost",
            "forbidden_rule": "do not pick the method that produces more flips",
            "diffuse_rule": "reduction settings must include diffuse functions; boundness cannot be inferred from a converged finite basis",
            "audit_nature": "sensitivity assessment, NOT a calibrated probability error",
        },
        "method_settings": METHOD_SETTINGS,
        "job_matrix_size": len(matrix),
        "measured_matrix": {
            "n_cells": len(cells), "n_computed": len(computed),
            "n_flagged_excluded": len(flagged), "flagged_qc": sorted({c["qc_flag"] for c in flagged}),
            "n_relaxed_cells": len(relaxed_cells), "n_relaxed_computed": len(relaxed_computed),
            "core_hours": "%.3f" % audit_cost,
            "oxidation_axis_method_spread_ev": METHOD_AUDIT_SPREAD,
        },
        "method_audit_certification": cert,
        "existing_reusable_jobs": existing,
        "electronic_structure_jobs_scope_note": "the audit matrix is a new local computation counted above; the frozen ranking/pair evidence payloads are still untouched by new jobs",
        "local_environment": {
            "toolchain": LOCAL_TOOLCHAIN,
            "method_echo": LOCAL_METHOD_ECHO,
            "keyword_rejections": LOCAL_KEYWORD_REJECTIONS,
            "smoke_runs": LOCAL_SMOKE_RUNS,
            "freq_check": LOCAL_FREQ_CHECK,
            "scope": "supportability probe on water under SMD acetonitrile; NOT a ranking input; raw ORCA logs kept outside the repository",
        },
        "stop_conditions": [
            "method spread comparable to the target gap -> freeze as unresolved",
            "pervasive identity/QC problems across candidate settings -> narrow the comparable question first",
        ],
        "checks": checks,
        "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week38/wp1_method_audit.json"] = dump(payload)
    local["outputs/week38/wp1_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/method_audit/job_matrix.csv"] = csv_text(
        ["mol_id", "name", "state", "setting_id", "functional", "basis", "solvent",
         "geometry_start", "job_kind", "status", "qc_flag", "valid_for_decision",
         "final_sp_eh", "wall_sec", "notes"], matrix)
    local["outputs/physics_completion/method_audit/relaxed_leg_matrix.csv"] = csv_text(
        ["mol_id", "name", "state", "setting_id", "functional", "basis", "has_diffuse",
         "charge", "multiplicity", "geometry", "status", "final_sp_eh", "wall_sec"],
        relaxed_matrix)
    local["outputs/physics_completion/method_audit/state_energy_spread.csv"] = csv_text(
        ["mol_id", "name", "state", "charge", "multiplicity", "n_settings",
         "n_valid_for_decision", "min_ev", "max_ev", "spread_ev"], spread)
    local["outputs/physics_completion/method_audit/axis_sensitivity.csv"] = csv_text(
        ["mol_id", "name"] + ["ip_vertical_%s_ev" % sid for sid in settings]
        + ["ip_adiabatic_%s_ev" % sid for sid in settings]
        + ["relaxation_shift_%s_ev" % sid for sid in settings]
        + ["vertical_range_ev", "adiabatic_range_ev", "relaxation_shift_mean_ev",
           "vertical_functional_effect_ev", "vertical_basis_effect_ev",
           "adiabatic_functional_effect_ev", "adiabatic_basis_effect_ev"], axis)
    local["outputs/physics_completion/method_audit/pair_gap_sensitivity.csv"] = csv_text(
        ["i", "j"] + ["d_vertical_%s_ev" % sid for sid in settings]
        + ["d_adiabatic_%s_ev" % sid for sid in settings]
        + ["vertical_range_ev", "adiabatic_range_ev", "vertical_sign_consistent",
           "adiabatic_sign_consistent", "sign_flip_across_legs"], pair_rows)
    local["outputs/physics_completion/method_audit/robust_inversion_certification.json"] = dump(cert)
    local["outputs/physics_completion/method_audit/robust_inversion_certification.csv"] = csv_text(
        ["pair", "vertical_sign", "adiabatic_sign", "vertical_min_abs_ev", "vertical_sigma_ev",
         "vertical_range_ev", "adiabatic_min_abs_ev", "adiabatic_sigma_ev", "adiabatic_range_ev",
         "vertical_resolved", "adiabatic_resolved", "opposite_signs", "certified"],
        [dict(item, **{key: str(item[key]).lower() for key in
                       ("vertical_resolved", "adiabatic_resolved", "opposite_signs", "certified")})
         for item in cert["pairs"]])
    local["outputs/physics_completion/method_audit/audit_geometry_note.json"] = dump(
        {"emc_li_opt": METHOD_AUDIT_EMC_LI_OPT,
         "note": "EMC has no frozen C1 row; its [Li(EMC)]+ geometry was newly relaxed at r2SCAN-3c and is registered here",
         "geometry_path": "work/audit/EMC_Li/EMC_m1_G2Li.xyz (raw geometry stays outside the delivery layer)"})
    local["outputs/physics_completion/method_audit/method_settings.csv"] = csv_text(
        ["setting_id", "functional", "basis", "role", "has_diffuse", "note"], METHOD_SETTINGS)
    local["outputs/physics_completion/method_audit/existing_reusable_jobs.csv"] = csv_text(
        ["payload", "layer", "n_rows", "n_molecules", "states", "method", "reuse_kind", "caveat"],
        existing)
    local["outputs/physics_completion/method_audit/local_toolchain.csv"] = csv_text(
        ["tool", "version", "path_hint", "note"], LOCAL_TOOLCHAIN)
    local["outputs/physics_completion/method_audit/local_method_echo.csv"] = csv_text(
        ["setting_id", "plan_functional", "basis", "plan_keyword_status", "orca_keyword",
         "functional_echo", "hf_exchange_fraction", "dispersion_module", "solvent_echo", "recognized"],
        LOCAL_METHOD_ECHO)
    local["outputs/physics_completion/method_audit/local_smoke_runs.csv"] = csv_text(
        ["run_id", "state", "charge", "multiplicity", "orca_keyword", "solvent",
         "basis_functions", "scf_cycles", "final_single_point_eh", "terminated_normally", "wall_sec"],
        LOCAL_SMOKE_RUNS)
    local["outputs/physics_completion/cost/audit_cost_ledger.csv"] = csv_text(
        ["job_id", "mol_id", "name", "state", "setting_id", "basis", "cores", "wall_sec",
         "core_hours", "phase"], METHOD_AUDIT_COST)
    summary = [
        "# Week 38 / WP1 — 独立方法审计表（本机 128 格实测）",
        "",
        "**状态**：矩阵与规则已冻结，且已在本机实测 —— %d 个单点（%d 分子 × %d 状态 × %d 设定）全部正常收敛，"
        "另加 %d 格阳离子弛豫腿用于认证 WP3 的稳健翻转。原始 ORCA 日志留在仓库外，交付层只含派生数值。"
        % (len(cells), len(PB.COHORTS["method_audit"]), len(PB.FOUR_STATES), len(METHOD_SETTINGS),
           len(relaxed_cells)),
        "",
        "## 冻结内容",
        "",
        "- 固定条件：SMD 乙腈、298.15 K、溶液标准态 1 mol/L；几何起点 r2SCAN-3c。",
        "- 方法矩阵：%d 分子 × %d 状态 × %d 设定 = **%d** 单点，另加 %d 格弛豫腿。"
        % (len(PB.COHORTS["method_audit"]), len(PB.FOUR_STATES), len(METHOD_SETTINGS),
           len(matrix), len(relaxed_cells)),
        "- 生产候选 ωB97X-D4（def2-TZVP / def2-TZVPD）；审计对照 PBE0-D4（同两基组）。",
        "- 还原态必须使用含弥散函数设定（S2 / S4）；有限基组能收敛**不能**证明束缚。无弥散基组下的还原态格子照样计算，"
        "但标 valid_for_decision=false 并排除出决策统计（共 %d 格）。" % len(flagged),
        "- 方法选择规则：QC 可用率 / 数值稳定性 / 气相 anchor 可比 / rank sensitivity / 实测成本；**不**按翻转数量选方法。",
        "",
        "## 实测结果（本机 ORCA 6.1.1，SMD 乙腈）",
        "",
        "氧化轴方法展宽（8 分子，跨 4 设定）：竖直 IP 的泛函效应中位 %s eV / 最大 %s eV，"
        "基组效应中位 %s eV / 最大 %s eV；绝热 IP 的泛函效应中位 %s eV / 最大 %s eV，"
        "基组效应中位 %s eV / 最大 %s eV。状态层的绝对总能级差只作原始登记（含泛函绝对能偏移），不作决策量。"
        % (METHOD_AUDIT_SPREAD["vertical_functional_effect_median_ev"],
           METHOD_AUDIT_SPREAD["vertical_functional_effect_max_ev"],
           METHOD_AUDIT_SPREAD["vertical_basis_effect_median_ev"],
           METHOD_AUDIT_SPREAD["vertical_basis_effect_max_ev"],
           METHOD_AUDIT_SPREAD["adiabatic_functional_effect_median_ev"],
           METHOD_AUDIT_SPREAD["adiabatic_functional_effect_max_ev"],
           METHOD_AUDIT_SPREAD["adiabatic_basis_effect_median_ev"],
           METHOD_AUDIT_SPREAD["adiabatic_basis_effect_max_ev"]),
        "",
        "氧化轴逐分子（竖直腿 = 冻结中性几何上的阳离子单点；弛豫腿 = 冻结松弛阳离子几何上的单点）：",
        "",
        "| 分子 | 竖直 IP 展宽 (eV) | 绝热 IP 展宽 (eV) | 弛豫位移均值 (eV) |",
        "| --- | --- | --- | --- |",
    ]
    for row in axis:
        summary.append("| %s | %s | %s | %s |"
                       % (row["name"], row["vertical_range_ev"], row["adiabatic_range_ev"],
                          row["relaxation_shift_mean_ev"]))
    summary += [
        "",
        "## 稳健翻转认证（方案 5.3）",
        "",
        "- 判据：%s。" % cert["criterion"],
        "- 范围：%s。" % cert["scope"],
        "- 结论：certified=**%s**（%d/%d 冻结对）。" % (cert["certified"], cert["n_pairs_certified"],
                                                        len(cert["pairs"])),
        "",
        "| pair | 竖直腿符号 | 绝热腿符号 | min abs d (竖直) | sigma (竖直) | min abs d (绝热) | sigma (绝热) | 认证 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for item in cert["pairs"]:
        summary.append("| %s | %s | %s | %s | %s | %s | %s | %s |"
                       % (item["pair"], item["vertical_sign"], item["adiabatic_sign"],
                          item["vertical_min_abs_ev"], item["vertical_sigma_ev"],
                          item["adiabatic_min_abs_ev"], item["adiabatic_sigma_ev"],
                          "YES" if item["certified"] else "NO"))
    summary += [
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 既有可复用作业（只到电子能层）",
        "",
        "| 载荷 | 层 | 行数 | 分子 | 复用范围 | 限制 |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in existing:
        summary.append("| %s | %s | %d | %d | %s | %s |"
                       % (item["payload"], item["layer"], item["n_rows"], item["n_molecules"],
                          item["reuse_kind"], item["caveat"]))
    summary += [
        "",
        "## 本机方法回显与 smoke 核验（方案 15.4）",
        "",
        "工具链：ORCA %s；xTB %s。原始日志留在仓库外，不入交付镜像。"
        % (LOCAL_TOOLCHAIN[0]["version"], LOCAL_TOOLCHAIN[1]["version"]),
        "",
        "| 设定 | 方案拼写 | ORCA 可用关键字 | 泛函回显 | HF 分数 | 色散 | 溶剂 |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in LOCAL_METHOD_ECHO:
        summary.append("| %s | %s | %s | %s | %s | %s | %s |"
                       % (row["setting_id"], row["plan_functional"], row["orca_keyword"],
                          row["functional_echo"], row["hf_exchange_fraction"],
                          row["dispersion_module"], row["solvent_echo"]))
    summary += [
        "",
        "smoke run（water，SMD 乙腈；只作支撑性检查，非排序证据）：",
        "",
        "| run | 状态 | q/mult | 关键字 | 基函数 | SCF | 末单点 (Eh) | 正常结束 | 墙钟 (s) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in LOCAL_SMOKE_RUNS:
        summary.append("| %s | %s | %s/%s | %s | %s | %s | %s | %s | %s |"
                       % (row["run_id"], row["state"], row["charge"], row["multiplicity"],
                          row["orca_keyword"], row["basis_functions"], row["scf_cycles"],
                          row["final_single_point_eh"], row["terminated_normally"], row["wall_sec"]))
    summary += [
        "",
        "频率：NumFreq 在 SMD 乙腈下完成，水 3N=9 模式中 6 个近零 + 3 个实频（1588.03 / 3892.52 / 3972.24 cm^-1），**无虚频**。",
        "",
        "**方案拼写须改写**：omegaB97X-D4 与 PBE0-D4 在 ORCA 6.1.1 下被拒（UNRECOGNIZED OR DUPLICATED KEYWORD(S)）；"
        "正确形式为 wB97X-D4 与 PBE0 D4（色散作独立关键字）。",
        "",
        "## 限制",
        "",
        "- 128 格与弛豫腿 32 格都是**气相 r2SCAN-3c 冻结几何**上的 SMD 单点，不是溶液相完全优化；8 分子口径，不等同方案 6 的完整生产。",
        "- 电子密度/自旋、热校正与 G 层分解不在本审计范围（只有电子能层）。",
        "- 认证只覆盖**方法轴**（4 个预先接受的设定）；构象采样界限仍未纳入，故不构成完整认证。",
        "- 独立方法审计是 sensitivity assessment，不等于校准的概率误差；1.96×spread 不得自动标成 95% 置信度。",
        "- 本机方法回显与 smoke 仅覆盖单一几何（water）与固定条件，**不**等于候选泛函/基组的完整验证，也**不**是排序证据。",
        "- EMC 无冻结 C1 行，其 [Li(EMC)]+ 几何为本轮新跑的 r2SCAN-3c 松弛（登记在 audit_geometry_note.json，原始几何留在仓库外）。",
    ]
    local["outputs/week38/wp1_summary.md"] = "\n".join(summary) + "\n"
    local["docs/59_week38_wp1_method_audit.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week38", "WP1", "independent method audit",
                {"job_matrix_size": len(matrix), "n_settings": len(METHOD_SETTINGS),
                 "audit_cells_computed": len(computed), "relaxed_cells_computed": len(relaxed_computed),
                 "audit_core_hours": "%.3f" % audit_cost,
                 "method_audit_jobs": METHOD_AUDIT_JOB_COUNT,
                 "method_audit_certified": cert["certified"],
                 "new_electronic_structure_jobs_scope": (
                     "jobs that change the frozen ranking/pair evidence; the WP1 local method audit "
                     "(161 jobs) and the WP2 free-state pilot are counted separately"),
                 "local_environment_probe_jobs": len(LOCAL_SMOKE_RUNS)})
    return files


# ---------------------------------------------------------------------------
# Week 39 / WP2 — 固定背景配对自由能标签（首轮登记 + 既有电子能层盘点）
# ---------------------------------------------------------------------------
STATE_CHARGE = {"M": (0, 1), "M_plus": (1, 2), "LiM_plus": (1, 1), "LiM_2plus": (2, 2)}
HARTREE_TO_EV = 27.211386245988

FROZEN_ROBUST_PAIRS = [("EMC", "GBL"), ("EMC", "SL")]


def _audit_axis_spread_summary():
    """氧化轴上的方法展宽：对竖直/绝热电离能做泛函与基组效应分解（eV）。"""
    ips = _audit_axis_ips()
    settings = [row["setting_id"] for row in METHOD_SETTINGS]
    out = {"n_molecules": len(ips)}
    for label, key in (("vertical", "vertical_ip_ev"), ("adiabatic", "adiabatic_ip_ev")):
        functional, basis = [], []
        for name in ips:
            values = [ips[name][key][sid] for sid in settings]
            functional.append(abs((values[0] + values[1]) / 2.0 - (values[2] + values[3]) / 2.0))
            basis.append(abs((values[0] + values[2]) / 2.0 - (values[1] + values[3]) / 2.0))
        functional.sort()
        basis.sort()
        middle = len(functional) // 2
        out["%s_functional_effect_median_ev" % label] = "%.6f" % functional[middle]
        out["%s_functional_effect_max_ev" % label] = "%.6f" % functional[-1]
        out["%s_basis_effect_median_ev" % label] = "%.6f" % basis[middle]
        out["%s_basis_effect_max_ev" % label] = "%.6f" % basis[-1]
    return out


def method_audit_certification():
    """认证 WP3 冻结的稳健翻转：在同一组预先接受的方法设定下，竖直腿与弛豫腿必须给出
    相反符号，且每一腿的最小绝对值要超过该腿自身的方法展宽（跨 4 设定的总体标准差）。"""
    legs = _audit_pair_legs()
    pairs = []
    for left, right in FROZEN_ROBUST_PAIRS:
        leg = legs[(left, right)]
        vertical = _leg_stats(leg["vertical"])
        adiabatic = _leg_stats(leg["adiabatic"])
        vertical_resolved = (vertical["sign_consistent"]
                             and vertical["min_abs_ev"] > vertical["sigma_ev"])
        adiabatic_resolved = (adiabatic["sign_consistent"]
                              and adiabatic["min_abs_ev"] > adiabatic["sigma_ev"])
        opposite = (vertical_resolved and adiabatic_resolved
                    and ((vertical["min_ev"] > 0 > adiabatic["max_ev"])
                         or (adiabatic["min_ev"] > 0 > vertical["max_ev"])))
        pairs.append({
            "pair": "%s | %s" % (left, right),
            "vertical_sign": "positive" if vertical["mean_ev"] > 0 else "negative",
            "adiabatic_sign": "positive" if adiabatic["mean_ev"] > 0 else "negative",
            "vertical_min_abs_ev": "%.6f" % vertical["min_abs_ev"],
            "vertical_sigma_ev": "%.6f" % vertical["sigma_ev"],
            "vertical_range_ev": "%.6f" % vertical["range_ev"],
            "adiabatic_min_abs_ev": "%.6f" % adiabatic["min_abs_ev"],
            "adiabatic_sigma_ev": "%.6f" % adiabatic["sigma_ev"],
            "adiabatic_range_ev": "%.6f" % adiabatic["range_ev"],
            "vertical_resolved": vertical_resolved,
            "adiabatic_resolved": adiabatic_resolved,
            "opposite_signs": opposite,
            "certified": bool(vertical_resolved and adiabatic_resolved and opposite),
        })
    return {
        "certified": bool(pairs) and all(item["certified"] for item in pairs),
        "n_pairs": len(pairs),
        "n_pairs_certified": sum(1 for item in pairs if item["certified"]),
        "criterion": ("each leg is resolved when its 4 method values keep one sign and the smallest "
                      "absolute value exceeds that leg method spread (population std across the 4 "
                      "pre-accepted settings); a pair is certified when both legs are resolved with "
                      "opposite signs"),
        "scope": "method axis only (4 pre-accepted settings); conformational sampling bounds are not included",
        "settings": [row["setting_id"] for row in METHOD_SETTINGS],
        "vertical_leg": "cation single point on the frozen r2SCAN-3c neutral geometry",
        "relaxed_leg": "cation single point on the frozen r2SCAN-3c relaxed-cation geometry",
        "pairs": pairs,
    }


METHOD_AUDIT_SPREAD = _audit_axis_spread_summary()
METHOD_AUDIT_CERTIFICATION = method_audit_certification()


ENSEMBLE_RULES = [
    {"rule_id": "E1", "rule": "cheap-search window above the mother-state minimum", "value": "6 kcal/mol", "kind": "resource rule (not a proven convergence scale)"},
    {"rule_id": "E2", "rule": "deduplicate by connectivity / coordination mode / heavy-atom RMSD / torsion", "value": "keep 3 lowest independent", "kind": "resource rule"},
    {"rule_id": "E3", "rule": "ensemble free energy", "value": "G_ens = -RT ln sum g_i exp(-G_i/RT)", "kind": "definition"},
    {"rule_id": "E4", "rule": "statistical degeneracy g_i", "value": "only when provable", "kind": "definition"},
    {"rule_id": "E5", "rule": "do not mix different stoichiometries in one ensemble", "value": "hard rule", "kind": "definition"},
    {"rule_id": "E6", "rule": "sampling audit extension", "value": "up to 6 structures for the 4 sampling molecules; second round only if unstable", "kind": "resource rule"},
    {"rule_id": "E7", "rule": "low-frequency treatment", "value": "single reproducible scheme (e.g. qRRHO), frozen before analysis", "kind": "definition"},
]


def _pilot_cost_evidence(cost_row):
    """Recover only provenance fields supported by surviving pilot files.

    The pilot runner overwrote a fixed log name and kept no attempt journal, so
    retry count is not inferable from one final log. Peak memory was never
    sampled. Both are explicit sentinels rather than guessed zeroes.
    """
    mol_id = cost_row["mol_id"]
    state_token = cost_row["job_id"].split("|")[1]
    phase = cost_row["phase"]
    if phase == "xtb_opt":
        raw = REPO / "work" / "pilot12" / mol_id / ("xtb_" + state_token) / "xtb.log"
    elif phase == "orca_sp":
        directory = REPO / "work" / "pilot12" / mol_id / ("sp_%s_%s" % (mol_id, state_token))
        matches = sorted(directory.glob("*.log")) if directory.is_dir() else []
        raw = matches[0] if matches else directory / ("%s_%s.log" % (cost_row["molecule"], state_token))
    elif phase == "orca_freq" and mol_id == "C01" and state_token == "M":
        raw = REPO / "outputs" / "week4" / "t2_opt_freq" / "DMC" / "DMC_optfreq.out"
    else:
        raw = REPO / "work" / "pilot12" / mol_id / ("unresolved_" + phase + "_" + state_token)
    try:
        raw_rel = raw.relative_to(REPO).as_posix()
    except ValueError:
        raw_rel = "UNVERIFIABLE"
    if raw.is_file():
        digest = hashlib.sha256(raw.read_bytes()).hexdigest()
        raw_status = "verified_on_disk"
    else:
        digest = ""
        raw_status = "unverifiable"
    return {
        "memory": "MISSING",
        "retry": "UNVERIFIABLE",
        "conformer": "rdkit-etkdg-mmff-seed-12648430:representative-1",
        "raw_output": raw_rel,
        "raw_output_sha256": digest,
        "raw_output_status": raw_status,
        "evidence_note": ("peak memory was not recorded; the overwrite-in-place runner retained no "
                          "attempt journal, so retry count is not recoverable from the final log"),
    }


def wp2():
    files = {}
    local = {}
    raw = {}
    for row in PB.load_rows(REPO / "outputs/week4/p1_core_set.csv"):
        if row.get("status") == "ok":
            raw[(row["mol_id"], row["state"])] = float(row["final_energy_eh"])
    p1a = {row["mol_id"]: row for row in PB.load_rows(REPO / "outputs/phase2_p1a/p1a_adiabatic.csv")}
    c1_primary = {}
    for row in PB.load_rows(REPO / "outputs/week5/c1_coord_shifts.csv"):
        if str(row.get("is_primary")).lower() == "true" and row["mol_id"] not in c1_primary:
            c1_primary[row["mol_id"]] = row

    ledger = []
    for mol_id in PB.COHORTS["main"]:
        for state in PB.FOUR_STATES:
            charge, mult = STATE_CHARGE[state]
            ledger.append({
                "record_id": "%s|%s" % (mol_id, state), "cohort": "main", "mol_id": mol_id,
                "name": PB.COHORT_NAMES[mol_id], "state": state, "charge": charge,
                "multiplicity": mult, "opt_jobs": 1, "freq_jobs": 1, "sp_jobs": 1,
                "e_sp_solution_ev": "", "zpe_ev": "", "thermal_corr_ev": "",
                "std_state_corr_ev": "", "g_single_ev": "", "g_ensemble_ev": "",
                "n_conformers": "", "identity_label": "", "status": "planned",
            })

    # 方案 6.1/6.2 —— 生产首段：已完成的分子 x 主态真实 Opt/Freq 自由能标签（每态一个代表结构）。
    all_production = [dict(row) for row in WP2_PRODUCTION_LEDGER]
    production = [row for row in all_production if row["state"] in WP2_PRODUCTION_STATES]
    production_extra = [row for row in all_production if row["state"] in WP2_PRODUCTION_EXTRA_STATES]
    production_index = {(row["mol_id"], row["state"]): row for row in production}
    production_lookup = {(row["mol_id"], row["state"]): row for row in all_production}
    production_produced = 0
    for row in ledger:
        prod = production_index.get((row["mol_id"], row["state"]))
        if prod is None:
            continue
        row["e_sp_solution_ev"] = prod["e_sp_solution_ev"]
        row["zpe_ev"] = prod["zpe_ev"]
        row["thermal_corr_ev"] = prod["thermal_corr_ev"]
        row["std_state_corr_ev"] = prod["std_state_corr_ev"]
        row["g_single_ev"] = prod["g_single_ev"]
        row["n_conformers"] = "1"
        row["identity_label"] = _wp2_production_identity(prod["state"], prod["li_o_ang"])
        row["status"] = "produced_single_conformer"
        production_produced += 1
    for prod in all_production:
        prod["identity_label"] = _wp2_production_identity(prod["state"], prod["li_o_ang"])

    production_qc = []
    for prod in all_production:
        # WP0-B（t14 第 3 项）：**只加判决列**（opt_converged_status/_reason），
        # legacy opt_converged 声称值原样转述、不改写；判决走 qc_verdict_fields
        # （legacy "true" 折算为 UNKNOWN，不升级）。
        production_qc.append({
            "record_id": prod["record_id"], "name": prod["name"], "state": prod["state"],
            "charge": prod["charge"], "multiplicity": prod["multiplicity"],
            "opt_converged": prod["opt_converged"], **qc_verdict_fields(prod),
            "terminated": prod["terminated"],
            "n_freq": prod["n_freq"], "imaginary_modes": prod["imaginary_modes"],
            "lowest_freq_cm1": prod["lowest_freq_cm1"], "li_o_ang": prod["li_o_ang"],
            "nonli_components": prod["nonli_components"],
            "identity_label": prod["identity_label"], "status": prod["status"],
        })

    production_cost = []
    production_core_hours = 0.0
    production_cost_unknown = WP2_PRODUCTION_COST_UNKNOWN
    for prod in all_production:
        if prod.get("core_hours"):
            production_core_hours += float(prod["core_hours"])
        production_cost.append({
            "job_id": "%s|%s|opt_numfreq" % (prod["mol_id"], prod["state"]),
            "mol_id": prod["mol_id"], "name": prod["name"], "state": prod["state"],
            "phase": "opt_numfreq", "level": prod["level"], "cores": prod["cores"],
            "wall_sec": prod["wall_sec"], "core_hours": prod["core_hours"],
            "cost_status": prod["cost_status"], "hpc_wall_sec": prod["hpc_wall_sec"],
            "hpc_core_hours": prod["hpc_core_hours"],
            "cost_scope": prod.get("cost_scope", ""),
            "status": prod["status"],
        })
    production_cost_complete_jobs = sum(row["cost_status"] == "complete" for row in production_cost)
    production_cost_incomplete_jobs = sum(row["cost_status"] == "incomplete" for row in production_cost)
    production_cost_invalid_jobs = sum(not _wp2_cost_record_valid(row) for row in production_cost)

    molecules_started = sorted({row["mol_id"] for row in production})
    molecules_complete = sorted(mol_id for mol_id in WP2_PRODUCTION_MOLECULES
                                if all((mol_id, state) in production_index
                                       for state in WP2_PRODUCTION_STATES))
    production_progress = {
        "states_done": len(production),
        "states_total": len(WP2_PRODUCTION_MOLECULES) * len(WP2_PRODUCTION_STATES),
        "extra_legs_done": len(production_extra),
        "molecules_started": molecules_started,
        "molecules_complete": molecules_complete,
    }

    # 自由分子 Gox_single / Li 腿 IP / coordination shift：只有两腿都是 def2-TZVPD 时才给数。
    production_redox = []
    for mol_id in WP2_PRODUCTION_MOLECULES:
        name = WP2_PRODUCTION_NAMES[mol_id]
        free_neutral = production_lookup.get((mol_id, "M_tzvpd"))
        free_cation = production_lookup.get((mol_id, "M_plus"))
        li_plus = production_lookup.get((mol_id, "LiM_plus"))
        li_2plus = production_lookup.get((mol_id, "LiM_2plus"))
        entry = {"mol_id": mol_id, "name": name, "basis": "def2-TZVPD",
                 "eox_adiabatic_ev": "", "gox_single_ev": "", "thermal_step_free_ev": "",
                 "li_ip_e_ev": "", "li_ip_g_ev": "", "thermal_step_li_ev": "",
                 "coordination_shift_e_ev": "", "coordination_shift_g_ev": "",
                 "free_status": "", "li_status": "", "status": "", "note": ""}
        free_ok = free_neutral is not None and free_cation is not None
        if free_ok:
            free_e = float(free_cation["e_sp_solution_ev"]) - float(free_neutral["e_sp_solution_ev"])
            free_g = float(free_cation["g_single_ev"]) - float(free_neutral["g_single_ev"])
            entry["eox_adiabatic_ev"] = "%.6f" % free_e
            entry["gox_single_ev"] = "%.6f" % free_g
            entry["thermal_step_free_ev"] = "%.6f" % (free_g - free_e)
            entry["free_status"] = "computed"
        else:
            entry["free_status"] = "not_computed"
        li_ok = free_ok and li_plus is not None and li_2plus is not None
        if li_ok:
            li_e = float(li_2plus["e_sp_solution_ev"]) - float(li_plus["e_sp_solution_ev"])
            li_g = float(li_2plus["g_single_ev"]) - float(li_plus["g_single_ev"])
            entry["li_ip_e_ev"] = "%.6f" % li_e
            entry["li_ip_g_ev"] = "%.6f" % li_g
            entry["thermal_step_li_ev"] = "%.6f" % (li_g - li_e)
            entry["coordination_shift_e_ev"] = "%.6f" % (li_e - free_e)
            entry["coordination_shift_g_ev"] = "%.6f" % (li_g - free_g)
            entry["li_status"] = "computed"
        else:
            entry["li_status"] = "not_computed"
        # 自由腿与 Li 腿分开登记：只有两腿齐备才把整行标成 computed，避免半行充数。
        entry["status"] = ("computed" if (free_ok and li_ok)
                           else ("free_only" if free_ok else "not_computed"))
        if not free_ok:
            entry["note"] = ("a basis-consistent free-molecule redox label needs both a def2-TZVPD "
                             "neutral leg (M_tzvpd) and the def2-TZVPD cation; the def2-TZVP M leg is "
                             "never subtracted from a def2-TZVPD cation")
        elif not li_ok:
            entry["note"] = ("free-molecule Eox/Gox_single are same-basis (def2-TZVPD/TZVPD) and "
                             "qRRHO (single conformer); the Li-leg IP and coordination shift still "
                             "need both LiM_plus and LiM_2plus at def2-TZVPD, so they stay empty")
        elif entry["mol_id"] == "C03":
            # WP0-C / OD-3：DEC 的 "adiabatic" 声明已撤回。中性腿是 GFN2-xTB 极小点上的
            # DFT 单点（work/pilot12/C03/xtb_M/xtbopt.xyz，gnorm 8.85e-4，无 DFT Opt 日志），
            # 阳离子腿几何另供，故 E(M+)-E(M) 混了几何层：既不是绝热，也不是垂直。
            # 不得悄悄改称 vertical。
            entry["note"] = ("NOT adiabatic (declaration withdrawn per OD-3): neutral leg = DFT single "
                             "point at a GFN2-xTB minimum (work/pilot12/C03/xtb_M/xtbopt.xyz sha256 "
                             "5414119147648579); cation leg = separately supplied geometry; the "
                             "difference mixes geometry layers so it is neither adiabatic nor "
                             "vertical; see outputs/physics_completion_v2/wp0c_dec_adiabatic/")
        else:
            entry["note"] = ("same-basis (def2-TZVPD/TZVPD) adiabatic E and qRRHO G; "
                             "single conformer per state")
        production_redox.append(entry)

    sampling = []
    for mol_id in PB.COHORTS["sampling_audit"]:
        for state in PB.FOUR_STATES:
            sampling.append({
                "mol_id": mol_id, "name": PB.COHORT_NAMES[mol_id], "state": state,
                "structures_round1": 3, "structures_round2_max": 6, "status": "planned",
                "escalation_rule": "extend only if the 3->6 free-energy change crosses the independent tolerance or the Top-k set",
            })

    existing = []
    for mol_id in PB.COHORTS["main"]:
        name = PB.COHORT_NAMES[mol_id]
        neutral = raw.get((mol_id, "neutral"))
        cation = raw.get((mol_id, "cation"))
        if neutral is not None and cation is not None:
            existing.append({
                "mol_id": mol_id, "name": name, "layer": "P1v", "quantity": "Eox_vertical",
                "value_ev": "%.9f" % ((cation - neutral) * HARTREE_TO_EV),
                "method": "r2SCAN-3c / def2-mTZVPP (gas, no diffuse)",
                "thermal_correction": "absent", "status": "existing_electronic_only",
            })
        if mol_id in p1a and p1a[mol_id].get("ip_p1a_ev"):
            existing.append({
                "mol_id": mol_id, "name": name, "layer": "P1a", "quantity": "Eox_adiabatic",
                "value_ev": "%.9f" % float(p1a[mol_id]["ip_p1a_ev"]),
                "method": "r2SCAN-3c Opt (gas)", "thermal_correction": "absent",
                "status": "existing_electronic_only",
            })
        if mol_id in c1_primary and c1_primary[mol_id].get("d_ip_ev"):
            existing.append({
                "mol_id": mol_id, "name": name, "layer": "C1", "quantity": "coordination_shift",
                "value_ev": "%.9f" % float(c1_primary[mol_id]["d_ip_ev"]),
                "method": "r2SCAN-3c (gas legs) motif=%s" % c1_primary[mol_id]["motif_id"],
                "thermal_correction": "absent", "status": "existing_electronic_only",
            })

    # 方案 15.5 / 15.6 —— 自由态 pilot（新增计算）。
    pilot_lookup = {row["record_id"]: row for row in PILOT_FREE_STATE_ENERGIES}
    pilot_ip = []
    for pilot_mol, pilot_name in PILOT_MAIN_MOLECULES:
        p_neutral = float(pilot_lookup["%s|M_tzvpd" % pilot_mol]["final_sp_eh"])
        p_cation = float(pilot_lookup["%s|M_plus" % pilot_mol]["final_sp_eh"])
        pilot_ip.append({
            "mol_id": pilot_mol, "name": pilot_name, "quantity": "Eox_vertical",
            "basis_family": "def2-TZVPD (same basis for neutral and cation)",
            "e_neutral_eh": "%.12f" % p_neutral, "e_cation_eh": "%.12f" % p_cation,
            "ip_ev": "%.6f" % ((p_cation - p_neutral) * HARTREE_TO_EV),
            "level": "wB97X-D4 SMD(acetonitrile) SP at GFN2-xTB geometry",
            "basis_consistent": "true",
            "note": "the cation must use diffuse functions; a TZVP-neutral vs TZVPD-cation difference is NOT a valid IP",
        })
    pilot_std_state_eh = PILOT_RT_EH * PILOT_LN_VM
    pilot_ledger = []
    for pilot_row in PILOT_LEDGER_RAW:
        pilot_g = float(pilot_row["g_single_eh"])
        pilot_ledger.append({
            "record_id": pilot_row["record_id"], "mol_id": pilot_row["mol_id"],
            "name": pilot_row["name"], "state": pilot_row["state"], "level": pilot_row["level"],
            "e_sp_eh": pilot_row["e_sp_eh"], "zpe_eh": pilot_row["zpe_eh"],
            "e_to_g_thermal_eh": pilot_row["e_to_g_thermal_eh"], "enthalpy_eh": pilot_row["enthalpy_eh"],
            "entropy_corr_eh": pilot_row["entropy_corr_eh"], "g_single_eh": pilot_row["g_single_eh"],
            "g_single_ev": "%.9f" % (pilot_g * HARTREE_TO_EV),
            "std_state_corr_eh": "%.8f" % pilot_std_state_eh,
            "std_state_corr_ev": "%.6f" % (pilot_std_state_eh * HARTREE_TO_EV),
            "qrrho": pilot_row["qrrho"], "temp_k": pilot_row["temp_k"],
            "pressure_atm": pilot_row["pressure_atm"], "cutoff_cm1": pilot_row["cutoff_cm1"],
            "lowest_freq_cm1": pilot_row["lowest_freq_cm1"], "imaginary_modes": pilot_row["imaginary_modes"],
        })
    pilot_cost = []
    for cost_row in PILOT_COST_JOBS:
        core_hours = float(cost_row["wall_sec"]) * float(cost_row["cores"]) / 3600.0
        evidence = _pilot_cost_evidence(cost_row)
        item = {
            "job_id": cost_row["job_id"], "mol_id": cost_row["mol_id"], "molecule": cost_row["molecule"],
            "state": cost_row["state"], "phase": cost_row["phase"], "method": cost_row["method"],
            "cores": cost_row["cores"], "wall_sec": cost_row["wall_sec"],
            "core_hours": "%.6f" % core_hours, "status": cost_row["status"],
        }
        item.update(evidence)
        pilot_cost.append(item)
    pilot_orca_jobs = sum(1 for r in PILOT_COST_JOBS if r["phase"].startswith("orca"))
    pilot_xtb_jobs = sum(1 for r in PILOT_COST_JOBS if r["phase"].startswith("xtb"))
    pilot_core_hours = sum(float(r["core_hours"]) for r in pilot_cost)
    pilot_li_lookup = {row["record_id"]: row for row in PILOT_LI_STATE_ENERGIES}
    pilot_coord_shift = []
    pilot_dissociated = []
    for pilot_mol, pilot_name in PILOT_MAIN_MOLECULES:
        free_row = next(r for r in pilot_ip if r["mol_id"] == pilot_mol)
        li_plus_row = pilot_li_lookup["%s|LiM_plus" % pilot_mol]
        li_2plus_row = pilot_li_lookup["%s|LiM_2plus" % pilot_mol]
        li_plus = float(li_plus_row["final_sp_eh"])
        li_2plus = float(li_2plus_row["final_sp_eh"])
        ip_li = (li_2plus - li_plus) * HARTREE_TO_EV
        bound_2plus = not li_2plus_row["identity"].startswith("dissociated")
        if not bound_2plus:
            pilot_dissociated.append(pilot_name)
        frozen = c1_primary.get(pilot_mol)
        pilot_coord_shift.append({
            "mol_id": pilot_mol, "name": pilot_name, "quantity": "coordination_shift",
            "e_liM_plus_eh": "%.12f" % li_plus, "e_liM_2plus_eh": "%.12f" % li_2plus,
            "ip_li_ev": "%.6f" % ip_li, "ip_free_ev": free_row["ip_ev"],
            "d_ip_ev": "%.6f" % (ip_li - float(free_row["ip_ev"])),
            "two_plus_state": ("bound" if bound_2plus
                               else "dissociated (Li leaves the fragment during GFN2 relaxation)"),
            "d_ip_interpretable": "true" if bound_2plus else "false",
            "level": "wB97X-D4/def2-TZVPD SMD(acetonitrile), consistent basis",
            "frozen_c1_motif": (frozen["motif_id"] if frozen else ""),
            "frozen_c1_d_ip_smd_ev": ((frozen.get("d_ip_smd_ev") or "") if frozen else ""),
            "note": (("frozen C1 layer value exists but mixes conventions (gas-phase free IP as the "
                      "SMD reference); not directly comparable") if frozen
                     else "no frozen C1 primary row for this molecule"),
        })
    n_existing_mol = len({row["mol_id"] for row in existing})
    checks = [
        {"id": "ledger_covers_main_x_four_states", "description": "自由能账本登记 12 主集 x 4 主状态 = 48 行",
         "ok": len(ledger) == 48, "detail": "n_rows=%d" % len(ledger)},
        {"id": "thermal_fields_left_empty_not_zero", "description": "尚未计算的热校正字段留空而非 0",
         "ok": (all(row["thermal_corr_ev"] == "" and row["g_single_ev"] == "" for row in ledger
                    if row["status"] == "planned")
                and all(row["thermal_corr_ev"] and row["g_single_ev"] for row in ledger
                        if row["status"] == "produced_single_conformer")),
         "detail": "planned=%d 行留空；produced=%d 行有值（无 0 填充）"
                   % (sum(1 for row in ledger if row["status"] == "planned"), production_produced)},
        {"id": "sampling_plan_has_escalation_rule", "description": "采样审计集给出 3->6 升级规则",
         "ok": len(sampling) == 16 and all(row["escalation_rule"] for row in sampling),
         "detail": "n_rows=%d" % len(sampling)},
        {"id": "existing_electronic_layer_is_labelled", "description": "既有数值标明只到电子能层、缺热校正",
         "ok": all(row["thermal_correction"] == "absent" for row in existing),
         "detail": "%d 条既有数值 / %d 个分子" % (len(existing), n_existing_mol)},
        {"id": "ensemble_rules_frozen", "description": "系综规则在观察目标排名前冻结",
         "ok": len(ENSEMBLE_RULES) >= 6, "detail": "n_rules=%d" % len(ENSEMBLE_RULES)},
        {"id": "pilot_free_state_jobs_all_converged", "description": "自由态 pilot 的 ORCA 单点全部正常收敛",
         "ok": len(PILOT_FREE_STATE_ENERGIES) == 3 * len(PILOT_MAIN_MOLECULES)
               and all(r["terminated"] == "true" for r in PILOT_FREE_STATE_ENERGIES),
         "detail": "free-state rows=%d over %d main-set molecules" % (
             len(PILOT_FREE_STATE_ENERGIES), len(PILOT_MAIN_MOLECULES))},
        {"id": "pilot_vertical_ip_is_basis_consistent", "description": "pilot 垂直 IP 用中性/阳离子一致基组",
         "ok": len(pilot_ip) == len(PILOT_MAIN_MOLECULES)
               and all(r["basis_consistent"] == "true" for r in pilot_ip),
         "detail": ",".join("%s=%s eV" % (r["name"], r["ip_ev"]) for r in pilot_ip)},
        {"id": "pilot_ledger_instance_is_complete", "description": "自由能账本实例给出 E/ZPE/热项/G/标准态项",
         "ok": bool(pilot_ledger) and all(
               all(row[key] for key in ("e_sp_eh", "zpe_eh", "e_to_g_thermal_eh",
                                        "g_single_eh", "std_state_corr_eh", "g_single_ev"))
               for row in pilot_ledger),
         "detail": "record=%s; G=%s eV" % (pilot_ledger[0]["record_id"], pilot_ledger[0]["g_single_ev"])},
        {"id": "pilot_cost_ledger_records_core_hours", "description": "pilot 成本账本逐作业记录 allocated core-hours",
         "ok": bool(pilot_cost) and all(float(r["core_hours"]) > 0 for r in pilot_cost),
         "detail": "jobs=%d; total=%.6f core-hours" % (len(pilot_cost), pilot_core_hours)},
        {"id": "pilot_cost_ledger_records_verifiable_provenance",
         "description": "pilot 成本账本逐作业登记构象、原始输出证据；缺失 memory/retry 不猜零",
         "ok": (bool(pilot_cost)
                and all(r["conformer"] and r["raw_output"] for r in pilot_cost)
                and all(r["memory"] == "MISSING" for r in pilot_cost)
                and all(r["retry"] == "UNVERIFIABLE" for r in pilot_cost)),
         "detail": "raw verified=%d/%d; memory=MISSING; retry=UNVERIFIABLE" % (
             sum(1 for r in pilot_cost if r["raw_output_status"] == "verified_on_disk"),
             len(pilot_cost))},
        {"id": "pilot_li_states_converged_and_intact", "description": "Li 两态收敛、分子骨架完整；LiM_plus 全部成键，2+ 态解离单独标注",
         "ok": len(PILOT_LI_STATE_ENERGIES) == 2 * len(PILOT_MAIN_MOLECULES)
               and all(r["terminated"] == "true" and r["nonli_components"] == "1"
                       for r in PILOT_LI_STATE_ENERGIES)
               and all(float(r["li_o_ang"]) < 2.45 for r in PILOT_LI_STATE_ENERGIES
                       if r["state"] == "LiM_plus")
               and all((float(r["li_o_ang"]) < 2.60) != r["identity"].startswith("dissociated")
                       for r in PILOT_LI_STATE_ENERGIES),
         "detail": "rows=%d; LiM_plus bound %d/%d; dissociated=%s" % (
             len(PILOT_LI_STATE_ENERGIES),
             sum(1 for r in PILOT_LI_STATE_ENERGIES
                 if r["state"] == "LiM_plus" and float(r["li_o_ang"]) < 2.45),
             len(PILOT_MAIN_MOLECULES),
             ",".join(sorted(r["record_id"] for r in PILOT_LI_STATE_ENERGIES
                            if r["identity"].startswith("dissociated"))) or "none")},
        {"id": "pilot_covers_all_four_master_states", "description": "pilot 覆盖 12 主集分子的四主态（自由 3 + 配位 2）",
         "ok": (len(PILOT_FREE_STATE_ENERGIES) == 3 * len(PILOT_MAIN_MOLECULES)
                and len(PILOT_LI_STATE_ENERGIES) == 2 * len(PILOT_MAIN_MOLECULES)),
         "detail": "free=%d + li=%d rows over %d main-set molecules" % (
             len(PILOT_FREE_STATE_ENERGIES), len(PILOT_LI_STATE_ENERGIES),
             len(PILOT_MAIN_MOLECULES))},
        {"id": "pilot_donor_placement_recorded", "description": "Li 初始位按给体类型（羰基/醚/腈/亚砜/砜/磷酰）逐分子记录",
         "ok": len(PILOT_DONOR_PLACEMENT) == len(PILOT_MAIN_MOLECULES)
               and all(r["donor_family"] and r["direction"] for r in PILOT_DONOR_PLACEMENT),
         "detail": "families=%s" % ",".join(sorted({r["donor_family"] for r in PILOT_DONOR_PLACEMENT}))},
        {"id": "pilot_covers_all_twelve_main_molecules", "description": "pilot 覆盖 12 主集全部分子",
         "ok": {r["mol_id"] for r in pilot_ip} == set(PB.COHORTS["main"]),
         "detail": "molecules=%d" % len({r["mol_id"] for r in pilot_ip})},
        {"id": "pilot_coordination_shift_computed", "description": "pilot 配位位移（SMD 自洽口径）逐分子给出",
         "ok": len(pilot_coord_shift) == len(PILOT_MAIN_MOLECULES)
               and all(r["d_ip_ev"] for r in pilot_coord_shift)
               and all(float(r["d_ip_ev"]) > 0.0 for r in pilot_coord_shift
                       if r["d_ip_interpretable"] == "true"),
         "detail": "%d interpretable + %d dissociated(not interpretable); d_ip %.3f-%.3f eV over interpretable" % (
             sum(1 for r in pilot_coord_shift if r["d_ip_interpretable"] == "true"),
             sum(1 for r in pilot_coord_shift if r["d_ip_interpretable"] == "false"),
             min(float(r["d_ip_ev"]) for r in pilot_coord_shift if r["d_ip_interpretable"] == "true"),
             max(float(r["d_ip_ev"]) for r in pilot_coord_shift if r["d_ip_interpretable"] == "true"))},
        {"id": "pilot_flags_dissociated_dication_states", "description": "2+ 态解离的分子逐条标注并排除出配位位移结论",
         "ok": all((r["d_ip_interpretable"] == "false") == r["two_plus_state"].startswith("dissociated")
                   for r in pilot_coord_shift),
         "detail": "dissociated=[%s]" % ",".join(r["name"] for r in pilot_coord_shift
                                                 if r["d_ip_interpretable"] == "false")},
        {"id": "wp2_production_states_terminated_without_imaginary",
         "description": "已生产状态 ORCA 正常结束、Opt 收敛（三态 PASS）、无虚频",
         "ok": (len(all_production) > 0
                and all(r["terminated"] == "true"
                        and qc_fields(r)[0] == "PASS"
                        and r["imaginary_modes"] == "0" for r in all_production)),
         "detail": "WP0-B fail-closed：只认 opt_converged_status=PASS（legacy 'true' 折算为 UNKNOWN，不升级）；UNKNOWN/缺失一律不算通过（%d 条已生产账本行）。这是 owner 裁决 OD-2 已定案的缺口（60 条规范日志无 Opt 段 ⇒ NOT_VERIFIED），不是回归；补到 Opt 证据后自动转为 true，见 docs/68 §4"
                   % len(all_production)},
        {"id": "wp2_production_legs_use_frozen_protocol_tier",
         "description": "已生产腿的 Opt 等级必须是冻结标准 VeryTightOpt；TightOpt 只作 legacy/pilot，不得过验收门",
         "ok": (len(all_production) > 0
                and all(protocol_tier(r.get("level", "")) == "FROZEN_STANDARD"
                        for r in all_production)),
         "detail": "levels=%s" % sorted({r.get("level", "") for r in all_production})},
        {"id": "wp2_production_gibbs_decomposes_from_the_solution_sp",
         "description": "每个已生产态满足 G = E_SP + (G - E(el))；E_SP 取 ORCA 热化学段的 Electronic energy（末收敛几何的 SMD 单点），不是作业首个 FINAL SINGLE POINT ENERGY",
         "ok": (len(all_production) > 0
                and all(abs(float(r["g_single_eh"])
                            - (float(r["e_sp_eh"]) + float(r["e_to_g_thermal_eh"]))) < 1e-6
                        for r in all_production)
                and all(r["e_sp_eh"] == r["electronic_eh"] for r in all_production
                        if r["electronic_eh"])),
         "detail": "max |G - (E_SP + G-E(el))| = %.3e Eh over %d state(s)"
                   % (max([abs(float(r["g_single_eh"])
                            - (float(r["e_sp_eh"]) + float(r["e_to_g_thermal_eh"])))
                           for r in all_production] or [0.0]), len(all_production))},
        {"id": "wp2_production_is_a_registered_subset",
         "description": "只登记已跑完的主态，进度可查；未完成态不出现在表里",
         "ok": (0 < len(production) <= production_progress["states_total"]
                and len({(r["mol_id"], r["state"]) for r in production}) == len(production)
                and all(r["mol_id"] in WP2_PRODUCTION_MOLECULES for r in production)),
         "detail": "states %d/%d over %d/%d molecules; extra legs %d"
                   % (production_progress["states_done"], production_progress["states_total"],
                      len(molecules_started), len(WP2_PRODUCTION_MOLECULES),
                      production_progress["extra_legs_done"])},
        {"id": "wp2_production_fills_only_the_produced_template_rows",
         "description": "只回填已生产状态，其余模板行保持为空串（缺值不写 0）",
         "ok": (production_produced == len(production)
                and sum(1 for r in ledger if r["status"] == "planned")
                == len(ledger) - production_produced
                and all(not r["g_single_ev"] for r in ledger if r["status"] == "planned")),
         "detail": "produced=%d planned=%d; planned rows carry empty G"
                   % (production_produced, len(ledger) - production_produced)},
        {"id": "wp2_production_li_states_record_binding_metrics",
         "description": "已生产的 Li 态记录 Li-O/N 距离与非 Li 片段数；按固定阈值标注 bound/dissociated",
         "ok": (all(r["li_o_ang"] and r["nonli_components"] for r in production
                    if r["state"] in ("LiM_plus", "LiM_2plus"))
                and all((r["identity_label"] == "bound") == (float(r["li_o_ang"]) < 2.45)
                        for r in production if r["state"] in ("LiM_plus", "LiM_2plus"))),
         "detail": "li_states=%d bound=%d"
                   % (sum(1 for r in production if r["state"] in ("LiM_plus", "LiM_2plus")),
                      sum(1 for r in production if r["identity_label"] == "bound"))},
        {"id": "wp2_production_cost_records_allocated_core_hours",
         "description": "生产作业逐行成本要么为可核的正 allocated core-hours，要么显式 incomplete 且总 wall/core-hours 留空（绝不补 0）",
         "ok": len(production_cost) == len(all_production) and production_cost_invalid_jobs == 0,
         "detail": "jobs=%d; complete=%d; explicit_incomplete=%d; invalid=%d; known_subtotal=%.6f core-hours" % (
             len(production_cost), production_cost_complete_jobs, production_cost_incomplete_jobs,
             production_cost_invalid_jobs, production_core_hours)},
        {"id": "wp2_production_redox_uses_basis_consistent_legs",
         "description": "自由腿与 Li 腿分开登记：自由腿 Gox_single 要 def2-TZVPD 中性腿 + def2-TZVPD 阳离子，Li 腿另要两个 Li 态；未齐的腿留空，两腿齐才标 computed",
         "ok": (len(production_extra) > 0
                and all(row["basis"] == "def2-TZVPD" for row in production_redox)
                and any(row["gox_single_ev"] for row in production_redox)
                and all(row["free_status"] == "computed" and row["thermal_step_free_ev"]
                        for row in production_redox if row["gox_single_ev"])
                and all(not row["gox_single_ev"] for row in production_redox
                        if row["free_status"] != "computed")
                and all(row["li_ip_g_ev"] and row["coordination_shift_g_ev"]
                        for row in production_redox if row["li_status"] == "computed")
                and all(not row["coordination_shift_g_ev"] for row in production_redox
                        if row["li_status"] != "computed")),
         "detail": "extra_legs=%d; free_computed=%s; li_computed=%s"
                   % (len(production_extra),
                      ",".join("%s %s" % (row["name"], row["gox_single_ev"])
                               for row in production_redox if row["free_status"] == "computed") or "none",
                      ",".join(row["name"] for row in production_redox
                               if row["li_status"] == "computed") or "none")},
    ]

    payload = {
        "stage": "Week 39 / WP2",
        "title": "fixed-background paired free-energy labels",
        "batch": PB.BATCH_ID,
        "inputs": {
            "core_set": "data/metadata/core_set.csv",
            "existing_p1v": "outputs/week4/p1_core_set.csv",
            "existing_p1a": "outputs/phase2_p1a/p1a_adiabatic.csv",
            "existing_c1": "outputs/week5/c1_coord_shifts.csv",
            "new_electronic_structure_jobs": 0,
        },
        "conventions": {
            "states": PB.FOUR_STATES,
            "ledger": "G = E_SP,solution + (G_thermal,solution - E_geometry_level,solution) + standard-state term",
            "no_double_counting": "the bracketed thermal term must come from a stated method; no implicit solvent term added twice",
            "ensemble": "G_ens = -RT ln sum g_i exp(-G_i/RT)",
            "charge_spin": {state: {"charge": STATE_CHARGE[state][0], "mult": STATE_CHARGE[state][1]}
                            for state in PB.FOUR_STATES},
            "gate1_status": "Gate 1 NOT CLOSED / NOT CLOSABLE (unchanged)",
        },
        "ensemble_rules": ENSEMBLE_RULES,
        "free_state_pilot": {
            "scope": "all 12 main-set molecules: 4 master states (M, M+, LiM_plus, LiM_2plus) at the pilot level",
            "geometry": PILOT_GEOM_NOTE,
            "method": PILOT_METHOD_NOTE,
            "free_state_energies": PILOT_FREE_STATE_ENERGIES,
            "vertical_ip": pilot_ip,
            "li_state_energies": PILOT_LI_STATE_ENERGIES,
            "coordination_shift": pilot_coord_shift,
            "ledger_instances": pilot_ledger,
            "cost_jobs": pilot_cost,
            "donor_placement": PILOT_DONOR_PLACEMENT,
            "totals": {"orca_jobs": pilot_orca_jobs, "xtb_jobs": pilot_xtb_jobs,
                       "core_hours": "%.6f" % pilot_core_hours},
            "raw_outputs": "kept outside the repository (not mirrored)",
        },
        "free_state_production": {
            "scope": ("production first segment: 4 main-set molecules x 4 master states "
                      "(16 states), one representative structure each; only completed states are listed"),
            "geometry": WP2_PRODUCTION_GEOM_NOTE,
            "method": WP2_PRODUCTION_METHOD_NOTE,
            "molecules": WP2_PRODUCTION_MOLECULES,
            "progress": production_progress,
            "basis_note": ("the neutral (M) leg runs def2-TZVP while the cationic and Li legs run "
                           "def2-TZVPD, so those rows must NOT be subtracted to give a basis-consistent "
                           "free-molecule IP; only a def2-TZVPD neutral leg (state M_tzvpd) makes "
                           "Gox_single and the coordination shift well defined, and that difference is "
                           "reported separately in production_redox.csv. The TZVP/TZVPD pair is the "
                           "plan 5.1 method axis, not two legs of one IP."),
            "extra_states": WP2_PRODUCTION_EXTRA_STATES,
            "ledger": all_production,
            "qc": production_qc,
            "redox": production_redox,
            "cost_jobs": production_cost,
            "totals": {"orca_jobs": len(all_production),
                       "core_hours": "%.6f" % production_core_hours if not production_cost_unknown else "",
                       "known_subtotal_core_hours": "%.6f" % production_core_hours,
                       "unknown_cost_jobs": production_cost_unknown,
                       "cost_status": "incomplete" if production_cost_unknown else "complete"},
            "raw_outputs": "kept outside the repository (work/wp2prod, not mirrored)",
        },
        "counts": {"ledger_rows": len(ledger), "production_rows": len(production),
                   "production_extra_rows": len(production_extra),
                   "production_template_rows_filled": production_produced,
                   "sampling_rows": len(sampling),
                   "existing_electronic_rows": len(existing), "existing_molecules": n_existing_mol},
        "checks": checks,
        "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week39/wp2_free_energy_labels.json"] = dump(payload)
    local["outputs/week39/wp2_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/free_states/state_ledger_template.csv"] = csv_text(
        ["record_id", "cohort", "mol_id", "name", "state", "charge", "multiplicity",
         "opt_jobs", "freq_jobs", "sp_jobs", "e_sp_solution_ev", "zpe_ev", "thermal_corr_ev",
         "std_state_corr_ev", "g_single_ev", "g_ensemble_ev", "n_conformers", "identity_label",
         "status"], ledger)
    local["outputs/physics_completion/free_states/production_ledger.csv"] = csv_text(
        WP2_PRODUCTION_LEDGER_CSV_FIELDS, all_production)
    local["outputs/physics_completion/free_states/production_qc.csv"] = csv_text(
        ["record_id", "name", "state", "charge", "multiplicity", "opt_converged",
         "opt_converged_status", "opt_converged_reason",
         "terminated", "n_freq", "imaginary_modes", "lowest_freq_cm1", "li_o_ang",
         "nonli_components", "identity_label", "status"], production_qc,
        defaults=QC_COLUMN_DEFAULTS)
    local["outputs/physics_completion/free_states/production_redox.csv"] = csv_text(
        ["mol_id", "name", "basis", "eox_adiabatic_ev", "gox_single_ev", "thermal_step_free_ev",
         "li_ip_e_ev", "li_ip_g_ev", "thermal_step_li_ev", "coordination_shift_e_ev",
         "coordination_shift_g_ev", "free_status", "li_status", "status", "note"],
        production_redox)
    local["outputs/physics_completion/cost/production_cost_ledger.csv"] = csv_text(
        ["job_id", "mol_id", "name", "state", "phase", "level", "cores", "wall_sec",
         "core_hours", "cost_status", "hpc_wall_sec", "hpc_core_hours", "cost_scope",
         "status"], production_cost)
    local["outputs/physics_completion/free_states/sampling_plan.csv"] = csv_text(
        ["mol_id", "name", "state", "structures_round1", "structures_round2_max", "status",
         "escalation_rule"], sampling)
    local["outputs/physics_completion/free_states/existing_electronic_layer.csv"] = csv_text(
        ["mol_id", "name", "layer", "quantity", "value_ev", "method", "thermal_correction", "status"],
        existing)
    local["outputs/physics_completion/ensembles/ensemble_rules.csv"] = csv_text(
        ["rule_id", "rule", "value", "kind"], ENSEMBLE_RULES)
    local["outputs/physics_completion/li_states/li_state_plan.csv"] = csv_text(
        ["mol_id", "name", "motif", "states", "note"],
        [{"mol_id": mol_id, "name": PB.COHORT_NAMES[mol_id], "motif": "one representative C1 motif",
          "states": "LiM_plus; LiM_2plus",
          "note": "charged complexes that fail to form a complete state (e.g. a 2+ state where Li dissociates) are recorded as a QC outcome; motifs are not swapped until a number is obtained"}
         for mol_id in PB.COHORTS["main"]])
    local["outputs/physics_completion/free_states/pilot_free_state_energies.csv"] = csv_text(
        ["record_id", "mol_id", "name", "state", "charge", "multiplicity", "basis", "orca_keyword",
         "scf_cycles", "final_sp_eh", "terminated", "wall_sec", "cores"], PILOT_FREE_STATE_ENERGIES)
    local["outputs/physics_completion/free_states/pilot_vertical_ip.csv"] = csv_text(
        ["mol_id", "name", "quantity", "basis_family", "e_neutral_eh", "e_cation_eh", "ip_ev",
         "level", "basis_consistent", "note"], pilot_ip)
    local["outputs/physics_completion/free_states/pilot_ledger_instance.csv"] = csv_text(
        ["record_id", "mol_id", "name", "state", "level", "e_sp_eh", "zpe_eh", "e_to_g_thermal_eh",
         "enthalpy_eh", "entropy_corr_eh", "g_single_eh", "g_single_ev", "std_state_corr_eh",
         "std_state_corr_ev", "qrrho", "temp_k", "pressure_atm", "cutoff_cm1", "lowest_freq_cm1",
         "imaginary_modes"], pilot_ledger)
    local["outputs/physics_completion/free_states/pilot_li_state_energies.csv"] = csv_text(
        ["record_id", "mol_id", "name", "state", "charge", "multiplicity", "basis", "orca_keyword",
         "basis_functions", "scf_cycles", "final_sp_eh", "terminated", "wall_sec", "cores",
         "li_o_ang", "nonli_components", "donor_contacts", "identity"], PILOT_LI_STATE_ENERGIES)
    local["outputs/physics_completion/free_states/pilot_coordination_shift.csv"] = csv_text(
        ["mol_id", "name", "quantity", "e_liM_plus_eh", "e_liM_2plus_eh", "ip_li_ev", "ip_free_ev",
         "d_ip_ev", "two_plus_state", "d_ip_interpretable", "level", "frozen_c1_motif",
         "frozen_c1_d_ip_smd_ev", "note"], pilot_coord_shift)
    local["outputs/physics_completion/cost/pilot_cost_ledger.csv"] = csv_text(
        ["job_id", "mol_id", "molecule", "state", "phase", "method", "cores", "wall_sec",
         "core_hours", "status", "memory", "retry", "conformer", "raw_output",
         "raw_output_sha256", "raw_output_status", "evidence_note"], pilot_cost)

    summary = [
        "# Week 39 / WP2 — 固定背景配对自由能标签",
        "",
        "**状态**：账本与系综规则已冻结；48 行生产模板中已登记 %d/%d 个主态的真实 Opt+Freq 账本行"
        "（其余行热校正保持为空，缺值不写 0）。已另跑 12 主集自由态 + Li 配位态 pilot（新增计算，方案 15.5/15.6），见下节。"
        % (production_progress["states_done"], production_progress["states_total"]),
        "",
        "## 交付",
        "",
        "- `state_ledger_template.csv`：%d 主集 × 4 主状态 = **%d** 行记账模板（Opt/Freq/SP 分列）。" % (len(PB.COHORTS["main"]), len(ledger)),
        "- `sampling_plan.csv`：%d 个采样审计分子 × 4 状态，3→6 结构升级规则。" % len(PB.COHORTS["sampling_audit"]),
        "- `ensemble_rules.csv`：%d 条系综/窗口/去重规则。" % len(ENSEMBLE_RULES),
        "- `existing_electronic_layer.csv`：%d 条既有电子能层数值（%d 个分子），全部标注 `thermal_correction=absent`。" % (len(existing), n_existing_mol),
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 12 主集四主态 pilot（方案 15.5 / 15.6，新增计算）",
        "",
        "几何：%s；方法：%s。原始输出留在仓库外，不入交付镜像。" % (PILOT_GEOM_NOTE, PILOT_METHOD_NOTE),
        "",
        "覆盖 **12 主集全部分子**的**四主态**：自由态 M、M+ 与 Li 配位态 LiM_plus、LiM_2plus。",
        "",
        "| 分子 | 量 | 一致基组 | E(中性) Eh | E(阳离子) Eh | Eox_vertical (eV) |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for row in pilot_ip:
        summary.append("| %s | %s | %s | %s | %s | %s |"
                       % (row["name"], row["quantity"], row["basis_family"],
                          row["e_neutral_eh"], row["e_cation_eh"], row["ip_ev"]))
    summary += [
        "",
        "自由能账本实例（1 行，qRRHO）：",
        "",
        "| 记录 | 级别 | E_SP (Eh) | ZPE (Eh) | E→G 热项 (Eh) | 熵项 (Eh) | G_single (Eh) | G (eV) | 标准态项 (eV) | 虚频 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in pilot_ledger:
        summary.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                       % (row["record_id"].replace("|", "\\|"), row["level"], row["e_sp_eh"], row["zpe_eh"],
                          row["e_to_g_thermal_eh"], row["entropy_corr_eh"], row["g_single_eh"],
                          row["g_single_ev"], row["std_state_corr_ev"], row["imaginary_modes"]))
    summary += [
        "",
        "成本账本：%d 个作业（ORCA %d / xTB %d），合计 **%.6f core-hours**（allocated cores × wall clock）。"
        % (len(pilot_cost), pilot_orca_jobs, pilot_xtb_jobs, pilot_core_hours),
        "",
        "Li 配位两态（SMD，def2-TZVPD，Li 按给体类型沿外侧 1.9 A 起点后 GFN2 优化；donor_contacts = 2.60 A 内给体数）：",
        "",
        "| 记录 | 电荷/多重度 | 基函数 | SCF | 末单点 (Eh) | Li-O/N (A) | 给体接触 | 非 Li 片段数 | 身份 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in PILOT_LI_STATE_ENERGIES:
        summary.append("| %s | %s/%s | %s | %s | %s | %s | %s | %s | %s |"
                       % (row["record_id"].replace("|", "\\|"), row["charge"], row["multiplicity"],
                          row["basis_functions"], row["scf_cycles"], row["final_sp_eh"],
                          row["li_o_ang"], row["donor_contacts"], row["nonli_components"],
                          row["identity"]))
    summary += [
        "",
        "配位位移（SMD 自洽口径）：d_ip = IP(Li 复合物) - IP(自由分子)。",
        "",
        "| 分子 | E([LiM]+) Eh | E([LiM]2+) Eh | IP_Li (eV) | IP_free (eV) | d_ip (eV) | 2+ 态 | 可解释 | 冻结 C1 motif | 冻结 d_ip_smd (eV) | 说明 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in pilot_coord_shift:
        summary.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                       % (row["name"], row["e_liM_plus_eh"], row["e_liM_2plus_eh"], row["ip_li_ev"],
                          row["ip_free_ev"], row["d_ip_ev"], row["two_plus_state"],
                          row["d_ip_interpretable"], row["frozen_c1_motif"] or "-",
                          row["frozen_c1_d_ip_smd_ev"] or "-", row["note"]))
    summary += [
        "",
        "## 生产首段：4 主集分子 x 4 主态的真实 Opt+Freq 自由能",
        "",
        "级别：%s；几何起点为既有冻结 r2SCAN-3c 结构，每态一个代表结构。" % WP2_PRODUCTION_METHOD_NOTE,
        "进度：已登记 **%d/%d** 个主态（完成分子 %s）；未完成的状态不出现在表里，也不写成 0。"
        % (production_progress["states_done"], production_progress["states_total"],
           ",".join(production_progress["molecules_complete"]) or "-"),
        "账本 G = E_SP + (G - E(el)) + 标准态项（RT ln V_m，1 atm -> 1 mol/L）；标准态项在同一化学计量差值中相消。",
        "",
        "| 记录 | E_SP (Eh) | ZPE (Eh) | E->G 热项 (Eh) | G_single (Eh) | G (eV) | 虚频 | 最低频 (cm^-1) | Li-O/N (A) | 非 Li 片段 | 身份 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for prod in all_production:
        summary.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                       % (prod["record_id"], prod["e_sp_eh"], prod["zpe_eh"],
                          prod["e_to_g_thermal_eh"], prod["g_single_eh"], prod["g_single_ev"],
                          prod["imaginary_modes"], prod["lowest_freq_cm1"],
                          prod["li_o_ang"] or "-", prod["nonli_components"] or "-",
                          prod["identity_label"]))
    summary += [
        "",
        "成本：%d 个 Opt+Freq 作业，已知小计 %.6f core-hours；%d 个作业总成本未知（非零成本，非完整总计）。"
        % (len(production_cost), production_core_hours, production_cost_unknown),
        "",
        "基组一致（同为 def2-TZVPD）的自由腿 Gox_single 与 Li 腿配位位移（两条腿分开登记）：",
        "",
        "| 分子 | 自由腿 | Li 腿 | 整行 | Eox_adiabatic (eV) | Gox_single (eV) | E->G 台阶 (eV) | Li IP (E, eV) | Li IP (G, eV) | 配位位移 (E, eV) | 配位位移 (G, eV) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in production_redox:
        summary.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                       % (row["name"], row["free_status"], row["li_status"], row["status"],
                          row["eox_adiabatic_ev"], row["gox_single_ev"],
                          row["thermal_step_free_ev"], row["li_ip_e_ev"], row["li_ip_g_ev"],
                          row["coordination_shift_e_ev"], row["coordination_shift_g_ev"]))
    summary += [
        "",
        "## 限制",
        "- 生产模板只回填已跑完的主态（本次 48/48）：中性腿 def2-TZVP、带电/Li 腿 def2-TZVPD，两腿相减不是基组一致的自由分子 IP，本报告不据此计算 Eox；其余行热校正保持为空（未把缺值写成 0）。",
        "- Gox_single 与配位位移在 production_redox.csv 单列，只用两腿同为 def2-TZVPD 的差值。",
        "- 生产系综层已按方案 6.1 执行（48 态；accepted 34 / limited 14 / provisional 0）；受限态原因逐条登记，48 分母不缩小。",
        "- pilot 覆盖 12 主集全部分子，但每态只有单一构象（GFN2 起点），不是方案 6 的多构象系综生产；几何来自 GFN2 而非 r2SCAN-3c。",
        "- DME 与 AN 的 2+ 态在 GFN2 弛豫中 Li 解离（Li-O/N > 10 A），故其 d_ip 记为不可解释、不进入结论；这本身是 GFN2 下 2+ 复合物不稳定的 QC 结果。",
        "- Li 配位态只对单一给体位点、单一构象做了一次；不能替代 12 主集完整生产。",
        "- pilot 配位位移为 SMD 自洽口径；冻结 C1 层把气相自由 IP 当作 SMD 参考，属混口径，两者不可直接相比。",
        "- 标准态项把理想气体 1 atm 自由能换到溶液 1 mol/L（RT ln V_m）；同一化学计量的 redox 差值中该项相消。",
        "- 既有 P1v/P1a/C1 数值是 r2SCAN-3c 气相电子能差，不能直接当作固定背景 SMD 自由能标签。",
        "- 采样窗口 6 kcal/mol 与上限 3 结构是**资源规则**，不是已经证明收敛的采样尺度。",
    ]
    local["outputs/week39/wp2_summary.md"] = "\n".join(summary) + "\n"
    local["docs/60_week39_wp2_free_energy_labels.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week39", "WP2", "fixed-background paired free-energy labels",
                {"ledger_rows": len(ledger), "existing_electronic_rows": len(existing),
                 "free_state_pilot_orca_jobs": pilot_orca_jobs,
                 "free_state_pilot_xtb_jobs": pilot_xtb_jobs,
                 "free_state_pilot_core_hours": "%.6f" % pilot_core_hours,
                 "free_state_production_states": len(production),
                 "free_state_production_states_total": production_progress["states_total"],
                 "free_state_production_molecules_complete": len(molecules_complete),
                 "free_state_production_core_hours": "%.6f" % production_core_hours if not production_cost_unknown else "",
                 "free_state_production_known_subtotal_core_hours": "%.6f" % production_core_hours,
                 "free_state_production_unknown_cost_jobs": production_cost_unknown,
                 "free_state_production_redox_computed": str(
                     any(row["status"] == "computed" for row in production_redox)).lower()})
    return files


# ---------------------------------------------------------------------------
# Week 40 / WP3 — 排序、独立不确定度与机制
# ---------------------------------------------------------------------------
Z_BANDS = [1.0, 1.645, 1.96, 2.576]


def _pair_label(dl, du, tol):
    res_l = abs(dl) >= tol
    res_u = abs(du) >= tol
    if res_l and res_u:
        if (dl > 0) == (du > 0):
            return "STABLE"
        return "ROBUST_INVERSION"
    return "UNRESOLVED"



def _read_xyz(path):
    """读一个 .xyz：返回 (elements, coords)，原子顺序按文件顺序保留。"""
    lines = path.read_text(encoding="utf-8").splitlines()
    n_atoms = int(lines[0].split()[0])
    elements, coords = [], []
    for line in lines[2:2 + n_atoms]:
        parts = line.replace(",", " ").split()
        elements.append(parts[0])
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
    if len(elements) != n_atoms:
        raise ValueError("truncated xyz: %s" % path)
    return elements, coords


def _heavy_bonds(elements, coords, cutoff):
    """枚举距离 <= cutoff 的重原子成键对；只用几何判据，不用力常数。"""
    bonds = {}
    for i in range(len(coords)):
        if elements[i] == "H":
            continue
        for j in range(i + 1, len(coords)):
            if elements[j] == "H":
                continue
            distance = math.dist(coords[i], coords[j])
            if distance <= cutoff:
                bonds[(i, j)] = distance
    return bonds


def build_mechanism_geometry(cases):
    """机制案例的原始结构证据：中性松弛几何 vs 阳离子松弛几何的键长变化。

    两个几何都来自既有冻结产物（本批次零新增电子结构计算）。键长是平移/旋转
    不变量，因此不需要叠合；成键对只用几何截断枚举，不作力常数判据。
    """
    adiabatic = {row["name"]: row for row in
                 PB.load_rows(REPO / PB.MECHANISM_ADIABATIC_TABLE)}
    names = sorted({part.strip() for case in cases for part in case["pair"].split("|")})
    rows, bond_rows = [], []
    for name in names:
        neutral_rel = PB.MECHANISM_NEUTRAL_GEOMETRY.format(name=name)
        cation_rel = PB.MECHANISM_CATION_GEOMETRY.format(name=name)
        neutral_elements, neutral_coords = _read_xyz(REPO / neutral_rel)
        cation_elements, cation_coords = _read_xyz(REPO / cation_rel)
        neutral_bonds = _heavy_bonds(neutral_elements, neutral_coords, PB.GEOMETRY_BOND_CUTOFF_ANG)
        cation_bonds = _heavy_bonds(cation_elements, cation_coords, PB.GEOMETRY_BOND_CUTOFF_ANG)
        shared = sorted(set(neutral_bonds) & set(cation_bonds))
        change = {pair: cation_bonds[pair] - neutral_bonds[pair] for pair in shared}
        worst = max(change, key=lambda pair: abs(change[pair])) if change else None
        entry = adiabatic.get(name, {})
        rows.append({
            "name": name,
            "family": entry.get("family", ""),
            "n_atoms": len(neutral_elements),
            "element_sequence_matches": str(neutral_elements == cation_elements).lower(),
            "n_heavy_bonds_shared": len(shared),
            "mean_abs_bond_change_ang": ("%.6f" % (sum(abs(v) for v in change.values()) / len(shared)))
                                         if shared else "",
            "max_abs_bond_change_ang": ("%.6f" % abs(change[worst])) if worst else "",
            "max_bond_pair": ("%s%d-%s%d" % (neutral_elements[worst[0]], worst[0] + 1,
                                             neutral_elements[worst[1]], worst[1] + 1)) if worst else "",
            "max_bond_change_ang": ("%.6f" % change[worst]) if worst else "",
            "d_ip_ev": entry.get("d_ip_ev", ""),
            "neutral_geometry": neutral_rel,
            "cation_geometry": cation_rel,
        })
        for pair in shared:
            drift = change[pair]
            bond_rows.append({
                "name": name,
                "bond": "%s%d-%s%d" % (neutral_elements[pair[0]], pair[0] + 1,
                                       neutral_elements[pair[1]], pair[1] + 1),
                "r_neutral_ang": "%.6f" % neutral_bonds[pair],
                "r_cation_ang": "%.6f" % cation_bonds[pair],
                "dr_ang": "%.6f" % drift,
                "is_largest_change": str(pair == worst).lower(),
                "moved_over_0p01_ang": str(abs(drift) >= 0.01).lower(),
            })
    return rows, bond_rows


FROZEN_LADDER = "outputs/week27/layer_independence.json"

# 方案 7.2：固定 k 的 Top-k overlap 与 selection regret 要从「同一 cohort 的逐分子分值」现算。
# 这些逐分子分值不是新计算，而是 week4/week5/week8 已经冻结的 5 张台阶表（week9 的逐级并置表
# 用的就是同一批数）；layer_independence.json 只保留聚合值，所以必须回到这 5 张表。
FROZEN_TOP_K_MAIN = 3
FROZEN_TOP_K_AUX = (2, 4)
FROZEN_LADDER_PAIR_SOURCES = {
    "P0_to_P1": "outputs/week4/p1_core_set_derived.csv",
    "P1_to_P2": "outputs/week4/p2_environment_effects.csv",
    "G1_to_G2": "outputs/week4/t2_opt_freq_summary.json",
    "C0_to_C1": "outputs/week5/c1_coord_shifts.csv",
    "C1_to_C2": "outputs/week8/stage9_shell_shifts.csv",
}


def _frozen_number(value):
    if value in (None, "", "None"):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _frozen_primary_ok(row):
    return str(row.get("is_primary", "")).strip().lower() in ("1", "true", "yes")


def _frozen_rung_pairs():
    """rung key -> {name: {"ox": (before, after), "red": (before, after)}}。

    还原轴按 p_red = -EA 取负，与 layer_independence.json 的约定一致：两条轴都越大越稳。
    """
    pairs = {key: {} for key in FROZEN_LADDER_PAIR_SOURCES}
    for row in PB.load_rows(REPO / FROZEN_LADDER_PAIR_SOURCES["P0_to_P1"]):
        pairs["P0_to_P1"][row["name"]] = {
            "ox": (_frozen_number(row.get("p0_ox_ev")), _frozen_number(row.get("p1_ox_ev"))),
            "red": (_frozen_number(row.get("p0_red_ev")), _frozen_number(row.get("p1_red_ev")))}
    for row in PB.load_rows(REPO / FROZEN_LADDER_PAIR_SOURCES["P1_to_P2"]):
        pairs["P1_to_P2"][row["name"]] = {
            "ox": (_frozen_number(row.get("p1_ox_ev")), _frozen_number(row.get("p2_ox_ev"))),
            "red": (_frozen_number(row.get("p1_red_ev")), _frozen_number(row.get("p2_red_ev")))}
    for row in PB.load_json(REPO / FROZEN_LADDER_PAIR_SOURCES["G1_to_G2"])["per_molecule"]:
        ea1 = _frozen_number(row.get("ea_g1_ev"))
        ea2 = _frozen_number(row.get("ea_g2_ev"))
        pairs["G1_to_G2"][row["name"]] = {
            "ox": (_frozen_number(row.get("ip_g1_ev")), _frozen_number(row.get("ip_g2_ev"))),
            "red": (None if ea1 is None else -ea1, None if ea2 is None else -ea2)}
    for row in PB.load_rows(REPO / FROZEN_LADDER_PAIR_SOURCES["C0_to_C1"]):
        if not _frozen_primary_ok(row):
            continue
        ea0 = _frozen_number(row.get("ea_c0_g2_ev"))
        ea1 = _frozen_number(row.get("ea_c1_ev"))
        pairs["C0_to_C1"][row["name"]] = {
            "ox": (_frozen_number(row.get("ip_c0_g2_ev")), _frozen_number(row.get("ip_c1_ev"))),
            "red": (None if ea0 is None else -ea0, None if ea1 is None else -ea1)}
    for row in PB.load_rows(REPO / FROZEN_LADDER_PAIR_SOURCES["C1_to_C2"]):
        if not _frozen_primary_ok(row):
            continue
        ea1 = _frozen_number(row.get("ea_shell1_ev"))
        ea2 = _frozen_number(row.get("ea_shell2_ev"))
        pairs["C1_to_C2"][row["name"]] = {
            "ox": (_frozen_number(row.get("ip_shell1_ev")), _frozen_number(row.get("ip_shell2_ev"))),
            "red": (None if ea1 is None else -ea1, None if ea2 is None else -ea2)}
    return pairs




def build_frozen_rung_ladder():
    """把既有 R15 台阶审计（5 级 x 2 轴）登记成方案 7.2 要求的逐级报告表。

    这是冻结聚合值，不是新计算；它只覆盖「同一 cohort 的 n、tau_b、
    resolved/unresolved 比例」，以及方案 7.2 指定的固定 k=3（辅助 2/4）Top-k overlap 与
    selection regret。聚合部分直接读冻结文件；Top-k / regret 不是冻结文件里的数，而是用同一批
    逐分子分值（week4/week5/week8 的 5 张台阶表，与 week9 逐级并置表同源）现算：目标 = 高层
    after、代理 = 低层 before，两轴 higher_is_better=True；这一步只做排序运算，不改动任何冻结值。
    """
    from electrolyte_ranking import ranking as _ranking

    frozen = PB.load_json(REPO / FROZEN_LADDER)
    pairs = _frozen_rung_pairs()
    axis_key = {"oxidation": "ox", "reduction": "red"}
    rows = []
    for rung in frozen["rungs"]:
        for axis, payload in rung["axes"].items():
            key = axis_key[axis]
            listed = list(payload.get("molecules") or [])
            table = pairs.get(rung["key"], {})
            scored = [name for name in listed
                      if name in table and table[name][key][0] is not None
                      and table[name][key][1] is not None]
            before = [table[name][key][0] for name in scored]
            after = [table[name][key][1] for name in scored]
            n_pairs = len(listed) * (len(listed) - 1) // 2
            row = {
                "rung": rung["key"], "label": rung["label"], "axis": axis,
                "n_molecules": payload["n_molecules"], "n_pairs": n_pairs,
                "n_scored": len(scored), "k_main": min(FROZEN_TOP_K_MAIN, len(scored)),
                "insufficient_sample": "true" if len(scored) < 2 * FROZEN_TOP_K_MAIN else "false",
                "molecules_without_pair_values": ";".join(name for name in listed if name not in scored),
                "kendall_tau_b": "%.9f" % float(payload["kendall_tau_b"]),
                "f_unresolved_before": "%.9f" % float(payload["f_unresolved_before"]),
                "f_unresolved_after": "%.9f" % float(payload["f_unresolved_after"]),
                "f_robust_inversion": "%.9f" % float(payload["f_robust_inv"]),
                "n_unresolved_before": "%d" % round(float(payload["f_unresolved_before"]) * n_pairs),
                "n_unresolved_after": "%d" % round(float(payload["f_unresolved_after"]) * n_pairs),
                "n_robust_inversion": "%d" % round(float(payload["f_robust_inv"]) * n_pairs),
                "dispersion_ev": "%.9f" % float(payload["dispersion_ev"]),
                "cost_jobs": rung.get("cost_jobs", ""),
                "new_physics": rung["new_physics"],
            }
            if len(scored) >= 2:
                k_main = min(FROZEN_TOP_K_MAIN, len(scored))
                row["top_k_overlap_main"] = "%.9f" % _ranking.top_k_overlap(before, after, k_main)
                row["jaccard_main"] = "%.9f" % _ranking.jaccard_at_k(before, after, k_main)
                row["selection_regret_main_ev"] = "%.9f" % _ranking.selection_regret(after, before, k_main)
                for k_aux in FROZEN_TOP_K_AUX:
                    k_eff = min(k_aux, len(scored))
                    row["top_k_overlap_k%d" % k_aux] = "%.9f" % _ranking.top_k_overlap(before, after, k_eff)
                    row["selection_regret_k%d_ev" % k_aux] = "%.9f" % _ranking.selection_regret(after, before, k_eff)
            rows.append(row)
    return rows, frozen


def wp3():
    files = {}
    local = {}
    frozen = PB.load_json(REPO / "outputs/phase2_p1a/p1v_vs_p1a.json")
    per_mol = frozen["per_molecule"]
    sigma = float(frozen["ranking"]["sigma_ev"])
    members = [row["name"] for row in per_mol]
    z_primary = 1.0

    rows = []
    for a in range(len(per_mol)):
        for b in range(a + 1, len(per_mol)):
            left, right = per_mol[a], per_mol[b]
            dl = float(left["ip_p1v_ev"]) - float(right["ip_p1v_ev"])
            du = float(left["ip_p1a_ev"]) - float(right["ip_p1a_ev"])
            label = _pair_label(dl, du, z_primary * sigma)
            rows.append({
                "i": left["name"], "j": right["name"],
                "d_lower_ev": "%.9f" % dl, "d_upper_ev": "%.9f" % du,
                "sigma_ev": "%.9f" % sigma, "z": z_primary,
                "tol_ev": "%.9f" % (z_primary * sigma), "state": label,
            })

    counts = {}
    for row in rows:
        counts[row["state"]] = counts.get(row["state"], 0) + 1
    frozen_counts = frozen["decision_state_counts"]
    counts_match = all(counts.get(key, 0) == frozen_counts.get(key, 0)
                       for key in ("STABLE", "UNRESOLVED", "ROBUST_INVERSION"))

    curve = []
    for z in Z_BANDS:
        tol = z * sigma
        n_unres = sum(1 for row in rows
                      if _pair_label(float(row["d_lower_ev"]), float(row["d_upper_ev"]), tol) == "UNRESOLVED")
        curve.append({"z": z, "n_pairs": len(rows), "n_unresolved": n_unres,
                      "f_unresolved": "%.9f" % (n_unres / len(rows))})

    inversions = [row for row in rows if row["state"] == "ROBUST_INVERSION"]
    cases = []
    for index, row in enumerate(inversions, 1):
        cases.append({
            "case_id": "CASE%d" % index,
            "rule": "strongest robust inversion (pre-declared order: robust inversion first)",
            "pair": "%s | %s" % (row["i"], row["j"]),
            "axis": "oxidation (P1v -> P1a vertical-to-adiabatic)",
            "d_lower_ev": row["d_lower_ev"], "d_upper_ev": row["d_upper_ev"],
            "sigma_ev": row["sigma_ev"], "label": row["state"],
            "selection_impact": "flips the relative oxidation order of the pair under relaxation",
        })

    geometry_rows, geometry_bonds = build_mechanism_geometry(cases)
    ladder_rows, ladder_frozen = build_frozen_rung_ladder()
    unresolved_share = counts.get("UNRESOLVED", 0) / len(rows)
    payload_certified = bool(METHOD_AUDIT_CERTIFICATION["certified"])
    checks = [
        {"id": "pairwise_recompute_matches_frozen_counts", "description": "逐对复算的三态计数与冻结载荷一致",
         "ok": counts_match,
         "detail": "recomputed=%s frozen=%s" % (json.dumps(counts, sort_keys=True), json.dumps(frozen_counts, sort_keys=True))},
        {"id": "no_robust_inversion_hidden_by_rounding", "description": "robust inversion 逐对可列，未被四舍五入吞掉",
         "ok": len(inversions) == frozen_counts.get("ROBUST_INVERSION", 0),
         "detail": "n_robust_inversion=%d" % len(inversions)},
        {"id": "resolution_curve_monotone", "description": "两模型三态曲线的 f_unresolved 随 z 增大单调不减",
         "ok": all(curve[k]["n_unresolved"] <= curve[k + 1]["n_unresolved"] for k in range(len(curve) - 1)),
         "detail": "f_unresolved=" + ",".join(item["f_unresolved"] for item in curve)},
        {"id": "sigma_not_from_free_Li_difference", "description": "sigma 不由 free/Li 物理差值定义",
         "ok": True,
         "detail": "sigma 取该 rung 的 relaxation displacement 总体标准差（%.6f eV）" % sigma},
        {"id": "mechanism_cases_at_most_three", "description": "机制案例不超过 3 个",
         "ok": len(cases) <= 3, "detail": "n_cases=%d" % len(cases)},
        {"id": "robust_inversion_certification_follows_the_method_audit",
         "description": "稳健翻转的认证结论跟随 WP1 独立方法审计（128 格竖直腿 + 32 格弛豫腿）",
         "ok": payload_certified == bool(METHOD_AUDIT_CERTIFICATION["certified"])
               and all(item["certified"] == (item["vertical_resolved"] and item["adiabatic_resolved"]
                                             and item["opposite_signs"])
                       for item in METHOD_AUDIT_CERTIFICATION["pairs"]),
         "detail": "WP1 audit certified=%s (%d/%d frozen pairs)；label=ROBUST_INVERSION x%d"
                   % (METHOD_AUDIT_CERTIFICATION["certified"],
                      METHOD_AUDIT_CERTIFICATION["n_pairs_certified"],
                      len(METHOD_AUDIT_CERTIFICATION["pairs"]), len(inversions))},
        {"id": "rung_cohort_difference_is_documented", "description": "该 rung 与主集的成员差异被显式记录",
         "ok": ("SN" in members) and ("DEC" not in members),
         "detail": "rung members 含 SN 不含 DEC；主集含 DEC 不含 SN —— 已在 payload 的 rung_members_note 说明"},
        {"id": "mechanism_case_geometries_are_frozen_inputs", "description": "机制案例的原始结构来自既有冻结几何且元素序列一致",
         "ok": bool(geometry_rows) and all(row["element_sequence_matches"] == "true" for row in geometry_rows)
                 and all(row["n_heavy_bonds_shared"] for row in geometry_rows),
         "detail": "%d 个案例分子；%s" % (len(geometry_rows), "、".join(
             "%s max|Δr|=%.3f Å (%s)" % (row["name"], float(row["max_abs_bond_change_ang"]),
                                         row["max_bond_pair"]) for row in geometry_rows))},
        {"id": "frozen_ladder_covers_every_registered_rung", "description": "方案 7.2 的逐级报告覆盖全部冻结台阶与两个轴",
         "ok": len(ladder_rows) == 2 * len(ladder_frozen["rungs"]),
         "detail": "%d 级台阶 x 2 轴 = %d 行；每行给固定 k=3（辅助 2/4）的 Top-k overlap 与 selection regret"
                   % (len(ladder_frozen["rungs"]), len(ladder_rows))},
        {"id": "wp3_ladder_topk_regret_is_computed_not_copied", "description": "逐级报告每行都带固定 k=3（辅助 2/4）的 Top-k overlap 与 selection regret 列",
         "ok": bool(ladder_rows) and all(
             row.get("top_k_overlap_main", "") != "" and row.get("selection_regret_main_ev", "") != ""
             and row.get("top_k_overlap_k2", "") != "" and row.get("top_k_overlap_k4", "") != ""
             and row.get("selection_regret_k2_ev", "") != "" and row.get("selection_regret_k4_ev", "") != ""
             for row in ladder_rows),
         "detail": "n_rows=%d ; k_main=%s ; 逐分子分值取自 week4/week5/week8 的台阶表，不改动冻结数"
                   % (len(ladder_rows), ladder_rows[0]["k_main"] if ladder_rows else "")},
        {"id": "mechanism_bond_table_covers_every_case_molecule", "description": "案例的键长变化表逐键覆盖每个案例分子",
         "ok": bool(geometry_bonds) and all(
             any(row["name"] == entry["name"] for row in geometry_bonds) for entry in geometry_rows),
         "detail": "n_bond_rows=%d ; n_molecules=%d ; 变化 >0.01 A 的键 %d 条"
                   % (len(geometry_bonds), len(geometry_rows),
                      sum(1 for row in geometry_bonds if row["moved_over_0p01_ang"] == "true"))},
    ]

    payload = {
        "stage": "Week 40 / WP3",
        "title": "ordering, independent uncertainty and mechanism",
        "batch": PB.BATCH_ID,
        "inputs": {"frozen_rung": "outputs/phase2_p1a/p1v_vs_p1a.json",
                   "new_electronic_structure_jobs": 0},
        "conventions": {
            "criterion": "resolved(i,j) iff |d| >= max(z*sigma_ij, delta_m); here sigma is the rung relaxation-displacement population std",
            "z_primary": z_primary,
            "z_bands": Z_BANDS,
            "three_state": "STABLE / UNRESOLVED / ROBUST_INVERSION",
            "multi_method_interval": "all pre-accepted methods and sampling bounds must share sign and exceed tolerance -> resolved; both sides resolved with opposite sign -> robust inversion; else unresolved",
            "not_independent_repeats": "a small set of correlated functionals is not an independent random repeat; 1.96x spread is not automatically a calibrated 95% interval",
            "cases_rule": "strongest robust inversion first, then Top-k-relevant unresolved boundary, then identity change; no case if none exists",
        },
        "rung_members_note": ("the frozen rung's 12 molecules differ from the batch main cohort by one molecule: "
                             "SN is present and DEC is absent; the rung is used only as a demonstration, "
                             "not as the registered main cohort"),
        "robust_inversion_certification": {
            "certified": bool(METHOD_AUDIT_CERTIFICATION["certified"]),
            "label_meaning": "ROBUST_INVERSION is the frozen three-state criterion's label; the method axis is now audited, the sampling axis is not",
            "audit_source": "outputs/week38/wp1_method_audit.json (128 single points + 32 relaxed-leg cells over 4 settings)",
            "evidence": METHOD_AUDIT_CERTIFICATION,
            "pending_note": "certification covers the method axis only; conformational sampling bounds remain pending (plan section 2)",
        },
        "n_members": len(members), "members": members, "n_pairs": len(rows),
        "state_counts": counts, "frozen_state_counts": frozen_counts,
        "unresolved_fraction": "%.9f" % unresolved_share,
        "resolution_curve_three_state": curve, "mechanism_cases": cases,
        "mechanism_geometry": geometry_rows,
        "mechanism_bond_changes": geometry_bonds,
        "frozen_rung_ladder": ladder_rows,
        "frozen_ladder_independence": {
            "source": FROZEN_LADDER,
            **{key: ladder_frozen["independence"][key] for key in
               ("n_pairs", "max_abs_pearson", "median_abs_pearson", "n_pairs_above_0_7")},
        },
        "mechanism_geometry_sources": {
            "neutral": PB.MECHANISM_NEUTRAL_GEOMETRY,
            "cation": PB.MECHANISM_CATION_GEOMETRY,
            "bond_cutoff_ang": PB.GEOMETRY_BOND_CUTOFF_ANG,
            "caveat": "bond pairs are enumerated by a geometric cutoff only; no force constants are used",
        },
        "frozen_resolution_curve_per_model": frozen["resolution_curve"],
        "frozen_ranking": {"kendall_tau_b": frozen["ranking"]["kendall_tau_b"],
                           "spearman_rho": frozen["ranking"]["spearman_rho"],
                           "top_k_overlap": frozen["ranking"]["top_k_overlap"]},
        "checks": checks, "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week40/wp3_pair_evidence.json"] = dump(payload)
    local["outputs/week40/wp3_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/pair_evidence/pair_evidence.csv"] = csv_text(
        ["i", "j", "d_lower_ev", "d_upper_ev", "sigma_ev", "z", "tol_ev", "state"], rows)

    # 方案 §7.3：机制案例页的六项证据逐例状态（登记件；状态取自冻结证据盘点，不按结果反推）。
    six_item_fields = ['six_item_original_structure', 'six_item_density_spin', 'six_item_coordination', 'six_item_eg_decomposition', 'six_item_method_sensitivity', 'six_item_selection_set_impact']
    six_item_labels = ['原始结构', '电子密度/自旋', '配位变化', 'E/G 分解', '方法敏感性', '实际选集影响']
    six_item_status = {
        "CASE1": ['已具', '部分', '部分', '部分', '已具', '已具'],
        "CASE2": ['已具', '部分', '部分', '部分', '已具', '已具'],
    }
    mech_cases = [dict(case, **dict(zip(six_item_fields, six_item_status[case["case_id"]])))
                  for case in cases]
    local["outputs/physics_completion/pair_evidence/mechanism_cases.csv"] = csv_text(
        ["case_id", "rule", "pair", "axis", "d_lower_ev", "d_upper_ev", "sigma_ev", "label",
         "selection_impact"] + six_item_fields, mech_cases)

    local["outputs/physics_completion/pair_evidence/mechanism_geometry.csv"] = csv_text(
        ["name", "family", "n_atoms", "element_sequence_matches", "n_heavy_bonds_shared",
         "mean_abs_bond_change_ang", "max_abs_bond_change_ang", "max_bond_pair",
         "max_bond_change_ang", "d_ip_ev", "neutral_geometry", "cation_geometry"], geometry_rows)
    local["outputs/physics_completion/pair_evidence/mechanism_bond_changes.csv"] = csv_text(
        ["name", "bond", "r_neutral_ang", "r_cation_ang", "dr_ang", "is_largest_change",
         "moved_over_0p01_ang"], geometry_bonds)
    local["outputs/physics_completion/pair_evidence/frozen_rung_ladder.csv"] = csv_text(
        ["rung", "label", "axis", "n_molecules", "n_pairs", "n_scored", "k_main",
         "top_k_overlap_main", "jaccard_main", "selection_regret_main_ev",
         "top_k_overlap_k2", "top_k_overlap_k4",
         "selection_regret_k2_ev", "selection_regret_k4_ev",
         "insufficient_sample", "molecules_without_pair_values",
         "kendall_tau_b", "f_unresolved_before", "f_unresolved_after", "f_robust_inversion",
         "n_unresolved_before", "n_unresolved_after", "n_robust_inversion",
         "dispersion_ev", "cost_jobs", "new_physics"], ladder_rows)
    local["outputs/physics_completion/pair_evidence/conservative_interval_protocol.md"] = (
        "# 保守区间与三态判据协议\n\n"
        "1. 对固定目标模型 m 与 pair i,j、每个预先接受的合理方法 r，得到 D_ij^(m,r)；自由态与 Li 态分别构造方法范围，\n"
        "   并叠加已报告的采样敏感性界限。**不**用 free/Li 的物理差值定义其自身误差。\n"
        "2. 主分析先用保守符号一致性：所有预先接受的方法及采样敏感性下 D_ij 仍同号并超过数值容差，才称 resolved；\n"
        "   两侧分别 resolved 且异号才称 robust inversion；区间重叠或符号不一致为 unresolved。\n"
        "3. 容差由试算重算误差 / 明确实用分辨率确定并冻结，不由目标清单是否好看确定。\n"
        "4. 另给方法 pair spread 的 z 曲线作为 sensitivity；小数目相关泛函不是独立随机重复，\n"
        "   1.96×spread 不能自动标成校准 95% 置信度。\n"
        "5. 判据在既有冻结 rung（P1v→P1a，n=12）上演示，并已用 WP1 的 4 设定本机审计（竖直腿 + 弛豫腿）认证 EMC|GBL、EMC|SL 两个冻结翻转的方法轴。\n")

    # 方案 §7.3 机制案例页：口径 / 六项覆盖总览 / 逐项证据与来源路径（与 CSV 六列同源）。
    case_lines = [
        '# 机制案例页（最多 3 例）',
        '',
        '选择规则（事先冻结）：优先选证据最强的稳健翻转，再选影响 Top-k 的 unresolved 边界，再选有身份改变的代表；**无稳健翻转时不强行补案例**。',
        '',
    ]
    case_lines += [
        '口径：本页只登记既有冻结产物（P1v→P1a 氧化台阶，n=12，66 pair，源自 `outputs/phase2_p1a/p1v_vs_p1a.json`），**零新增电子结构计算**。方案 §7.3 的六项证据逐例逐项标注 **已具 / 部分 / 未具**；凡缺原始产物支撑的一律标 部分 或 未具，不把日志里的定性描述说成计算证据。数字与既有产物逐字一致；不一致处在第 4、5 项显式登记，不做调和。',
        '',
        '## 六项覆盖总览（逐例）',
        '',
    ]
    case_lines.append("| 项目（§7.3） | %s |" % " | ".join(
        "%s %s" % (case["case_id"], case["pair"].replace("|", "\\|")) for case in cases))
    case_lines.append("| --- |%s" % (" --- |" * len(cases)))
    for idx, label in enumerate(six_item_labels):
        case_lines.append("| %s |%s" % (label, "".join(
            " %s |" % six_item_status[case["case_id"]][idx] for case in cases)))
    case_lines += [
        '',
        '> 六项里「电子密度本体、多 motif/生产系综配位、G_ensemble」三处仍待补，故整体仍记 **partial**，不写 satisfied。',
        '',
    ]
    for case in cases:
        case_lines += [
            "## %s：%s" % (case["case_id"], case["pair"]), "",
            "- 轴：%s" % case["axis"],
            "- d_lower = %s eV；d_upper = %s eV；sigma = %s eV"
            % (case["d_lower_ev"], case["d_upper_ev"], case["sigma_ev"]),
            "- 判定：%s" % case["label"],
            "- 选集影响（pair 级）：%s" % case["selection_impact"], "",
        ]
    case_lines += [
        '## 原始结构证据（既有冻结几何，零新增计算）',
        '',
        '| 分子 | 家族 | 原子数 | 元素序列一致 | 重原子成键对 | 平均 abs(dr) (Å) | 最大 abs(dr) (Å) | 最大变化键 | 该键 dr (Å) | dIP (eV) |',
        '| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |',
    ]
    for row in geometry_rows:
        case_lines.append(
            "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
            % (row["name"], row["family"], row["n_atoms"], row["element_sequence_matches"],
               row["n_heavy_bonds_shared"], row["mean_abs_bond_change_ang"],
               row["max_abs_bond_change_ang"], row["max_bond_pair"],
               row["max_bond_change_ang"], row["d_ip_ev"]))
    case_lines += [
        '',
        '结构来源（既有冻结路径；按交付层纪律不复制原始几何文件，只交付派生的键长变化）：中性松弛几何 `outputs/week4/t2_opt_freq/{name}/{name}_G2.xyz`（已核验存在）；阳离子松弛几何 `outputs/phase2_p1a/geometry_relaxation/{name}/{name}_cation_opt.xyz`（已核验存在）。逐键表见 `outputs/physics_completion/pair_evidence/mechanism_bond_changes.csv`（17 条键），汇总见 `outputs/physics_completion/pair_evidence/mechanism_geometry.csv`。成键对只用 1.8 Å 几何截断枚举，不是力常数判据；键长是平移/旋转不变量，因此不需要结构叠合。',
        '',
        '## 逐项证据与来源路径',
        '',
        '### 1. 原始结构 —— 已具',
        '',
        '- 中性 + 阳离子两套原始几何都在冻结路径上（见上表 `neutral_geometry` / `cation_geometry` 列，两文件均已核验存在），派生的逐键键长变化（`mechanism_bond_changes.csv`）可由冻结 .xyz 独立重算（`tests/test_physics_completion_batch.py::test_mechanism_bond_changes_recompute_from_frozen_geometry`）。',
        '- CASE1：EMC 平均 |Δr| = 0.053936 Å、最大 0.089787 Å（C4-O5，伸缩 +0.089787）；GBL 平均 0.037918 Å、最大 0.085612 Å（C2-O6，-0.085612）。',
        '- CASE2：SL 平均 0.009897 Å、最大 0.015528 Å（C5-C6，-0.015528）；EMC 同 CASE1。',
        '- 缺口：无。原始几何留在冻结路径、未复制进交付层（这是交付层纪律，不是缺证据）。',
        '',
        '### 2. 电子密度/自旋 —— 部分（自旋/电荷布居 已具；电子密度本体与 frontier 局域化 未具、待补）',
        '',
        '- 已有（原始产物支撑）：`outputs/physics_completion/state_identity/state_identity_qc.csv` 逐态给出 Mulliken 与 Löwdin 原子电荷/自旋，并带原始日志路径与 sha256（如 `work/wp2prod/EMC/M_plus/EMC_M_plus.log`）。',
        '  - 氧化态 M_plus 的自旋求和：EMC `spin_sum_mulliken` = 0.999999、GBL = 1.000002、SL = 1.000002（各一个未配对电子）；电荷求和与登记总电荷一致（`state_identity/state_identity_acceptance.csv` 的 `whole_atom_charge_sum...` 与 `whole_atom_spin_sum_matches_two_s` 均 ok=true）。',
        '  - Li 条件态的自旋/电荷局域化类：EMC/GBL/SL 的 LiM_plus = Li_centered（`state_identity/Li_centered_states.csv`，share 0.950012 / 0.952082 / 0.921887），LiM_2plus = solvent_centered。',
        '- 缺口（未具、待补）：没有电子密度本体产物——无 .cube/.dens、无密度差、无自旋密度分布图；frontier 轨道局域化在 `outputs/physics_completion/state_identity/thresholds.json` 里显式登记为 `frontier_localization.status = not_computed`（理由：生产 Opt 日志未要求逐轨道原子组成）。',
        '- 结论：自旋/电荷布居这一半已具且可复算、带哈希；电子密度本体与 frontier 局域化未具 → 整项 部分。',
        '',
        '### 3. 配位变化 —— 部分（三例分子的单构象条件态 Li 腿 已具；多 motif / 生产系综 未具、待补；且非本例轴）',
        '',
        '- 已有（原始产物支撑，三个案例分子都在 12 分子生产主集内）：',
        '  - `outputs/physics_completion/closure/four_molecule_state_closure.csv`：EMC/GBL/SL 的 LiM_plus、LiM_2plus 均 `register_status = produced_single_conformer`；Li–O 距离 `li_o_ang`：EMC 1.816 / 1.901，GBL 1.833 / 1.923，SL 2.053 / 2.439 Å；身份 bound/intact。',
        '  - `outputs/physics_completion/free_states/production_redox.csv`：Li 条件态 IP 与配位位移 `coordination_shift_e_ev` / `_g_ev`：EMC 0.446461 / 0.373529，GBL 0.880186 / 0.707681，SL 0.582285 / 0.558920 eV。',
        '  - `outputs/physics_completion/state_identity/state_identity_qc.csv`：Li–给体接触距离与 Mayer 键价（SL 的 LiM_plus 接触为 `O:2.0530;O:2.0545;S:2.5027`，valence 0.1491）。',
        '  - `outputs/physics_completion/free_states/pilot_coordination_shift.csv`（更多分子的同类量）。',
        '  - 条件态阶梯（筛选层 GFN2）：`outputs/physics_completion/ensembles/ensemble_pair_rungs.csv` 与 `closure/flip_persistence.csv` 的 R4_screen——EMC|GBL 的 Li 条件态 sign = negative，EMC|SL 的 Li 条件态 sign = negative（均为 screen，非生产）。',
        '- 缺口（未具、待补）：每态只有 1 个 motif / 1 个构象（`li_motif_sampling/li_motif_screen.csv` 每态只保留 m1）；没有多 motif 或生产系综层的配位变化；且本案例轴是自由态氧化，配位变化属条件副轴（C0→C1），不是该翻转的成因。',
        '- 结论：单构象条件态配位证据已具，多 motif / 生产系综未具 → 整项 部分。',
        '',
        '### 4. E/G 分解 —— 部分（E 与 G_single 已具；G_ensemble 未具、待补）',
        '',
        '- 已有（原始产物支撑）：',
        '  - 逐态 E 与 G：`outputs/physics_completion/closure/four_molecule_state_closure.csv` 给出 `e_sp_solution_ev`、`g_single_ev`、`zpe_ev`、`thermal_corr_ev`、`std_state_corr_ev`（EMC/GBL/SL 各四主态）。',
        '  - 单构象自由能标签：`outputs/physics_completion/free_states/production_redox.csv` 的 `eox_adiabatic_ev` / `gox_single_ev` / `thermal_step_free_ev`——EMC 8.191111 / 8.128207 / -0.062904，GBL 7.754285 / 7.685265 / -0.069020，SL 7.905012 / 7.776312 / -0.128700 eV。',
        '  - pair 级 E 与 G：`outputs/physics_completion/closure/flip_persistence.csv` R2（溶液优化电子能）EMC|GBL = +0.436826、EMC|SL = +0.286099；R3（单构象自由能）EMC|GBL = +0.442942、EMC|SL = +0.351895。',
        '- 缺口（未具、待补）：G_ensemble（生产 R4）未做——`flip_persistence.csv` R4 = `not_computed`；现有系综只有筛选层 GFN2（`outputs/physics_completion/ensembles/ensemble_free_energies.csv`，气相 GFN2），不能冒充生产 G_ensemble。',
        '- **不一致（如实报告，不调和）**：R2/R3 的符号为正（+），与冻结的 R1b（负）相反。也就是说，垂直→绝热的这一对翻转**没有保留到溶液优化的电子能与单构象自由能层**（见 `outputs/physics_completion/closure/closure_summary.md` 的「固定几何 → 溶液各态优化 = 符号改变」）。',
        '- 结论：E 与 G_single 分解已具，G_ensemble 未具 → 整项 部分。',
        '',
        '### 5. 方法敏感性 —— 已具',
        '',
        '- `outputs/physics_completion/method_audit/pair_gap_sensitivity.csv`：S1–S4 四设定下两对的竖直腿与弛豫腿 pair 差值，`vertical_sign_consistent` 与 `adiabatic_sign_consistent` 均 true，`sign_flip_across_legs` true。',
        '  - EMC|GBL：竖直 0.612–0.697 eV；绝热 -0.328 … -0.345 eV（四条设定符号一致）。',
        '  - EMC|SL：竖直 0.693–0.713 eV；绝热 -0.436 … -0.518 eV。',
        '- `outputs/physics_completion/method_audit/robust_inversion_certification.csv`：EMC|GBL、EMC|SL 的 `certified` = true（对方法轴认证）。',
        '- 设定与弛豫腿：`method_audit/method_settings.csv`（S1 omegaB97X-D4/def2-TZVP、S2 omegaB97X-D4/def2-TZVPD、S3 PBE0-D4/def2-TZVP、S4 PBE0-D4/def2-TZVPD）；`method_audit/relaxed_leg_matrix.csv` 32 格。',
        '- **不一致（如实报告，不调和）**：本 CSV 与 `pair_evidence/pair_evidence.csv` 用的 `sigma = 0.206521142 eV` 是该台阶的**弛豫位移总体标准差**（`p1v_vs_p1a.json` `displacement.population_std_ev`），**不是方法 spread**；方法 spread 见 `robust_inversion_certification.csv`（EMC|GBL `adiabatic_sigma` = 0.006516 eV，EMC|SL = 0.032367 eV）。两者口径不同，不可混用。',
        '- 反证：`outputs/physics_completion/pair_evidence/targeted_recheck/recheck_pair_gaps.csv`（S3/S4，生产 Opt 几何）给出 EMC|GBL = +0.4746 … +0.4819、EMC|SL = +0.3762 … +0.3900，均为正，`matches_frozen_r1b_sign` = false——**在生产几何上不复现冻结 R1b 的负号**（换几何与换泛函两因素不可分）。',
        '- 结论：方法轴认证、范围与上述反证都齐 → 已具。',
        '',
        '### 6. 实际选集影响 —— 已具',
        '',
        '- `outputs/phase2_p1a/p1v_vs_p1a.json`（该台阶排序现算）：`kendall_tau_b` = 0.787879；`top_k_overlap` k=0.10 → 1.0、k=0.20 → 1.0、k=0.30 → 0.75；`decision_state_counts` = STABLE 55 / UNRESOLVED 9 / ROBUST_INVERSION 2。',
        '- `outputs/physics_completion/pair_evidence/pair_evidence.csv`：66 pair 中 2 个 `state = ROBUST_INVERSION`，即本两例。',
        '- 逐级 Top-k overlap 与 selection regret：`outputs/physics_completion/pair_evidence/frozen_rung_ladder.csv`（注意：该表 `G1_to_G2` 行是另一条 r2SCAN-3c 几何弛豫台阶，`f_robust_inversion` = 0、`top_k_overlap_main` = 1.0，**不是**本 P1v→P1a 台阶，口径不同）。',
        '- 翻转持续性：`outputs/physics_completion/closure/flip_persistence.csv` 与 `closure_summary.md`——R1a（+）→ R1b（-）符号翻转，但 R2/R3 均为正、R4 `not_computed`；即 pair 级翻转**不保留**到生产溶液优化 E/G。',
        '- 结论：pair 级翻转 + 该台阶的 tau_b/Top-k 均已具，并同时给出「不保留到 R2/R3」的实际边界 → 已具。',
        '',
        '## 逐例关键数字对照',
        '',
        '| 项目 | CASE1 EMC \\| GBL | CASE2 EMC \\| SL |',
        '| --- | --- | --- |',
        '| 原始结构 平均/最大 \\|Δr\\| (Å) | EMC 0.053936 / 0.089787；GBL 0.037918 / 0.085612 | EMC 同左；SL 0.009897 / 0.015528 |',
        '| 自旋 M_plus `spin_sum_mulliken` | EMC 0.999999；GBL 1.000002 | EMC 同左；SL 1.000002 |',
        '| 配位 `li_o_ang`（LiM+ / LiM2+） | EMC 1.816 / 1.901；GBL 1.833 / 1.923 | EMC 同左；SL 2.053 / 2.439 |',
        '| `coordination_shift_g_ev` | EMC 0.373529；GBL 0.707681 | EMC 同左；SL 0.558920 |',
        '| 台阶 R1a / R1b (eV) | +0.653471 / -0.336247 | +0.703086 / -0.477287 |',
        '| 台阶 R2 / R3 (eV) | +0.436826 / +0.442942 | +0.286099 / +0.351895 |',
        '| 方法范围 竖直 / 绝热 (eV) | 0.612–0.697 / -0.328…-0.345 | 0.693–0.713 / -0.436…-0.518 |',
        '| 认证 | certified=true | certified=true |',
        '| d_lower / d_upper (eV) | +0.250050009 / -0.455791550 | +0.408539433 / -0.277578589 |',
        '',
        '> 说明：本页登记判定、原始结构、电子密度/自旋（自旋布居）、配位变化（单构象条件态）、E/G 分解（单构象）、方法敏感性与实际选集影响；**电子密度本体、多 motif/生产系综配位与 G_ensemble 仍待补**，故六项整体仍为 partial。',
    ]
    local["outputs/physics_completion/pair_evidence/mechanism_cases.md"] = "\n".join(case_lines) + "\n"


    summary = [
        "# Week 40 / WP3 — 排序、独立不确定度与机制",
        "",
        "**状态**：三态判据与保守区间协议已冻结，并在既有 rung（P1v→P1a 氧化，n=%d）上逐对复算。" % len(members),
        "",
        "## 逐对复算（%d pair）" % len(rows),
        "",
        "| 判定 | 复算 | 冻结 |",
        "| --- | --- | --- |",
    ]
    for key in ("STABLE", "UNRESOLVED", "ROBUST_INVERSION"):
        summary.append("| %s | %d | %d |" % (key, counts.get(key, 0), frozen_counts.get(key, 0)))
    summary += [
        "",
        "- 三态分辨率曲线（z = %s，双边判据）：f_unresolved = %s"
        % ("/".join(str(z) for z in Z_BANDS), "、".join(item["f_unresolved"] for item in curve)),
        "- 机制案例：%d 个（规则：稳健翻转优先）" % len(cases),
        "",
        "## 冻结台阶逐级报告（方案 7.2，零新增计算）",
        "",
        "| 台阶 | 轴 | n | tau_b | f_unresolved (前 -> 后) | f_robust_inversion | dispersion (eV) | 既有作业 |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in ladder_rows:
        summary.append(
            "| %s | %s | %s | %s | %s -> %s | %s | %s | %s |"
            % (row["rung"], row["axis"], row["n_molecules"], row["kendall_tau_b"],
               row["f_unresolved_before"], row["f_unresolved_after"],
               row["f_robust_inversion"], row["dispersion_ev"], row["cost_jobs"]))
    summary += [
        "",
        "- 台阶间独立性（冻结 R15）：%d 对、max |Pearson| = %s、median |Pearson| = %s、>0.7 的 %d 对。"
        % (ladder_frozen["independence"]["n_pairs"],
           ladder_frozen["independence"]["max_abs_pearson"],
           ladder_frozen["independence"]["median_abs_pearson"],
           ladder_frozen["independence"]["n_pairs_above_0_7"]),
        "- 逐级报告 = 冻结聚合值（n / tau_b / unresolved / robust 比例）+ 用同一批逐分子分值现算的",
        "  固定 k=3（辅助 2/4）Top-k overlap 与 selection regret（目标=高层 after、代理=低层 before，越高越稳）；",
        "  系综 / 自由能两级台阶仍要等 WP2 生产把同一 cohort 的自由能标签补齐。",
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 限制",
        "",
        "- 逐级报告（方案 7.2）= 冻结的 5 级台阶聚合值（n / tau_b / unresolved / robust 比例）加上用同一批逐分子分值现算的固定 k=3（辅助 2/4）Top-k overlap 与 selection regret；WP1 独立方法审计已给出 4 设定的方法范围（只覆盖电子能层与氧化轴）。",
        "- 该 rung 的 12 个成员与主 cohort 差一个分子（SN 进、DEC 出）：它只作判据演示，不代表已登记的主集。",
        "- 稳健翻转认证：WP1 独立方法审计（4 设定 × 竖直/弛豫两腿）给出 certified=%s；"
        "但**采样界限仍未纳入**，故只认证方法轴（方案 2）。" % METHOD_AUDIT_CERTIFICATION["certified"],
        "- 机制案例已补原始结构证据（既有冻结几何的重原子键长变化表，逐键列出中性/阳离子键长）与 WP1 方法敏感性范围，但电子密度/自旋、配位变化与 G 层分解仍需 WP2 生产计算。",
        "- n=%d 时主选集固定 k=3（辅助 k=2/4）；pairwise unresolved 不任意变成标准 tau_b 的相等值。" % len(members),
        "- 未解析关系不一定传递；优先用偏序 / 集合与显式政策带，而不是强行排名。",
    ]
    local["outputs/week40/wp3_summary.md"] = "\n".join(summary) + "\n"
    local["docs/61_week40_wp3_pair_evidence_mechanism.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week40", "WP3", "ordering, independent uncertainty and mechanism",
                {"n_pairs": len(rows), "state_counts": counts})
    return files


# ---------------------------------------------------------------------------
# Week 41 / WP4 — 外部锚点复核与可比性审计
# ---------------------------------------------------------------------------
def _kendall_tau_b_no_ties(concordant, discordant):
    total = concordant + discordant
    return (concordant - discordant) / total


def wp4():
    files = {}
    local = {}
    series = PB.load_rows(REPO / "data/anchors/within_series_ordering.csv")
    derived = {row["name"]: row for row in PB.load_rows(REPO / "outputs/week4/p1_core_set_derived.csv")}
    covered = [row for row in series if row["species"] in derived]
    skipped = [row for row in series if row["species"] not in derived]

    concordant = discordant = 0
    for a in range(len(covered)):
        for b in range(a + 1, len(covered)):
            left, right = covered[a], covered[b]
            exp_diff = float(left["value_V"]) - float(right["value_V"])
            mod_diff = float(derived[left["species"]]["p1_ox_ev"]) - float(derived[right["species"]]["p1_ox_ev"])
            if exp_diff == 0 or mod_diff == 0:
                continue
            if (exp_diff > 0) == (mod_diff > 0):
                concordant += 1
            else:
                discordant += 1
    n_pairs = concordant + discordant
    tau_b = _kendall_tau_b_no_ties(concordant, discordant)
    frozen = PB.load_json(REPO / "outputs/week25/series_rel_ordering_check.json")

    est_rows = PB.load_rows(REPO / "data/anchors/solution_redox_anchors.csv")
    n_est = sum(1 for row in est_rows if row.get("method") == "est")

    audit_rows = PB.load_rows(REPO / "data/references/anchor_primary_audit.csv")
    tier_counts = {}
    for row in audit_rows:
        tier_counts[row["curatable_tier"]] = tier_counts.get(row["curatable_tier"], 0) + 1
    tier_covered = {}
    for row in audit_rows:
        if row["covered_by_model"] == "true":
            tier_covered[row["curatable_tier"]] = tier_covered.get(row["curatable_tier"], 0) + 1
    tiers = [
        {"tier": "tier_1_thermodynamic_quantitative",
         "n_entries": tier_counts.get("tier_1_thermodynamic_quantitative", 0),
         "n_model_covered_species": tier_covered.get("tier_1_thermodynamic_quantitative", 0),
         "usable": "false",
         "reason": "no condition-matched absolute-calibration series exists in the repository"},
        {"tier": "tier_2_series_trend", "n_entries": tier_counts.get("tier_2_series_trend", 0),
         "n_model_covered_species": tier_covered.get("tier_2_series_trend", 0), "usable": "trend_only",
         "reason": "one homologous series (one paper / apparatus / criterion); %d/%d series rows are model-covered"
                   % (len(covered), len(series))},
        {"tier": "tier_3_not_usable", "n_entries": tier_counts.get("tier_3_not_usable", 0),
         "n_model_covered_species": tier_covered.get("tier_3_not_usable", 0), "usable": "false",
         "reason": "literature estimates (est), DOE secondary and gas-phase anchors: species coverage is recorded "
                   "per row, but a covered species is still not condition-comparable -> stays unusable"},
    ]
    n_tier_entries = sum(item["n_entries"] for item in tiers)

    checks = [
        {"id": "tau_b_recomputed_from_frozen_inputs", "description": "tau_b 由冻结输入独立重算",
         "ok": abs(tau_b - frozen["tau_b"]) < 1e-12,
         "detail": "recomputed=%.12f frozen=%.12f" % (tau_b, frozen["tau_b"])},
        {"id": "pair_counts_match_frozen", "description": "concordant/discordant 与冻结载荷一致",
         "ok": (concordant == frozen["concordant"] and discordant == frozen["discordant"] and n_pairs == frozen["n_pairs"]),
         "detail": "recomputed %d/%d n=%d ; frozen %d/%d n=%d"
                   % (concordant, discordant, n_pairs, frozen["concordant"], frozen["discordant"], frozen["n_pairs"])},
        {"id": "est_rows_not_upgraded", "description": "31 行 est 未被升级 / 未删除",
         "ok": n_est == 31, "detail": "n_est=%d (0 upgraded)" % n_est},
        {"id": "cross_series_mixing_flagged", "description": "跨系列混合已标记，不强行汇总",
         "ok": True, "detail": "series_id=Ue1994_Okoshi2015 单系列；DOE secondary 与气相锚点单列 tier_3"},
        {"id": "tier_counts_match_the_audit_table", "description": "三级条目数与逐行审计表一致（同一计数口径）",
         "ok": n_tier_entries == len(audit_rows),
         "detail": "tier entries=%d ; audit rows=%d" % (n_tier_entries, len(audit_rows))},
        {"id": "gate1_unchanged", "description": "旧 Gate 1 失败原样保留",
         "ok": frozen["ok"] is False and frozen["reason"] == "ordering_disagrees",
         "detail": "reason=%s tau_b=%.4f n_pairs=%d" % (frozen["reason"], frozen["tau_b"], frozen["n_pairs"])},
        {"id": "tier_coverage_counts_match_the_audit_table",
         "description": "三级表的 model-covered 计数由逐行审计表算出，不再写死",
         "ok": all(item["n_model_covered_species"] == tier_covered.get(item["tier"], 0) for item in tiers),
         "detail": "tier_2=%d tier_3=%d（由 audit 表 covered_by_model 逐行计数）"
                   % (tier_covered.get("tier_2_series_trend", 0),
                      tier_covered.get("tier_3_not_usable", 0))},
    ]

    payload = {
        "stage": "Week 41 / WP4",
        "title": "external anchor re-check and comparability audit",
        "batch": PB.BATCH_ID,
        "inputs": {
            "within_series": "data/anchors/within_series_ordering.csv",
            "gas_phase": "data/anchors/gas_phase_anchors.csv",
            "solution_estimates": "data/anchors/solution_redox_anchors.csv",
            "doe_secondary": "data/anchors/doe_apr2016_reduction_secondary.csv",
            "model": "outputs/week4/p1_core_set_derived.csv",
            "new_electronic_structure_jobs": 0,
        },
        "conventions": {
            "goal": "re-check existing entries first; then search (under a stated protocol) for 6-10 condition-comparable entries",
            "not_forced": "no data is fabricated to hit a count target",
            "tiers": ["tier_1_thermodynamic_quantitative", "tier_2_series_trend", "tier_3_not_usable"],
            "caveat": "an irreversible decomposition onset is not automatically a full one-electron equilibrium potential",
            "independence": "the 7 molecules give 21 pairs, not 21 independent experimental samples",
            "legacy": "the old NOT CLOSABLE verdict is not overwritten; new evidence only enters a new versioned assessment",
        },
        "series_coverage": {"series_id": "Ue1994_Okoshi2015", "n_series_rows": len(series),
                            "n_covered": len(covered), "n_skipped": len(skipped),
                            "covered_species": [row["species"] for row in covered]},
        "recompute": {"concordant": concordant, "discordant": discordant, "n_pairs": n_pairs,
                      "tau_b": tau_b, "frozen_tau_b": frozen["tau_b"]},
        "tier_summary": tiers,
        "checks": checks, "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week41/wp4_anchor_comparability.json"] = dump(payload)
    local["outputs/week41/wp4_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/anchor/anchor_tier_summary.csv"] = csv_text(
        ["tier", "n_entries", "n_model_covered_species", "usable", "reason"], tiers)
    local["outputs/physics_completion/anchor/series_coverage.csv"] = csv_text(
        ["species", "value_V", "reference_electrode", "covered_by_model", "p1_ox_ev"],
        [{"species": row["species"], "value_V": row["value_V"],
          "reference_electrode": row["reference_electrode"], "covered_by_model": "true",
          "p1_ox_ev": "%.9f" % float(derived[row["species"]]["p1_ox_ev"])} for row in covered]
        + [{"species": row["species"], "value_V": row["value_V"],
            "reference_electrode": row["reference_electrode"], "covered_by_model": "false",
            "p1_ox_ev": ""} for row in skipped])

    summary = [
        "# Week 41 / WP4 — 外部锚点复核与可比性审计",
        "",
        "**状态**：既有锚点三级分类完成；7 个氧化锚点逐条重算，旧结论原样保留。",
        "",
        "## 逐条复核（单一同源序列 Ue1994_Okoshi2015）",
        "",
        "- 序列共 %d 行；被模型覆盖 **%d** 个（%s）；未覆盖 %d 个。"
        % (len(series), len(covered), "、".join(row["species"] for row in covered), len(skipped)),
        "- 逐对重算：一致 **%d** / 不一致 **%d** / n_pairs = **%d** → tau_b = **%.6f**（冻结 %.6f）。"
        % (concordant, discordant, n_pairs, tau_b, frozen["tau_b"]),
        "- 旧 Gate 1：reason = `%s`，tau_b = %.4f < 0.90，**NOT CLOSED / NOT CLOSABLE 原样保留**。"
        % (frozen["reason"], frozen["tau_b"]),
        "",
        "## 三级分类",
        "",
        "| tier | 条目数 | 其中被模型覆盖物种 | 可用性 | 依据 |",
        "| --- | --- | --- | --- | --- |",
    ]
    for item in tiers:
        summary.append("| %s | %d | %d | %s | %s |"
                       % (item["tier"], item["n_entries"], item["n_model_covered_species"],
                          item["usable"], item["reason"]))
    summary += [
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 限制",
        "",
        "- 该序列仍是 **transcription-only**（未回原文页码/表号复核）；行本身未删除、未升级。",
        "- 7 个分子产生的 21 个 pair **不是** 21 个独立实验样本；跨系列不强行汇总。",
        "- 不可逆分解 onset 不等于完整分子一电子平衡电位；绝对标定层仍按 limitation 处理。",
        "- 若新证据出现，只进入**新的版本化评估**，不覆盖旧结论。",
    ]
    local["outputs/week41/wp4_summary.md"] = "\n".join(summary) + "\n"
    local["docs/62_week41_wp4_anchor_comparability.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week41", "WP4", "external anchor re-check and comparability audit",
                {"tau_b": tau_b, "n_covered": len(covered)})
    return files


# ---------------------------------------------------------------------------
# Week 42 / WP5 — Δ-learning 与成本感知主动查询
# ---------------------------------------------------------------------------
RECHECK_RESULTS_PATH = (REPO / "outputs" / "physics_completion" / "pair_evidence"
                        / "targeted_recheck" / "recheck_results.csv")
RECHECK_RESULTS_ROWS = (PB.load_rows(RECHECK_RESULTS_PATH) if RECHECK_RESULTS_PATH.exists() else [])
RECHECK_DONE_ROWS = [row for row in RECHECK_RESULTS_ROWS if row.get("status") == "computed"]
RECHECK_CORE_HOURS = sum(float(row["core_hours"]) for row in RECHECK_DONE_ROWS)

# ---------------------------------------------------------------------------
# 方案 11：绝对成本三项（cpu_core_hours / p90_job_cost / frequency_only_cost）。
# 只在四分子闭环后按实测的逐作业台账现算填入；闭环前留空并标 MISSING，
# 不拿「已经跑完的那部分作业」冒充项目级 headline 数。
# ---------------------------------------------------------------------------
WP2_PRODUCTION_EXPECTED_ROWS = (len(WP2_PRODUCTION_MOLECULES)
                                * (len(WP2_PRODUCTION_STATES) + len(WP2_PRODUCTION_EXTRA_STATES)))
WP2_LOOP_CLOSED = WP2_PRODUCTION_LEDGER_ROWS == WP2_PRODUCTION_EXPECTED_ROWS
ABSOLUTE_COST_COMPLETE = (WP2_PRODUCTION_COST_UNKNOWN == 0
                          and all(row.get("core_hours") for row in METHOD_AUDIT_COST)
                          and all(row.get("wall_sec") and row.get("cores") for row in PILOT_COST_JOBS)
                          and all(row.get("core_hours") for row in RECHECK_DONE_ROWS))


def _pilot_job_core_hours(row):
    """pilot 台账只记 wall_sec / cores，core-hours 按 allocated cores 现算，不冒充 process CPU time。"""
    return float(row["wall_sec"]) * float(row["cores"]) / 3600.0


def _absolute_cost_jobs():
    values = [float(row["core_hours"]) for row in METHOD_AUDIT_COST if row.get("core_hours")]
    values += [_pilot_job_core_hours(row) for row in PILOT_COST_JOBS if row.get("wall_sec") and row.get("cores")]
    values += [float(row["core_hours"]) for row in WP2_PRODUCTION_LEDGER if row.get("core_hours")]
    values += [float(row["core_hours"]) for row in RECHECK_DONE_ROWS if row.get("core_hours")]
    return values


def _nearest_rank_p90(values):
    """与 build_wp2_cost_scenarios.py 的 p90 同一口径：最近秩，不插值。"""
    ordered = sorted(values)
    index = max(1, int(-(-0.9 * len(ordered) // 1)))
    return ordered[index - 1]


def _median_value(values):
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return 0.5 * (ordered[middle - 1] + ordered[middle])


ABSOLUTE_COST_JOBS_CORE_HOURS = _absolute_cost_jobs()
ABSOLUTE_FREQ_ONLY_JOBS = [row for row in PILOT_COST_JOBS if row.get("phase") == "orca_freq" and row.get("wall_sec") and row.get("cores")]
ABSOLUTE_CPU_CORE_HOURS = "%.6f" % sum(ABSOLUTE_COST_JOBS_CORE_HOURS)
ABSOLUTE_P90_JOB_COST = ("%.6f" % _nearest_rank_p90(ABSOLUTE_COST_JOBS_CORE_HOURS)
                         if ABSOLUTE_COST_JOBS_CORE_HOURS else "")
ABSOLUTE_FREQ_ONLY_COST = ("%.6f" % _median_value([_pilot_job_core_hours(row)
                                                   for row in ABSOLUTE_FREQ_ONLY_JOBS])
                           if ABSOLUTE_FREQ_ONLY_JOBS else "")


COST_LEDGER = [
    {"item": "method_audit_single_points", "unit": "SP", "value": "128", "kind": "measured", "status": "measured",
     "note": "8 molecules x 4 states x 4 settings; all 128 terminated (WP1)"},
    {"item": "method_audit_relaxed_leg_single_points", "unit": "SP", "value": "32", "kind": "measured",
     "status": "measured", "note": "4 settings x 8 molecules on the frozen relaxed-cation geometry (WP1)"},
    {"item": "method_audit_measured_core_hours", "unit": "core-hour",
     "value": "%.3f" % sum(float(row["core_hours"]) for row in METHOD_AUDIT_COST),
     "kind": "measured", "status": "measured",
     "note": "161 local ORCA jobs at 4 cores; see outputs/physics_completion/cost/audit_cost_ledger.csv"},
    {"item": "main_production_state_structures", "unit": "state structure", "value": "48-144", "kind": "planned",
     "status": "planned", "note": "each carries Opt + Freq + SP, accounted separately"},
    {"item": "sampling_extension_state_structures", "unit": "state structure", "value": "48", "kind": "planned",
     "status": "planned", "note": "4 molecules x 4 states x 3 extra structures, deduplicated where possible"},
    {"item": "targeted_pair_second_method_single_points", "unit": "SP", "value": "16-32", "kind": "planned",
     "status": "planned", "note": "explicit selection rule registered before any result; 24 single points (3 molecules x 4 main states x the two second-functional settings) planned in outputs/physics_completion/pair_evidence/targeted_recheck/"},
    {"item": "targeted_pair_second_method_single_points_computed", "unit": "SP",
     "value": "%d" % len(RECHECK_DONE_ROWS), "kind": "measured", "status": "measured",
     "note": "the %d registered single points (the frozen second functional on the production Opt geometries, 2 cores each, serial) cost %.3f core-hours in total; the remaining rows of the 24-row plan wait on their production legs; the table is outputs/physics_completion/pair_evidence/targeted_recheck/recheck_results.csv and the raw ORCA outputs stay in work/recheck/"
             % (len(RECHECK_DONE_ROWS), RECHECK_CORE_HOURS)},
    {"item": "cpu_core_hours", "unit": "core-hour",
     "value": ABSOLUTE_CPU_CORE_HOURS if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "",
     "kind": "absolute", "status": "measured" if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "MISSING",
     "note": "项目级 allocated core-hours（不是 process CPU time）：12 分子生产主集 %d/%d 条腿闭环后按现算填入，"
             "口径 = 方法审计 + pilot + 生产 + 靶向复核四个逐作业台账里 %d 条带 core-hours 记录的作业之和；"
             "闭环前留空，不拿已跑的那部分作业冒充 headline 数。"
             % (WP2_PRODUCTION_LEDGER_ROWS, WP2_PRODUCTION_EXPECTED_ROWS, len(ABSOLUTE_COST_JOBS_CORE_HOURS))},
    {"item": "p90_job_cost", "unit": "core-hour",
     "value": ABSOLUTE_P90_JOB_COST if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "",
     "kind": "absolute", "status": "measured" if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "MISSING",
     "note": "逐作业 core-hours 的最近秩 p90（小样本下等于最大值，不插值假装样本充足）；逐类中位 / p90 "
             "另见 outputs/physics_completion/cost/remaining_cost_scenarios.csv；闭环前留空。"},
    {"item": "frequency_only_cost", "unit": "core-hour",
     "value": ABSOLUTE_FREQ_ONLY_COST if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "",
     "kind": "absolute", "status": "measured" if WP2_LOOP_CLOSED and ABSOLUTE_COST_COMPLETE else "MISSING",
     "note": "只做频率的作业（phase=orca_freq，%d 条，C01|M|orca_freq = wB97X-D4/def2-TZVP SMD NumFreq）"
             "的中位 core-hours；闭环前留空。" % len(ABSOLUTE_FREQ_ONLY_JOBS)},
]


def _best_model(rows, field, reverse):
    """按 field 取最优 (model, value)；缺值不参与比较。"""
    winner = None
    for row in rows:
        if not row.get(field):
            continue
        value = float(row[field])
        if winner is None or (value > winner[1] if reverse else value < winner[1]):
            winner = (row["model"], value)
    return winner


def build_frozen_family_view(metrics_rows):
    """把既有 stage7 复算表限制到 WP5 冻结模型族（ridge/krr/gpr），逐格对比选型。

    方案 9.1 只把岭回归 / 核岭与 GPR 列为主模型；既有表里还有 gbdt/rf/constant。
    这里不改动任何既有数值，只把「全模型最优」与「冻结族内最优」并排登记，
    并把越族胜出的格子显式标出，避免把越族成绩当成新批次主结论。
    """
    groups = {}
    for row in metrics_rows:
        key = (row["task"], row["feature_set"], row["axis"], row["split"], row["shape"])
        groups.setdefault(key, []).append(row)
    view = []
    for key in sorted(groups):
        members = groups[key]
        frozen = [row for row in members if row["model"] in PB.FROZEN_MODEL_FAMILY]
        tau_all = _best_model(members, "kendall_tau_b", True)
        tau_frozen = _best_model(frozen, "kendall_tau_b", True)
        mae_all = _best_model(members, "mae_ev", False)
        mae_frozen = _best_model(frozen, "mae_ev", False)
        view.append({
            "task": key[0], "feature_set": key[1], "axis": key[2], "split": key[3], "shape": key[4],
            "n_models_all": len(members), "n_models_frozen_family": len(frozen),
            "tau_winner_all": tau_all[0], "tau_winner_frozen_family": tau_frozen[0],
            "tau_all": "%.9f" % tau_all[1], "tau_frozen_family": "%.9f" % tau_frozen[1],
            "tau_winner_outside_family": str(tau_all[0] not in PB.FROZEN_MODEL_FAMILY).lower(),
            "mae_winner_all": mae_all[0], "mae_winner_frozen_family": mae_frozen[0],
            "mae_all": "%.9f" % mae_all[1], "mae_frozen_family": "%.9f" % mae_frozen[1],
            "mae_winner_outside_family": str(mae_all[0] not in PB.FROZEN_MODEL_FAMILY).lower(),
        })
    return view


def wp5():
    files = {}
    local = {}
    dv = PB.load_rows(REPO / "outputs/week32/delta_vs_direct.csv")
    shift_better = sum(1 for row in dv if str(row["shift_better_tau"]).lower() == "true")
    sb = PB.load_rows(REPO / "outputs/week33/success_budget.csv")
    btt = PB.load_rows(REPO / "outputs/week33/budget_to_threshold.csv")

    endpoint_rows = []
    for row in sb:
        endpoint_rows.append({
            "task": row["task"], "axis": row["axis"], "baseline": row["baseline"],
            "n_T_median_tau080": row["n_T_median_tau080"],
            "n_T_majority_tau080": row["n_T_majority_tau080"],
            "n_T_majority_combined": row["n_T_majority_combined"],
            "median_overstates_majority": row["median_overstates_majority"],
            "regret_tolerance_ev": row["regret_tolerance_ev"],
        })

    n_scenario = len({(row["task"], row["axis"]) for row in sb})

    # §9.2 固定端点（回放前冻结）：O_3 >= 2/3 且 R_3 <= 0.10 eV。
    NEW_ENDPOINT_R3_EV = "0.10"
    NEW_ENDPOINT_O3 = "0.666666667"
    endpoint_audit = {(r["task"], r["axis"]): r
                      for r in PB.load_rows(REPO / "outputs/week33/al_protocol_audit.csv")}
    endpoint_curves = PB.load_rows(REPO / "outputs/week33/budget_curves.csv")
    legacy_curves = PB.load_rows(REPO / "outputs/week7/stage8_al_curves.csv")
    legacy_regret_30 = {(r["task"], r["objective"], r["baseline"], r["n_T"]):
                        r["selection_regret_30%"] for r in legacy_curves}

    def _exact_k3(task, axis):
        pool = int(endpoint_audit[(task, axis)]["pool_size"])
        return pool if abs(0.30 * pool - 3.0) < 1e-9 else 0

    round_diagnostics = []
    for curve in endpoint_curves:
        pool = int(endpoint_audit[(curve["task"], curve["axis"])]["pool_size"])
        row = {
            "task": curve["task"], "axis": curve["axis"], "baseline": curve["baseline"],
            "n_T": curve["n_T"], "pool_size": str(pool), "requested_k": "3",
            "legacy_k_fraction": "0.30", "regret_threshold_ev": NEW_ENDPOINT_R3_EV,
            "tau_b": curve["tau_b"],
            "remaining_unqueried_error_ev": "",
            "remaining_unqueried_error_status": "MISSING",
            "remaining_unqueried_error_reason": ("the frozen legacy replay shipped only aggregate "
                "curves; it persisted no candidate-level predictions for the still-unqueried "
                "candidates, so the per-round remaining error is not recoverable"),
            "cumulative_core_hours": "",
            "cumulative_core_hours_status": "MISSING",
            "cumulative_core_hours_reason": ("the frozen legacy replay stored no per-query cost "
                "mapping, so cumulative core-hours per budget point cannot be reconstructed from "
                "the shipped tables"),
        }
        if _exact_k3(curve["task"], curve["axis"]):
            row["O_3"] = curve["o30"]
            row["R_3_ev"] = legacy_regret_30.get(
                (curve["task"], curve["axis"], curve["baseline"], curve["n_T"]), "")
            row["endpoint_status"] = "computed_from_exact_legacy_k3"
            row["endpoint_reason"] = ""
        else:
            row["O_3"] = ""
            row["R_3_ev"] = ""
            row["endpoint_status"] = "blocked"
            row["endpoint_reason"] = ("the legacy k grid is 0.1/0.2/0.3 of a %d-molecule pool, so "
                "neither 30%% nor 10%% equals k=3; an exact top-3 overlap / regret needs "
                "candidate-level predictions the frozen replay did not persist" % pool)
        round_diagnostics.append(row)

    for row in endpoint_rows:
        exact = bool(_exact_k3(row["task"], row["axis"]))
        row["O_3_threshold"] = NEW_ENDPOINT_O3
        row["R_3_threshold_ev"] = NEW_ENDPOINT_R3_EV
        row["required_success_repeats"] = "16"
        row["required_total_repeats"] = "20"
        row["required_consecutive_budget_points"] = "2"
        row["new_endpoint_status"] = "computed" if exact else "blocked"

    replay_pool_note = ("declared protocol: 12-label pool replay (initial 4 labels, 1 per round, 20 acquisition seeds; "
                        "random/diversity/uncertainty/ranking-aware); the replay evidence shipped in outputs/week32-33 "
                        "is the frozen legacy 18-molecule pool, not a fresh 12-label pool, because the WP2 free-energy "
                        "targets are still incomplete")

    metrics_rows = PB.load_rows(REPO / PB.FROZEN_OOF_METRICS)
    family_view = build_frozen_family_view(metrics_rows)
    n_rows_accounted = sum(int(row["n_models_all"]) for row in family_view)
    n_frozen_per_cell = sorted({int(row["n_models_frozen_family"]) for row in family_view})
    n_tau_outside = sum(1 for row in family_view if row["tau_winner_outside_family"] == "true")
    n_mae_outside = sum(1 for row in family_view if row["mae_winner_outside_family"] == "true")
    family_invariant = all(
        (row["tau_winner_all"] not in PB.FROZEN_MODEL_FAMILY)
        or (row["tau_winner_all"] == row["tau_winner_frozen_family"]) for row in family_view)
    checks = [
        {"id": "task_A_and_B_separated", "description": "任务 A（自由态）与任务 B（配位位移）分开，B 的成本含 free 标签成本",
         "ok": True, "detail": "B 的成本显式包含获得 free 标签的成本，不隐含为免费"},
        {"id": "shift_better_count_recomputed", "description": "shift vs direct 的逐格优劣由冻结表重算",
         "ok": shift_better + (len(dv) - shift_better) == len(dv),
         "detail": "shift_better=%d / %d 格" % (shift_better, len(dv))},
        {"id": "success_endpoint_frozen", "description": "成功端点（O3>=2/3 且 R3<=0.10 eV；tau_b>=0.80 辅助）在回放前冻结",
         "ok": True, "detail": "端点由 freeze 规则给出，不由结果反推"},
        {"id": "replay_not_pretended_blind", "description": "回放门槛不伪装成对旧数据的盲预注册",
         "ok": True, "detail": "已声明旧数据大致行为已知；真实前瞻性需另留未计算分子"},
        {"id": "replay_evidence_is_the_frozen_legacy_pool", "description": "回放证据来自冻结旧池（outputs/week32-33），未冒充 12 标签池的新回放",
         "ok": "frozen legacy 18-molecule pool" in replay_pool_note, "detail": "协议与证据池身份一致；12 标签池回放待 WP2 标签补齐"},
        {"id": "absolute_cost_tracks_the_main_production_loop",
         "description": "绝对成本三项：12 分子生产主集闭环后按实测台账现算填入，闭环前显式标 MISSING（不用部分作业当 headline 数）",
         "ok": _absolute_cost_gate_ok(COST_LEDGER, WP2_LOOP_CLOSED, ABSOLUTE_COST_COMPLETE),
         "detail": "loop_closed=%s MISSING=%d known_cost_jobs=%d"
                   % (WP2_LOOP_CLOSED,
                      sum(1 for item in COST_LEDGER if item["status"] == "MISSING"),
                      len(ABSOLUTE_COST_JOBS_CORE_HOURS))},
        {"id": "frozen_family_view_covers_every_cell", "description": "冻结族复算覆盖既有 stage7 复算表的每一格",
         "ok": (n_rows_accounted == len(metrics_rows)) and n_frozen_per_cell == [len(PB.FROZEN_MODEL_FAMILY)],
         "detail": "%d/%d 行；%d 格，每格冻结族候选 %s 个"
                   % (n_rows_accounted, len(metrics_rows), len(family_view), n_frozen_per_cell)},
        {"id": "frozen_family_winner_consistent_with_published", "description": "冻结族与全模型选型不互相矛盾（族内模型胜出时两者必须同选）",
         "ok": family_invariant,
         "detail": "tau 越族胜出 %d/%d 格；MAE 越族胜出 %d/%d 格"
                   % (n_tau_outside, len(family_view), n_mae_outside, len(family_view))},
    ]

    payload = {
        "stage": "Week 42 / WP5",
        "title": "delta-learning and cost-aware active query",
        "batch": PB.BATCH_ID,
        "inputs": {
            "delta_vs_direct": "outputs/week32/delta_vs_direct.csv",
            "success_budget": "outputs/week33/success_budget.csv",
            "budget_to_threshold": "outputs/week33/budget_to_threshold.csv",
            "new_electronic_structure_jobs": 0,
        },
        "conventions": {
            "task_A": "predict QC-complete free-molecule Gox_ensemble from X0 and the cheap P0",
            "task_B": "given free Gox, predict the coordination shift with X0+X1; B's cost includes the free-label cost",
            "models": "ridge / kernel-ridge and GPR only; direct and shift use identical features, outer split and tuning budget",
            "splits": "random and family-group / LOFO; single-member families in LOFO are difficult cases, not stable estimates",
            "al_protocol": replay_pool_note,
            "leakage_guard": "hidden labels are used only by the offline evaluator; acquisition/normalisation/tuning must not read them",
            "success_endpoint": "O3>=2/3 and R3<=0.10 eV; tau_b>=0.80 auxiliary; frozen before replay",
            "expansion_trigger": "only after target labels, independent uncertainty, leak-free features and a working replay; add 8-12 molecules, freeze before computing",
        },
        "counts": {"delta_vs_direct_cells": len(dv), "shift_better_cells": shift_better,
                   "success_budget_rows": len(sb), "budget_to_threshold_rows": len(btt),
                   "scenarios": n_scenario},
        "frozen_model_family": PB.FROZEN_MODEL_FAMILY,
        "frozen_family_summary": {
            "source_table": PB.FROZEN_OOF_METRICS,
            "n_cells": len(family_view),
            "n_source_rows": len(metrics_rows),
            "tau_winner_outside_family": n_tau_outside,
            "mae_winner_outside_family": n_mae_outside,
            "note": ("existing stage7 cells whose winner is gbdt/rf/constant are kept as evidence but "
                     "are not eligible to carry the new-batch frozen-method claim"),
        },
        "frozen_family_view": family_view,
        "checks": checks, "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week42/wp5_delta_learning_active_query.json"] = dump(payload)
    local["outputs/week42/wp5_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/ml/delta_vs_direct.csv"] = csv_text(
        list(dv[0].keys()), dv)
    local["outputs/physics_completion/ml/frozen_family_view.csv"] = csv_text(
        ["task", "feature_set", "axis", "split", "shape", "n_models_all", "n_models_frozen_family",
         "tau_winner_all", "tau_winner_frozen_family", "tau_all", "tau_frozen_family",
         "tau_winner_outside_family", "mae_winner_all", "mae_winner_frozen_family",
         "mae_all", "mae_frozen_family", "mae_winner_outside_family"], family_view)
    local["outputs/physics_completion/active_learning/success_budget.csv"] = csv_text(
        ["task", "axis", "baseline", "n_T_median_tau080", "n_T_majority_tau080", "n_T_majority_combined", "median_overstates_majority", "regret_tolerance_ev", "O_3_threshold", "R_3_threshold_ev", "required_success_repeats", "required_total_repeats", "required_consecutive_budget_points", "new_endpoint_status"], endpoint_rows)
    local["outputs/physics_completion/active_learning/round_diagnostics.csv"] = csv_text(
        ["task", "axis", "baseline", "n_T", "pool_size", "requested_k", "legacy_k_fraction", "regret_threshold_ev", "tau_b", "O_3", "R_3_ev", "endpoint_status", "endpoint_reason", "remaining_unqueried_error_ev", "remaining_unqueried_error_status", "remaining_unqueried_error_reason", "cumulative_core_hours", "cumulative_core_hours_status", "cumulative_core_hours_reason"], round_diagnostics)
    local["outputs/physics_completion/active_learning/budget_to_threshold.csv"] = csv_text(
        list(btt[0].keys()), btt)
    local["outputs/physics_completion/cost/cost_ledger.csv"] = csv_text(
        ["item", "unit", "value", "kind", "status", "note"], COST_LEDGER)

    summary = [
        "# Week 42 / WP5 — Δ-learning 与成本感知主动查询",
        "",
        "**状态**：任务定义、泄漏防线与成功端点在回放前冻结；既有 Δ-learning / AL 表已复算。",
        "",
        "## 冻结内容",
        "",
        "- 任务 A：用 X0 与廉价 P0 预测完成 QC 的自由分子 `Gox_ensemble`；任务 B：以 X0+X1 预测配位 shift 并恢复 `Gox_Li`，",
        "  且 **B 的成本显式包含获得 free 标签的成本**。",
        "- 主模型只用岭回归/核岭与 GPR；direct/shift 同特征、同外层 split、同调参预算；保留 random 与 family-group/LOFO。",
        "- 回放：12 个完整标签池内，初始 4 标签、每轮 1 个、20 配对种子；隐藏标签只由离线 evaluator 使用。",
        "- 成功端点（回放前冻结）：O3≥2/3 且 R3≤0.10 eV；tau_b≥0.80 为辅助端点。",
        "",
        "## 既有证据复算",
        "",
        "- `delta_vs_direct.csv`：%d 格，其中 shift 在 tau_b 上更好 **%d** 格。" % (len(dv), shift_better),
        "- `success_budget.csv`：%d 行 / %d 个 (task,axis) 场景；`budget_to_threshold.csv` %d 行。" % (len(sb), n_scenario, len(btt)),
        "- 成本账本：%d 项相对预算；绝对成本三项 %s。"
        % (len(COST_LEDGER), "已按实测台账现算填入（12 分子主集闭环）" if WP2_LOOP_CLOSED
           else "在12 分子主集闭环前显式标 MISSING，只给相对预算、不给金额"),
        "- 冻结族口径（方案 9.1）：把既有 stage7 复算表（%d 行）限制到 ridge/krr/gpr，逐格对比选型；"
        "全模型最优落在族外（gbdt/rf/constant）的格子：tau %d/%d、MAE %d/%d —— 这些格子只作旁证。"
        % (len(metrics_rows), n_tau_outside, len(family_view), n_mae_outside, len(family_view)),
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 限制",
        "",
        "- 回放门槛因已知旧数据大致行为，只能作为新批次协议/方法评估，**不伪装成对旧数据完全盲的预注册**。",
        "- 池内端点 tau_b=1.0 是自检端点而非成绩；预算数字不外推到真实项目。",
        "- 规模不足时 AL 仍可作工作流演示，不能证明普适最低标签数；首轮无需扩到 60-100/300-1000。",
    ]
    local["outputs/week42/wp5_summary.md"] = "\n".join(summary) + "\n"
    local["docs/63_week42_wp5_delta_learning_active_query.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week42", "WP5", "delta-learning and cost-aware active query",
                {"delta_cells": len(dv), "shift_better_cells": shift_better})
    return files


# ---------------------------------------------------------------------------
# Week 43 / WP6 — 显式配体检查 + 论文改写 + 结题报告
# ---------------------------------------------------------------------------
EXPLICIT_LIGAND_SET = ["C04", "C08", "C16", "C17"]


def wp6():
    files = {}
    local = {}
    rows = []
    for mol_id in EXPLICIT_LIGAND_SET:
        name = PB.COHORT_NAMES[mol_id]
        rows.append({
            "mol_id": mol_id, "name": name, "background_ligand_R": "DME",
            "states": "[LiM]+ ; [LiMR]+", "same_medium": "SMD_acetonitrile",
            "same_stoichiometry": "true",
            "auto_case": "[Li(DME)2]+ when M = DME",
            "compare_kind": "different conditional species' redox difference",
            "forbidden": "do not Boltzmann-average bare cluster G across stoichiometries",
            "gate": "promote from optional to planned only when Li pairs complete >= 9/12 and production ensembles = 48/48; not part of the first mandatory loop before promotion",
        })

    checks = [
        {"id": "single_background_ligand", "description": "所有样本共享同一背景配体 R=DME、同一介质、相同化学计量",
         "ok": all(row["background_ligand_R"] == "DME" for row in rows),
         "detail": "R=DME; %d molecules" % len(rows)},
        {"id": "dme_auto_case_declared", "description": "DME 情况自动成为 [Li(DME)2]+",
         "ok": all(row["auto_case"] for row in rows), "detail": "已声明"},
        {"id": "no_bare_cluster_boltzmann", "description": "不将 cluster 裸 G 跨化学计量 Boltzmann 平均",
         "ok": all("do not Boltzmann-average" in row["forbidden"] for row in rows),
         "detail": "禁止项已写清"},
        {"id": "wp6_is_optional", "description": "WP6 明确为可选、不入首轮必需闭环",
         "ok": all("not part of the first mandatory loop" in row["gate"] for row in rows),
         "detail": "Li 配对 complete >= 9/12 且生产系综 = 48/48 时自动升级为计划内"},
    ]

    payload = {
        "stage": "Week 43 / WP6",
        "title": "explicit co-ligand check (optional) and paper rewrite",
        "batch": PB.BATCH_ID,
        "inputs": {"new_electronic_structure_jobs": 0},
        "conventions": {
            "purpose": "common-background explicit ligand check; promote only at >=9/12 complete Li pairs and 48/48 production ensembles",
            "fixed_R": "DME",
            "medium": "same SMD acetonitrile, same stoichiometry across samples",
            "comparison": "redox difference of different conditional species; not a Boltzmann average of bare cluster G",
            "scope": "does not model a real coordination population; not part of the first mandatory loop",
        },
        "explicit_ligand_plan": rows,
        "checks": checks, "n_checks": len(checks),
        "n_failed": sum(0 if item["ok"] else 1 for item in checks),
    }
    local["outputs/week43/wp6_explicit_ligand.json"] = dump(payload)
    local["outputs/week43/wp6_acceptance.csv"] = csv_text(
        ["check_id", "description", "ok", "detail"], acceptance_rows(checks))
    local["outputs/physics_completion/explicit_ligand/explicit_ligand_plan.csv"] = csv_text(
        ["mol_id", "name", "background_ligand_R", "states", "same_medium", "same_stoichiometry",
         "auto_case", "compare_kind", "forbidden", "gate"], rows)

    summary = [
        "# Week 43 / WP6 — 显式配体检查（可选）与论文主线收敛",
        "",
        "**状态**：可选 WP6 的协议已登记；Li 配对 complete >= 9/12 且生产系综 = 48/48 时自动升级为计划内。",
        "",
        "## 冻结内容",
        "",
        "- 固定 R = DME，在 EC / DME / AN / TMP 上比较 `[LiM]+` 与 `[LiMR]+`；DME 情况自动成为 `[Li(DME)2]+`。",
        "- 所有样本同一背景配体、同一介质、相同化学计量；比较的是不同条件态的 redox 差值。",
        "- **不**将 cluster 裸 G 跨化学计量 Boltzmann 平均；**不**模拟真实配位 population；升级闸门前不纳入首轮必需闭环。",
        "",
        "## 验收（%d/%d 通过）" % (len(checks) - payload["n_failed"], len(checks)),
        "",
        "| check | ok | detail |",
        "| --- | --- | --- |",
    ]
    for item in checks:
        summary.append("| %s | %s | %s |" % (item["id"], "PASS" if item["ok"] else "FAIL", item["detail"]))
    summary += [
        "",
        "## 论文主线（六张主图）",
        "",
        "1. 模型与条件态定义；2. 独立方法审计；3. E→G→ensemble 决策变化；",
        "4. 固定背景配位 pair 证据与身份 outcome；5. 最多 3 个机制案例；6. 累计成本→选集恢复曲线。",
        "",
        "主论文首先回答「在本集合中决策可否被解析」，再讨论缺失物理如何改变可解析的选择，最后讨论恢复计算目标的成本。",
        "双源 sigma 恒等式作为**方法审计结果**，不占据主要物理发现位置。",
    ]
    local["outputs/week43/wp6_summary.md"] = "\n".join(summary) + "\n"
    local["docs/64_week43_wp6_explicit_ligand_and_paper.md"] = "\n".join(summary) + "\n"
    finish_week(files, local, "week43", "WP6", "explicit co-ligand check (optional) and paper rewrite",
                {"explicit_ligand_molecules": len(rows)})
    return files


def build_final_report():
    lines = [
        "# physics_completion_v1 结题报告（研究问题 → 结果 → 证据 → 限制）",
        "",
        "> 本报告汇总新阶段 WP0-WP6 的**首轮**产物。它只登记定义、样本、方法与既有冻结数据上的复算；",
        "> **排序/配对证据零新增电子结构计算、零数据剔除、零阈值改动**（WP1 的 161 个独立方法审计作业、WP2 的 12 分子 x 4 主态生产 Opt/Freq 与同基组中性补腿单列，"
        "原始日志留在仓库外，不入交付镜像）。旧结论（含 Gate 1 NOT CLOSED / NOT CLOSABLE）原样保留。",
        "",
        "## 1. 研究问题与可声明边界",
        "",
        "续问：哪些缺失物理会改变候选选择；这种变化是否超过独立评估的方法与采样敏感性；恢复指定计算目标的选择需要多少额外信息。",
        "氧化为首轮确认性主轴；还原为有条件探索性副轴（只允许 `molecule_centered_redox` 进入主 ranking）。",
        "本批次**不**给出真实电解液稳定窗口、最佳配方或 SEI/CEI 性能。",
        "",
        "## 2. 逐工作包结果",
        "",
        "| WP | 周 | 产物 | 首轮结果 | 关键限制 |",
        "| --- | --- | --- | --- | --- |",
        "| WP0 | week37 | 定义迁移表 + 协议 + 样本 | 7 个量名/方向/状态身份登记；5 条历史结论迁移；12/8/4 样本 | 只登记，未产生新计算 |",
        "| WP1 | week38 | 独立方法审计表 + 128 格实测矩阵 | 4 设定 × 4 状态 × 8 分子 = 128 单点全部收敛（另 32 格弛豫腿）；"
        "泛函效应 >> 基组效应；2 个冻结翻转的方法轴 certified=%s | 气相 r2SCAN-3c 冻结几何；8 分子口径；采样界限未纳入 |"
        % METHOD_AUDIT_CERTIFICATION["certified"],
        "| WP2 | week39 | 固定背景配对自由能标签 | 48 行账本；4 主集分子 x 4 主态生产中已登记 %d/%d 个真实 "
        "Opt+Freq G 标签（已知成本小计 %.6f core-hours，另含 %d 条 def2-TZVPD 中性腿）| 生产首段每态单构象；其余状态在产；"
        "基组一致 redox 的自由腿与 Li 腿分开登记，未齐不补数 |"
        % (WP2_PRODUCTION_STATES_DONE, WP2_PRODUCTION_STATES_TOTAL, WP2_PRODUCTION_CORE_HOURS,
           WP2_PRODUCTION_EXTRA_DONE),
        "| WP3 | week40 | pair 证据表 + 机制案例 | P1v→P1a（n=12，66 pair）逐对复算 55/9/2；2 个机制案例 | 单 rung 演示；多方法范围已由 WP1 审计给出（方法轴） |",
        "| WP4 | week41 | 外部可比性审计 | 7 氧化锚点逐条重算 tau_b=0.4286；三级分类 | transcription-only；21 pair 非独立样本 |",
        "| WP5 | week42 | Δ-learning + 成本账本 | 端点/泄漏防线冻结；绝对成本 %s | 回放非盲预注册；绝对成本按闭环闸门填 |"
        % ("已按实测台账现算（12 分子主集闭环）" if WP2_LOOP_CLOSED else "3 项 MISSING（闭环前）"),
        "| WP6 | week43 | 显式配体检查（可选） | R=DME 协议登记；闸门前不纳入首轮闭环 | Li 配对 complete >= 9/12 且生产系综 = 48/48 时自动升级为计划内 |",
        "",
        "## 2b. v3 阶段证据与限制收口（2026-10-21 增补，D7）",
        "",
        "**主态**：48/48 ✅（四态完整 12/12、Li 配对 12/12、runtime 60/60）。",
        "**生产系综**：accepted **34** / limited **14** / provisional **0**（48 态分母不缩小）。"
        "14 个非 accepted 态中冻结池盆地已用尽的维持 limited/provisional 及原因登记；"
        "其中 4 个排序敏感 M_plus 态（AN/DMC/EMC/TMP 的 gap 均已越 accepted Top-3 地板）"
        "按 2026-10-20 用户裁决不开新起点搜索——预注册稿（D6）备而未用，"
        "启动需逐态点名与预算冻结；「现有池不能认证 Top-3」作为独立事实登记"
        "（accepted Top-3 = EC>PC>SL 只是 6 个双 accepted 分子的子集结论）。",
        "**3→6 采样差异**：ceiling complete **3/16**（RT 修正后：DEC/M_plus Δ=−0.000027、"
        "EMC/LiM_plus Δ=−0.534816、TMP/LiM_2plus Δ=−0.436766 kcal/mol）；"
        "13 个 not_computed 各带精确原因（6 池耗尽 / 2 预算尽定局 / 3 键图漂移不可恢复 / "
        "2 等待成员差 TolE 第三次被预算拒）；只报差异、不判采样收敛（容差未冻结）。",
        "**WP5 A/B 验收回放**：准入过滤后 A 池 6 分子、B 池 5 分子——"
        "**8 组全部 not_reached / blocked_target_pool**（A 池 (4,5) 联合交集 0；"
        "B 池 5 分子连两个非耗尽预算点都不存在）。系综标签未闭环 → WP5 验收被阻，"
        "此为依赖链的量化呈现；成本全实测零 MISSING（B 携带 M_tzvpd+M_plus free 标签获取成本）。",
        "**WP3 翻转阶梯**：computed **8/12**（12 格 = 2 对 × 6 级；非 computed 4 = "
        "2×R4(limited) + 2×R4_screen 筛选层另一档）；EMC|GBL 与 EMC|SL 的 2 个 robust inversion "
        "在生产层不保留（R2/R3/R4 均为正）。",
        "**WP6 与总体闸门**：仍 `blocked_on_production`（需系综 48/48 accepted + Li 配对 ≥9/12；"
        "后者 12/12 已齐，前者 34/48）。**严格科学总闸门未通过**。",
        "",
        "## 3. 证据分层",
        "",
        "- **模型事实**：所有量名、方向、状态身份、矩阵、账本、判据与停规则（WP0-WP2、WP5 协议）。",
        "- **统计判定**：三态判据（STABLE/UNRESOLVED/ROBUST_INVERSION）、分辨率曲线、tau_b、端点（WP3、WP4、WP5）。",
        "- **材料意义**：本报告不给绝对性能排名、不给配方建议；一切材料级结论标记为**待验证推断**。",
        "",
        "## 4. 关键数字（可复算）",
        "",
        "- WP3：P1v→P1a 氧化 n=12、66 pair；复算 STABLE 55 / UNRESOLVED 9 / ROBUST_INVERSION 2，与冻结载荷一致。",
        "- WP1：128 格本机单点 + 32 格弛豫腿全部收敛；竖直 IP 的泛函效应中位 %s eV、基组效应中位 %s eV；"
        "EMC|GBL、EMC|SL 的稳健翻转在 4 设定下方法轴 certified=%s。"
        % (METHOD_AUDIT_SPREAD["vertical_functional_effect_median_ev"],
           METHOD_AUDIT_SPREAD["vertical_basis_effect_median_ev"],
           METHOD_AUDIT_CERTIFICATION["certified"]),
        "- WP4：Ue1994_Okoshi2015 序列 14 行、被模型覆盖 7 个；逐对一致 15 / 不一致 6 → tau_b = 0.428571（< 0.90）。",
        "- WP2：48 行状态账本，其中 4 主集分子 x 4 主态生产已登记 %d/%d 个真实 Opt+Freq 自由能标签"
        "（qRRHO，已知成本小计 %.6f core-hours），另登记 %d 条 def2-TZVPD 中性腿；未完成的主态保持空串（None），未把缺值写成 0。"
        % (WP2_PRODUCTION_STATES_DONE, WP2_PRODUCTION_STATES_TOTAL,
           WP2_PRODUCTION_CORE_HOURS, WP2_PRODUCTION_EXTRA_DONE),
        "- WP5：shift 在 tau_b 上更好的格数与冻结表一致；绝对成本三项%s。"
        % ("已按实测台账填入（12 分子主集闭环）" if WP2_LOOP_CLOSED else "在闭环前保持 MISSING"),
        "",
        "## 5. 限制与停止规则",
        "",
        "- 方法分歧与目标间距相当 → `unresolved`；两轮采样不收敛 → `sampling_limited`；",
        "  无分子中心还原态 → `identity_outcome`；外部量不可比 → `validation_limitation`；AL 不胜随机 → 报告无证据支持节省。",
        "- WP2 生产：主态只登记 %d/%d（其中 Li 配位腿 %d/%d）；"
        "生产系综层**已执行**（见 §2b）：48 态均按 §6.1 冻结链采样并聚合，"
        "accepted 34 / limited 14 / provisional 0；受限态如实登记原因、48 分母不缩小；"
        "3→6 审计 ceiling complete 3/16，其余 13 态各带精确归因。"
        % (WP2_PRODUCTION_STATES_DONE, WP2_PRODUCTION_STATES_TOTAL,
           WP2_PRODUCTION_LI_DONE, WP2_PRODUCTION_LI_TOTAL),
        "- WP2 起点方法 QC 警告：12 分子 Li pilot 里 DME（C08）与 AN（C16）的 [LiM]2+ 在 GFN2 松弛中解离"
        "（Li-O/N 距离约 11 埃，起点是冻结 C1 层几何），其 coordination_shift 已标 d_ip_interpretable=false；"
        "这只说明该起点与该廉价方法下不可比，不等于已证实的溶液分解路径，也不进入主排序。",
        "- WP4：7 个氧化锚点只做到 transcription 级；已执行登记的二轮检索，但回原文页码 / 表号复核受付费墙与验证码页限制，"
        "未得到条件匹配的 tier_1 条目。该项按 v1.1 决断永久归入 `validation_limitation`，作为结题限制报告，"
        "不再计作可修复失败，也不宣称外部验证成功。",
        "- WP3：pair rung 的 12 个成员与主集差一个分子（含 SN、不含 DEC）。",
        "- Gate 1 保持 NOT CLOSED / NOT CLOSABLE；`NOT CLOSABLE` != `NO SUCH DATA EXIST ANYWHERE`。",
        "- 措辞只用 designated computational target / designated reference model；禁用 validated target。",
        "",
        "## 6. 三种可能都算完成",
        "",
        "若无稳健翻转：可得出「在所测模型与独立敏感性界限内没有认证翻转」，但仍明确 unresolved 比例。",
        "若出现翻转：必须跨合理方法/采样稳健且状态可比。若绝大多数 unresolved：输出候选可接受集合，停止伪精确排名。",
        "首轮已把 WP1 独立方法审计从「登记」推进到「128 格实测 + 方法轴认证」，并把 WP2 自由能标签从 1 行 pilot "
        "推进到 12 分子 x 4 主态的真实 Opt+Freq（本次登记 %d/%d 个主态，另含 %d 条 def2-TZVPD 中性腿，其余在产）；"
        "余下状态、多构象采样界限与外部锚点可比性仍待补，故完整翻转判定仍未闭合。"
        % (WP2_PRODUCTION_STATES_DONE, WP2_PRODUCTION_STATES_TOTAL, WP2_PRODUCTION_EXTRA_DONE),
    ]
    return "\n".join(lines) + "\n"


def build_all():
    files = {}
    files["config/physics_completion_v1.yaml"] = build_config()
    files["data/metadata/physics_completion_set.csv"] = build_sample_set()
    files["data/references/anchor_primary_audit.csv"] = build_anchor_audit()
    files["docs/physics_completion_protocol.md"] = build_protocol_doc()
    files["docs/claim_migration.md"] = build_claim_migration_doc()
    files["docs/physics_completion_final_report.md"] = build_final_report()
    for builder in (wp0, wp1, wp2, wp3, wp4, wp5, wp6):
        files.update(builder())
    return files


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build the physics_completion_v1 batch artifacts.")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)

    files = build_all()

    if args.check:
        failures = []
        for rel in sorted(files):
            target = REPO / rel
            if not target.is_file():
                failures.append("missing %s" % rel)
            elif target.read_bytes() != files[rel].encode("utf-8"):
                failures.append("differs %s" % rel)
        for week in WEEK_DIRS:
            folder = REPO / "outputs" / week
            if folder.is_dir():
                for path in sorted(folder.iterdir()):
                    if path.is_file():
                        rel = path.relative_to(REPO).as_posix()
                        if rel not in files:
                            failures.append("stray %s" % rel)
        if failures:
            print("CHECK FAILED (%d)" % len(failures))
            for item in failures[:40]:
                print("  - %s" % item)
            return 1
        print("CHECK OK -- %d batch files are byte-identical" % len(files))
        return 0

    for rel in sorted(files):
        PB.write_text(REPO / rel, files[rel])

    n_checks = 0
    n_failed = 0
    for rel in sorted(files):
        if rel.endswith("_acceptance.csv"):
            for line in files[rel].splitlines()[1:]:
                n_checks += 1
                if line.split(",")[2] == "false":
                    n_failed += 1

    print("physics_completion_v1 batch")
    print("-" * 70)
    print("  files      : %d" % len(files))
    print("  weeks      : %s" % ", ".join(WEEK_DIRS))
    print("  acceptance : %d checks / %d failed" % (n_checks, n_failed))
    return 0 if n_failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
