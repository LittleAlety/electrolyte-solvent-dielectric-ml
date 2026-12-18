# -*- coding: utf-8 -*-
"""Opt 收敛 QC 的三态实现（PASS / FAIL / UNKNOWN）—— fail-closed 的单一真源。

## 为什么要有这个模块

2026-11-24 的四方审查（R3-C08）指出：`opt_converged` 曾被**硬编码成 "true"**
（`import_hpc_numfreq.py`、`import_hpc_opt_numfreq.py`），而 60 条规范日志
**根本不含 Opt 段**。空值（或"没见过 Opt 段"）被系统性地转成"真"，
验收门 `emit_wp2.py` 正是靠这个常量通过的。owner 裁决 OD-2 把这 60 行改成
`NOT_VERIFIED / OPT_SECTION_MISSING`。

本模块把那次裁决固化成代码：

- **三态**：`PASS` / `FAIL` / `UNKNOWN`。没有第四种，也**没有布尔**。
- **fail-closed**：只有当场在日志里读到收敛声明才是 `PASS`；
  读过日志但只看到失败声明是 `FAIL`；**没读到 Opt 段、空日志、字段缺失一律 `UNKNOWN`**。
  `UNKNOWN` 不是"通过"，任何验收门都必须把它当"不通过"处理。
- **legacy 只是"声称"**：历史表里的 `opt_converged="true"` 是**旧代码的断言**，
  不是 QC 结论。`legacy_claim()` 把它标成 `CLAIMED_TRUE_UNVERIFIED`，
  `is_pass()` 对它返回 `False` —— 这正是"不追认合规"。

## 判据（三个标记，全部来自实测日志，不猜）

| 记号 | 含义 | 出现在 |
|---|---|---|
| `THE OPTIMIZATION HAS CONVERGED` | ORCA 的 Opt 收敛声明 | 真 Opt 日志 |
| `OPTIMIZATION DID NOT CONVERGE` 等 | ORCA 的失败声明 | 未收敛的 Opt 日志 |
| `GEOMETRY OPTIMIZATION` | **有** Opt 段 | ORCA Opt 任务；AnFreq-only 日志里为 0 |

实测（2026-11-26，`work/evidence18…/job_archive_manifest.csv` 的 2167 个归档作业）：
只有 **3** 条日志含收敛声明（1 条 wp1_geometry_prep + 2 条被淘汰的 `_saddle_attempt1`）；
**60 条规范 wp2 生产日志 0 条含 Opt 段**。所以那 60 条只能是 `UNKNOWN`。

## TightOpt 的定性（owner 裁决 OD-1）

`protocol_tier()` 把 `VeryTightOpt` 判为 `FROZEN_STANDARD`，把 `TightOpt` 和
"无 Opt 关键字"判为 `LEGACY_PILOT`/`UNKNOWN`。**TightOpt 不得被追认为合规**，
只能当 legacy/pilot 记账；严格协议证据必须另外登记。
"""
from __future__ import annotations

import math
import re

TRISTATE = ("PASS", "FAIL", "UNKNOWN")

#: 第四态（2026-11-28）：ORCA 已报收敛，但冻结五判据至少一条未过。
#: 它**不是**通过——`is_pass()` 只认 "PASS"。存在理由：WP3 pilot 实测气相腿在 ~1e-6 Eh 振荡
#: 而 ORCA 仍判收敛。这里只记录冻结表未达标的观测，不据此推断 SCF 噪声或规格不可达；
#: 把"已收敛但未过更严表格"如实单列，不改判据，也不升级为 PASS。
STRICT_TABLE_UNMET = "CONVERGED_HURRAY_STRICT_TABLE_UNMET"

#: 全部合法状态（TRISTATE 保留给仍按三态写的调用方，向后兼容）
STATES = TRISTATE + (STRICT_TABLE_UNMET,)

#: 规范 reason codes（Lead 2026-11-28 裁决）
HURRAY_STRICT_TABLE_UNMET = "HURRAY_STRICT_TABLE_UNMET"
HURRAY_ALL_CRITERIA_MET = "HURRAY_ALL_CRITERIA_MET"
HURRAY_HARD_ITEM_FAILED = "HURRAY_HARD_ITEM_FAILED"
HURRAY_UNMET_OUTSIDE_ALLOWED_SET = "HURRAY_UNMET_OUTSIDE_ALLOWED_SET"
HURRAY_MARKER_MISSING = "HURRAY_MARKER_MISSING"
HURRAY_FIELDS_MISSING = "HURRAY_FIELDS_MISSING"
HURRAY_ABNORMAL_TERMINATION = "HURRAY_ABNORMAL_TERMINATION"
HURRAY_SCF_NOT_CONVERGED = "HURRAY_SCF_NOT_CONVERGED"
THRESHOLD_RELAXED = "THRESHOLD_RELAXED"
STRICT_TABLE_MET = "STRICT_TABLE_MET"
STRICT_TABLE_NOT_EVALUATED = "STRICT_TABLE_NOT_EVALUATED"
STRICT_TABLE_ITEM_UNMET = "STRICT_TABLE_ITEM_UNMET"     # 已弃用别名（= HURRAY_STRICT_TABLE_UNMET）

#: Lead 裁决：未过项**只允许**是这两项；梯度类或 RMS step 未过仍判 FAIL
HURRAY_ALLOWED_UNMET = ("Energy change", "MAX step")

#: ORCA 收敛表五项（criteria 块里的名字）
HURRAY_CRITERIA = ("Energy change", "RMS gradient", "MAX gradient", "RMS step", "MAX step")

#: criteria 名 → 冻结阈值键（只用于"是否被放宽"的比对，数值仍取自 orca_derivative_policy）
CRITERIA_THRESHOLD_KEYS = {
    "Energy change": "TolE_Eh",
    "MAX gradient": "TolMaxG_Eh_per_Bohr",
    "RMS gradient": "TolRMSG_Eh_per_Bohr",
    "MAX step": "TolMaxD_Bohr",
    "RMS step": "TolRMSD_Bohr",
}

#: 冻结五判据的测量键 → 阈值键（阈值来自 orca_derivative_policy.VERY_TIGHT_THRESHOLDS，不复制数值）
STRICT_TABLE_ITEMS = (
    ("energy_change_eh", "TolE_Eh", "Eh"),
    ("max_gradient_eh_bohr", "TolMaxG_Eh_per_Bohr", "Eh/bohr"),
    ("rms_gradient_eh_bohr", "TolRMSG_Eh_per_Bohr", "Eh/bohr"),
    ("max_step_bohr", "TolMaxD_Bohr", "bohr"),
    ("rms_step_bohr", "TolRMSD_Bohr", "bohr"),
)

#: 收敛声明。ORCA 与 xTB 各一种说法，都来自实测日志。
PASS_MARKERS = (
    "THE OPTIMIZATION HAS CONVERGED",
    "OPTIMIZATION CONVERGED AFTER",     # xTB: GEOMETRY OPTIMIZATION CONVERGED AFTER n CYCLES
    "OPTIMIZATION CONVERGED",
)

#: 失败声明。注意大小写都查：ORCA 用大写，xTB 用小写。
FAIL_MARKERS = (
    "THE OPTIMIZATION DID NOT CONVERGE",
    "GEOMETRY OPTIMIZATION DID NOT CONVERGE",
    "OPTIMIZATION DID NOT CONVERGE",
    "optimization did not converge",
)

#: "这条日志里到底有没有 Opt 段"的证据。AnFreq-only 日志里这些字符串出现 0 次。
OPT_SECTION_MARKERS = (
    "GEOMETRY OPTIMIZATION",
    "OPTIMIZATION RUN",
)

#: legacy `opt_converged` 列的迁移映射。legacy 值是**声称**，不是结论。
LEGACY_MAP = {
    "true": "CLAIMED_TRUE_UNVERIFIED",
    "false": "CLAIMED_FALSE",
    "": "EMPTY",
    "unknown": "EMPTY",
    "pass": "CLAIMED_TRUE_UNVERIFIED",
    "fail": "CLAIMED_FALSE",
}

#: Opt 等级 → 协议层级。冻结标准是 VeryTightOpt（owner OD-1）。
FROZEN_STANDARD_TOKEN = "VeryTightOpt"
LEGACY_TOKENS = ("TightOpt", "TightOpt TightSCF", "LooseOpt", "Opt")


def _find(text, markers):
    """返回第一个命中的标记（保持 markers 顺序），没有则 None。"""
    if not text:
        return None
    for marker in markers:
        if marker in text:
            return marker
    return None


def classify(text):
    """从日志正文判三态，返回 ``{status, reason, marker, opt_section_present}``。

    顺序是**故意**的：先判失败（宁可判 FAIL，也不因为同时出现别的字样而放过），
    再判收敛，最后才在"有 Opt 段但没结论"和"根本没有 Opt 段"之间分开。
    """
    if text is None or not str(text).strip():
        return {"status": "UNKNOWN", "reason": "EMPTY_LOG", "marker": "",
                "opt_section_present": False}
    text = str(text)

    failed = _find(text, FAIL_MARKERS)
    if failed:
        return {"status": "FAIL", "reason": "OPT_DID_NOT_CONVERGE", "marker": failed,
                "opt_section_present": True}

    converged = _find(text, PASS_MARKERS)
    if converged:
        return {"status": "PASS", "reason": "OPT_CONVERGED_STATEMENT", "marker": converged,
                "opt_section_present": True}

    section = _find(text, OPT_SECTION_MARKERS)
    if section:
        # 有 Opt 段却没读到结论：不猜，留 UNKNOWN（例如日志被截断）
        return {"status": "UNKNOWN", "reason": "OPT_SECTION_WITHOUT_VERDICT",
                "marker": section, "opt_section_present": True}

    return {"status": "UNKNOWN", "reason": "OPT_SECTION_MISSING", "marker": "",
            "opt_section_present": False}


def classify_file(path):
    """按文件判三态。读不到文件 = ``UNKNOWN / LOG_UNREADABLE``，**绝不**当作通过。"""
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            return classify(handle.read())
    except OSError as exc:
        return {"status": "UNKNOWN", "reason": "LOG_UNREADABLE: %s" % exc,
                "marker": "", "opt_section_present": False}


def classify_segments(segments):
    """多段日志的合并判定。``segments`` 是 ``[(段名, 正文)]``，按给定顺序传。

    用途：HPC 续算导入的"规范日志"是**本地 Opt 段 + HPC 续算段**的拼接。
    只看拼接后的整体会把"本地段收敛、HPC 段只做频率"误判成 UNKNOWN，
    所以分段判、再合并：

    - 任一段 FAIL ⇒ FAIL（**后面的失败不会被前面的 PASS 掩盖**）；
    - 没有 FAIL 且任一段 PASS ⇒ PASS（并记录是哪一段给的证据）；
    - 全都没有 Opt 段 ⇒ UNKNOWN / OPT_SECTION_MISSING。

    返回 ``{status, reason, marker, segment, per_segment}``。
    """
    per_segment = []
    for name, text in segments:
        verdict = classify(text)
        per_segment.append({
            "segment": name,
            "status": verdict["status"],
            "reason": verdict["reason"],
            "marker": verdict["marker"],
        })
    failed = [s for s in per_segment if s["status"] == "FAIL"]
    passed = [s for s in per_segment if s["status"] == "PASS"]
    if failed:
        first = failed[0]
        return {"status": "FAIL", "reason": first["reason"], "marker": first["marker"],
                "segment": first["segment"], "per_segment": per_segment}
    if passed:
        first = passed[0]
        return {"status": "PASS", "reason": first["reason"], "marker": first["marker"],
                "segment": first["segment"], "per_segment": per_segment}
    reasons = {s["reason"] for s in per_segment}
    reason = ("OPT_SECTION_MISSING" if reasons <= {"OPT_SECTION_MISSING", "EMPTY_LOG"}
              else (reasons.pop() if len(reasons) == 1 else "NO_SEGMENT_VERDICT"))
    return {"status": "UNKNOWN", "reason": reason, "marker": "", "segment": "",
            "per_segment": per_segment}


def is_pass(value):
    """验收门唯一的"通过"判定：**只有** ``"PASS"`` 才算。

    ``"true"`` / ``True`` / ``""`` / ``None`` / ``"UNKNOWN"`` / 小写 ``"pass"``
    一律 ``False``。只容忍首尾空白（与 :func:`coerce_status` 同一规范化），
    **不做大小写折叠**；这是本模块最容易被"顺手放宽"的地方，别改。
    """
    return canonical_status(value) == "PASS"


def is_pass_compatible(value):
    """**兼容谓词**：新三态 ``"PASS"`` 与历史 marker 派生值 ``"true"`` 都算通过。

    为什么允许 ``"true"``：`work/wp2prod/*.json` 里的 ``"true"`` 是旧写入端
    **当场搜到收敛声明**才写的（`run_wp2_production.py` 旧代码
    `"true" if "THE OPTIMIZATION HAS CONVERGED" in text else "false"`），
    有证据来源，不是常量。若一律不认，历史 45 条严格腿会全部翻成"未验证"，
    那是改写冻结科学结论，不是修 bug。

    **不要拿它当验收门**。验收门用 :func:`is_pass`（只认 ``"PASS"``）；
    本谓词只用于"读历史账本做一致性比对"的读路径。
    """
    if not isinstance(value, str):
        return False
    text = value.strip()
    return text == "PASS" or text.lower() == "true"


def legacy_claim(value):
    """legacy 列值 → 它到底在声称什么（迁移/审计用，**不是**判定）。"""
    if value is None:
        return "MISSING"
    key = str(value).strip().lower()
    return LEGACY_MAP.get(key, "UNRECOGNISED: %r" % value)


#: PASS 必须绑定的证据键（config states.PASS.evidence_required：log path / sha256 / marker）。
#: 没有这三项的显式 PASS 只能降级为 UNKNOWN / EVIDENCE_MISSING。
PASS_EVIDENCE_KEYS = ("opt_converged_log_path", "opt_converged_log_sha256",
                      "opt_converged_marker")


def canonical_status(value):
    """只去掉首尾空白，**不做大小写折叠**；规范 token 是大写。"""
    return value.strip() if isinstance(value, str) else ""


def legacy_status(value):
    """legacy 声称值 → 状态：``false``/``fail`` ⇒ FAIL，其余 ⇒ UNKNOWN。

    **绝不对 legacy 声称返回 PASS**：``true``/``pass`` 只是旧写入端的断言，
    没有日志证据就不许升级。与 :func:`is_pass` 的"只有 PASS 通过"一致。
    """
    if legacy_claim(value) == "CLAIMED_FALSE":
        return "FAIL"
    return "UNKNOWN"


def has_pass_evidence(row):
    """显式 PASS 是否绑定了 config 要求的三项证据。"""
    if not hasattr(row, "get"):
        return False
    return all(isinstance(row.get(key), str) and row.get(key).strip()
               for key in PASS_EVIDENCE_KEYS)


def coerce_status(value):
    """把任意来源折成合法状态；**legacy 声称词永不升级为 PASS**。

    - 显式规范 token（``PASS``/``FAIL``/``UNKNOWN``/第四态）原样返回；
    - legacy ``"true"``/``"pass"``/``"True"`` ⇒ ``UNKNOWN``（声称不是结论）；
    - legacy ``"false"``/``"fail"`` ⇒ ``FAIL``；
    - 其它 ⇒ ``UNKNOWN``。
    """
    text = canonical_status(value)
    if text in STATES:
        return text
    upper = text.upper()
    if upper in ("TRUE", "PASS"):
        return "UNKNOWN"
    if upper in ("FALSE", "FAIL"):
        return "FAIL"
    return "UNKNOWN"


def strict_table_thresholds():
    """冻结五判据阈值（单一来源：orca_derivative_policy.VERY_TIGHT_THRESHOLDS）。

    不在本模块复制数值——复制就会与冻结口径漂移。导入失败时**抛错**而不是回退默认值。
    """
    try:
        from orca_derivative_policy import VERY_TIGHT_THRESHOLDS
    except ImportError:                     # 直接按路径加载本模块（测试）时补一次 sys.path
        import os
        import sys
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from orca_derivative_policy import VERY_TIGHT_THRESHOLDS
    return dict(VERY_TIGHT_THRESHOLDS)


def _finite_number(value):
    """解析有限实数；布尔、容器和不可解析输入不是测量证据。"""
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return number if math.isfinite(number) else None


def _count(value, minimum=0):
    number = _finite_number(value)
    if number is None or not number.is_integer() or number < minimum:
        return None
    return int(number)


def evaluate_strict_table(measured, thresholds=None):
    """五项逐条比对冻结表格，返回 ``{status, reason, unmet, evaluated, missing}``。

    判定语义（与 ORCA 收敛表一致，比较的是**绝对值**）：

    - 任何一项缺失 ⇒ ``UNKNOWN / STRICT_TABLE_NOT_EVALUATED``（不得记 PASS）；
    - 全部在阈值内 ⇒ ``PASS / STRICT_TABLE_MET``；
    - 至少一项超阈值 ⇒ ``CONVERGED_HURRAY_STRICT_TABLE_UNMET / STRICT_TABLE_ITEM_UNMET``，
      并在 ``unmet`` 里逐条给 ``item / measured / threshold / unit``（例如
      ``Energy change 1.05e-6 Eh vs 2e-7``）。

    **只做判定，不改任何冻结阈值、不把结果写回任何冻结表。**
    """
    limits = strict_table_thresholds() if thresholds is None else thresholds
    unmet, evaluated, missing = [], [], []
    for key, threshold_key, unit in STRICT_TABLE_ITEMS:
        value = measured.get(key) if hasattr(measured, "get") else None
        value = _finite_number(value)
        threshold = _finite_number(limits.get(threshold_key)) if hasattr(limits, "get") else None
        if value is None:
            missing.append(key)
            continue
        if threshold is None or threshold <= 0:
            missing.append("thresholds." + threshold_key)
            continue
        evaluated.append({"item": key, "measured": value, "threshold": threshold, "unit": unit})
        if abs(value) > threshold:
            unmet.append({"item": key, "measured": value, "threshold": threshold,
                          "unit": unit, "excess": abs(value) - threshold})
    if missing:
        return {"status": "UNKNOWN", "reason": "STRICT_TABLE_NOT_EVALUATED",
                "unmet": unmet, "evaluated": evaluated, "missing": missing}
    if unmet:
        return {"status": STRICT_TABLE_UNMET, "reason": "STRICT_TABLE_ITEM_UNMET",
                "unmet": unmet, "evaluated": evaluated, "missing": []}
    return {"status": "PASS", "reason": "STRICT_TABLE_MET",
            "unmet": [], "evaluated": evaluated, "missing": []}


def strict_table_flag(value):
    """下游标记用：该状态是否必须带 ``strict_table_unmet`` 标记。"""
    return coerce_status(value) == STRICT_TABLE_UNMET


def evaluate_hurray_strict_table(leg, thresholds=None):
    """**权威四条件判定**（Lead 2026-11-28）：HURRAY + 硬项全过 + 未过项 ⊆ {ΔE, MAX step}。

    输入 ``leg`` 用 WP3 pilot 的字段契约（``outputs/physics_completion/production/wp3_pilot_qc_v1.json``）：

        hurray, optimization_run_done, max_cycle_warning,
        n_atoms, imaginary_modes, gibbs_eh, connectivity_ok,
        frequency.mode_count,
        criteria: {"Energy change"|"RMS gradient"|"MAX gradient"|"RMS step"|"MAX step":
                   {"value", "tolerance", "converged"}}

    返回 ``{status, reason, unmet, failures, missing, strict_table_unmet_flag}``。判定顺序：

    1. 标记缺失 ⇒ UNKNOWN / HURRAY_FIELDS_MISSING（fail-closed，不猜）；
    2. 无 HURRAY / RUN DONE，或有 MaxIter 警告 ⇒ FAIL / HURRAY_MARKER_MISSING；
    3. 硬项（3N 模式、虚频=0、Gibbs 存在、连通性一致）任一不过或字段缺失 ⇒ FAIL / UNKNOWN；
    4. 自报 tolerance 与冻结值不同（放宽）⇒ FAIL / THRESHOLD_RELAXED；
    5. 未过项 ⊆ {Energy change, MAX step} ⇒ CONVERGED_HURRAY_STRICT_TABLE_UNMET；
       未过项含梯度类 / RMS step ⇒ FAIL / HURRAY_UNMET_OUTSIDE_ALLOWED_SET；
       五项全过 ⇒ PASS / HURRAY_ALL_CRITERIA_MET。

    **不改任何冻结阈值、不写任何冻结表。**
    """
    limits = strict_table_thresholds() if thresholds is None else thresholds
    missing, failures = [], []

    def _get(mapping, key):
        return mapping.get(key) if hasattr(mapping, "get") else None

    # 1) 三个收敛标记 + 正常终止/SCF 是否齐备；缺 → UNKNOWN（无从判定）
    marker_missing = [key for key in ("hurray", "optimization_run_done", "max_cycle_warning",
                                      "orca_terminated_normally", "scf_converged")
                      if type(_get(leg, key)) is not bool]
    if marker_missing:
        return {"status": "UNKNOWN", "reason": HURRAY_FIELDS_MISSING, "unmet": [],
                "failures": [], "missing": marker_missing, "strict_table_unmet_flag": False}
    # 2) 收敛标记本身不成立（无 HURRAY/RUN DONE 或有 MaxIter 警告）⇒ FAIL，
    #    优先于"硬项字段缺失"——日志已经明说没收敛，不需要再看数值
    if not (leg["hurray"] and leg["optimization_run_done"]) or leg["max_cycle_warning"]:
        failures.append("hurray/optimization_run_done/max_cycle_warning")
        return {"status": "FAIL", "reason": HURRAY_MARKER_MISSING, "unmet": [],
                "failures": failures, "missing": [], "strict_table_unmet_flag": False}
    # 2b) 第四态可进 Tier 1（按裁决），因此必须同时具备正常终止与 SCF 收敛证据；
    #     任一为 False ⇒ FAIL（不能让异常终止/未收敛 SCF 的腿混进 Tier 1）
    if not leg["orca_terminated_normally"]:
        return {"status": "FAIL", "reason": HURRAY_ABNORMAL_TERMINATION, "unmet": [],
                "failures": ["orca_terminated_normally is False"], "missing": [],
                "strict_table_unmet_flag": False}
    if not leg["scf_converged"]:
        return {"status": "FAIL", "reason": HURRAY_SCF_NOT_CONVERGED, "unmet": [],
                "failures": ["scf_converged is False"], "missing": [],
                "strict_table_unmet_flag": False}

    # 3) 硬项字段齐备性
    frequency = _get(leg, "frequency") or {}
    mode_count = _get(frequency, "mode_count")
    n_atoms = _get(leg, "n_atoms")
    imaginary = _get(leg, "imaginary_modes")
    gibbs = _get(leg, "gibbs_eh")
    connectivity = _get(leg, "connectivity_ok")
    n_atoms = _count(n_atoms, minimum=1)
    mode_count = _count(mode_count, minimum=1)
    imaginary = _count(imaginary)
    gibbs = _finite_number(gibbs)
    for name, value in (("n_atoms", n_atoms), ("frequency.mode_count", mode_count),
                        ("imaginary_modes", imaginary), ("gibbs_eh", gibbs)):
        if value is None:
            missing.append(name)
    if type(connectivity) is not bool:
        missing.append("connectivity_ok")
    criteria = _get(leg, "criteria") or {}
    for name in HURRAY_CRITERIA:
        entry = _get(criteria, name)
        if not hasattr(entry, "get"):
            missing.append("criteria.%s" % name)
            continue
        if _finite_number(entry.get("value")) is None:
            missing.append("criteria.%s.value" % name)
    if missing:
        return {"status": "UNKNOWN", "reason": HURRAY_FIELDS_MISSING, "unmet": [],
                "failures": [], "missing": missing, "strict_table_unmet_flag": False}

    # 4) 硬项
    if mode_count != 3 * n_atoms:
        failures.append("mode_count != 3N (%s vs %s)" % (mode_count, 3 * n_atoms))
    if imaginary != 0:
        failures.append("imaginary_modes=%s" % imaginary)
    if connectivity is not True:
        failures.append("connectivity_ok != True")
    if failures:
        return {"status": "FAIL", "reason": HURRAY_HARD_ITEM_FAILED, "unmet": [],
                "failures": failures, "missing": [], "strict_table_unmet_flag": False}

    # 4) 阈值不得被放宽
    relaxed = []
    for name in HURRAY_CRITERIA:
        entry = criteria.get(name) or {}
        reported = _finite_number(entry.get("tolerance"))
        frozen = _finite_number(_get(limits, CRITERIA_THRESHOLD_KEYS[name]))
        if (reported is None or frozen is None or reported <= 0 or frozen <= 0
                or abs(reported - frozen) > max(1e-12, 1e-9 * frozen)):
            relaxed.append("%s tolerance %r vs frozen %r" % (name, reported, frozen))
    if relaxed:
        return {"status": "FAIL", "reason": THRESHOLD_RELAXED, "unmet": [],
                "failures": relaxed, "missing": [], "strict_table_unmet_flag": False}

    # 5) 五项逐条
    unmet = []
    for name in HURRAY_CRITERIA:
        entry = criteria[name]
        value = float(entry["value"])
        frozen = float(limits[CRITERIA_THRESHOLD_KEYS[name]])
        if abs(value) > frozen:
            unmet.append({"criterion": name, "value": value, "tolerance": frozen})
    outside = [item["criterion"] for item in unmet if item["criterion"] not in HURRAY_ALLOWED_UNMET]
    if outside:
        return {"status": "FAIL", "reason": HURRAY_UNMET_OUTSIDE_ALLOWED_SET,
                "unmet": unmet, "failures": ["unmet outside allowed set: " + ";".join(outside)],
                "missing": [], "strict_table_unmet_flag": False}
    if unmet:
        return {"status": STRICT_TABLE_UNMET, "reason": HURRAY_STRICT_TABLE_UNMET,
                "unmet": unmet, "failures": [], "missing": [],
                "strict_table_unmet_flag": True}
    return {"status": "PASS", "reason": HURRAY_ALL_CRITERIA_MET, "unmet": [],
            "failures": [], "missing": [], "strict_table_unmet_flag": False}


def qc_fields(row):
    """从一行记录**派生**三态：``(status, reason)``，缺键 fail-closed。

    优先级（WP0-B / t14 第 3 项，t26 F1/F7 加固）：
    1. 行里已有显式三态 ``opt_converged_status`` → 采用（reason 缺失时补
       ``FIELD_MISSING``）；**显式 ``PASS`` 必须绑定 log path / sha256 / marker
       三项证据，否则降级为 ``UNKNOWN / EVIDENCE_MISSING``**；
    2. 否则读 legacy ``opt_converged``，走 :func:`legacy_status`
       （``true``/``pass`` → **UNKNOWN**、``false``/``fail`` → **FAIL**）；
    3. 两者都缺 → ``UNKNOWN / FIELD_MISSING``。

    **绝不**返回 ``PASS`` 以外的"通过"值，也**绝不**把缺键写成 ``true``/``false``
    —— 那正是本轮要修掉的 fail-open 形态。
    """
    status = row.get("opt_converged_status") if hasattr(row, "get") else None
    if isinstance(status, str) and status.strip():
        canon = canonical_status(status)
        if canon in STATES:
            if canon == "PASS" and not has_pass_evidence(row):
                return "UNKNOWN", "EVIDENCE_MISSING"
            reason = row.get("opt_converged_reason") or "FIELD_MISSING"
            return canon, reason
    legacy = row.get("opt_converged") if hasattr(row, "get") else None
    if legacy is None or str(legacy).strip() == "":
        return "UNKNOWN", "FIELD_MISSING"
    reason = (row.get("opt_converged_reason")
              or "DERIVED_FROM_LEGACY_CLAIM")
    return legacy_status(str(legacy)), reason


def qc_row(row):
    """一行里该写的三态字段：legacy 声称列 + status + reason。"""
    status, reason = qc_fields(row)
    legacy = "true" if status == "PASS" else ("false" if status == "FAIL" else "")
    return {"opt_converged": legacy, "opt_converged_status": status,
            "opt_converged_reason": reason}


def qc_verdict_fields(row):
    """**只加判决列**：``opt_converged_status/_reason``，不动 legacy 声称列。

    用于"把已有账本原样折进交付表"的生成器：它没有重新读日志，只把载荷里的
    legacy 声称转述出来，所以**不得**在这里改写那列（否则就是把历史声称改写成
    我们的判决）。legacy 原值与 status 判决并存，正是迁移映射要表达的东西：
    legacy ``"true"`` = ``CLAIMED_TRUE_UNVERIFIED``，status 才是结论。
    """
    status, reason = qc_fields(row)
    return {"opt_converged_status": status, "opt_converged_reason": reason}


def protocol_tier(opt_level):
    """Opt 等级字符串 → 协议层级。

    - 含 ``VeryTightOpt``  ⇒ ``FROZEN_STANDARD``
    - 含 ``TightOpt``/``LooseOpt``/单独 ``Opt`` ⇒ ``LEGACY_PILOT``（不得追认合规）
    - 空 / 认不出 ⇒ ``UNKNOWN``（fail-closed）
    """
    if not opt_level:
        return "UNKNOWN"
    text = str(opt_level)
    if FROZEN_STANDARD_TOKEN in text:
        return "FROZEN_STANDARD"
    # 注意顺序：VeryTightOpt 里也含 "TightOpt"，所以必须先判标准档。
    if re.search(r"\bTightOpt\b", text):
        return "LEGACY_PILOT"
    if re.search(r"\b(LooseOpt|Opt)\b", text):
        return "LEGACY_PILOT"
    return "UNKNOWN"


def tier_note(tier):
    """给账本用的人话解释，避免读者把 LEGACY_PILOT 误读成"通过了"。"""
    return {
        "FROZEN_STANDARD": "满足冻结的 VeryTightOpt 要求",
        "LEGACY_PILOT": "TightOpt/更松：只作 legacy/pilot 记账，不追认合规；严格协议证据须另行登记",
        "UNKNOWN": "Opt 等级不可判（字段缺失或无法识别）→ 不得当作合规",
    }.get(tier, "不可判")


if __name__ == "__main__":          # 手测：三态与 fail-closed 的最小例子
    cases = {
        "THE OPTIMIZATION HAS CONVERGED": "PASS",
        "GEOMETRY OPTIMIZATION DID NOT CONVERGE": "FAIL",
        "AnFreq only, no Opt section": "UNKNOWN",
        "": "UNKNOWN",
    }
    for text, expect in cases.items():
        got = classify(text)
        flag = "ok" if got["status"] == expect else "MISMATCH"
        print("%-45s -> %-8s (%s) [%s]" % (repr(text)[:45], got["status"], got["reason"], flag))
    print("is_pass('true') =", is_pass("true"), "| is_pass('PASS') =", is_pass("PASS"))
    print("tier('! ... TightOpt TightSCF') =", protocol_tier("! wB97X-D4 def2-TZVPD Opt TightOpt"))
    print("tier('! ... VeryTightOpt') =", protocol_tier("! wB97X-D4 def2-TZVPD Opt VeryTightOpt"))
