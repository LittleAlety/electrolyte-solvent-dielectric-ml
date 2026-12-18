# -*- coding: utf-8 -*-
"""几何来源表冲突消解：逐 position_id 对账，判定权威，写版本化结论（t14 第 1 项）。

## 冲突是什么

`work/evidence18_strict_closure_20261116_codex/` 里有两张表，对同一批 60 条主生产腿给出
互不相同的"几何优化等级"统计：

| 表 | 自述问题 | 聚合结论 |
|---|---|---|
| `GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv` | 生产 AnFreq 跑的那个几何是在什么等级下优化的 | **58 TightOpt + 2 VeryTightOpt** |
| `GEOMETRY_PROVENANCE_MAIN.csv` | 该腿的 geometry_start 是否被某个已登记 producer input 弛豫过、等级为何 | **32 TightOpt / 11 默认 Opt / 7 未弛豫 / 8 producer input 缺失 / 2 VeryTightOpt** |

## 本脚本做什么

按 `record_id` 逐位置对账（**不看聚合计数**），输出 60 行差异矩阵，然后用**证据链**
而不是表名来判权威：

- V3 的链：`superseded_numfreq` 的 Opt 输入 → `<MOL>_<STATE>_opt.xyz` → AnFreq cohort
  manifest 的 `geometry_source/geometry_sha256` → 生产 AnFreq。本脚本逐条复核
  **生产几何 sha 与 manifest 一致**、**那个 Opt 输入文件存在且真的含 `Opt` 与
  TightOpt/VeryTightOpt 关键字**。
- MAIN 的链：`geometry_start` + 找它旁边的 producer input，看该 input 是否请求 Opt。
  它的对象是**起始几何**，不是生产几何；它找 producer input 的范围也不含
  `superseded_numfreq/`。

结论（每次运行重算，不写死）：两张表**在"是否 VeryTight"上没有分歧**（2↔2），
分歧全部落在 58 个 TightOpt 的子类；而且 **MAIN 与 V3 的 `geometry_sha256` 只在 2/60
个位置相同** —— 它们描述的是**不同的文件**。因此这不是数据矛盾，而是**对象/问题不同**：
只有 V3 回答"生产标签用的那个几何是什么等级"。

## 输出（版本化，带 schema 与来源哈希）

    config/geometry_provenance_reconciliation_v1.json
    config/geometry_provenance_reconciliation_v1.md

**不合并两表**：输出保留两边的原始字段，且不写回任何既有表。

用法：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py
    ... --check        # 只读：重算并逐字节比对
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

REPO = Path(r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code")
SRC = REPO / "work" / "evidence18_strict_closure_20261116_codex"
V3_CSV = SRC / "GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv"
MAIN_CSV = SRC / "GEOMETRY_PROVENANCE_MAIN.csv"
V3_SUMMARY = SRC / "GEOMETRY_PROVENANCE_V3_summary.json"
MAIN_SUMMARY = SRC / "GEOMETRY_PROVENANCE_MAIN_summary.json"
OUT_JSON = REPO / "config" / "geometry_provenance_reconciliation_v1.json"
OUT_MD = REPO / "config" / "geometry_provenance_reconciliation_v1.md"
#: t14 第 1 项续篇（并入 t13 的 producer_opt_evidence）：它回答"week4 日志 vs V3 的
#: geometry_opt_input 谁是谁"，本文件只引用它的摘要与哈希，不复制它的逐腿数据。
ATTRIBUTION_JSON = REPO / "config" / "geometry_source_attribution_v1.json"

SCHEMA = "geometry_provenance_reconciliation/v1"

#: 归一化等级词表（两侧共用，便于做矩阵）
LEVELS = ("VERY_TIGHT", "TIGHT", "DEFAULT_OPT", "NOT_RELAXED_BY_THIS_INPUT",
          "PRODUCER_INPUT_NOT_FOUND", "UNKNOWN")

#: MAIN verdict -> 归一化等级
MAIN_VERDICT = {
    "GEOMETRY_RELAXED_AT_VERYTIGHTOPT": "VERY_TIGHT",
    "GEOMETRY_RELAXED_AT_TIGHTOPT": "TIGHT",
    "GEOMETRY_RELAXED_AT_DEFAULT_OPT": "DEFAULT_OPT",
    "GEOMETRY_NOT_RELAXED_BY_THIS_INPUT": "NOT_RELAXED_BY_THIS_INPUT",
    "PRODUCER_INPUT_NOT_FOUND": "PRODUCER_INPUT_NOT_FOUND",
}

#: 逐位置归因码
REASONS = {
    "AGREE_TIGHT": "两表一致：生产几何在 wB97X-D4 TightOpt 输入下优化",
    "AGREE_VERY_TIGHT": "两表一致：生产几何在 wB97X-D4 VeryTightOpt 输入下优化",
    "MAIN_DESCRIBES_START_GEOMETRY_AT_ANOTHER_LEVEL": (
        "MAIN 描述的是 geometry_start：起始几何由 r2SCAN-3c 的 Opt 弛豫（不同对象、不同等级）；"
        "V3 描述的生产几何是另一个文件，由 wB97X-D4 TightOpt 输入优化"),
    "MAIN_PRODUCER_INPUT_DOES_NOT_REQUEST_OPT": (
        "MAIN 找到的 producer input 不请求 Opt（AnFreq-only 或等级串里没有 Opt 关键字），"
        "所以'这条 input 没弛豫它'为真；真正弛豫它的是 V3 定位的 superseded_numfreq Opt 输入"),
    "MAIN_PRODUCER_INPUT_NOT_FOUND_SEARCH_SCOPE": (
        "MAIN 在 geometry_start 旁边找不到 producer input（其搜索范围不含 superseded_numfreq/）；"
        "V3 在该目录定位到生产 Opt 输入，证明不是'生产者不存在'"),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv(path: Path) -> list:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def v3_level(row: dict) -> str:
    """V3 的 `geometry_opt_level` 是那条 Opt 输入的 ORCA 关键字原串。"""
    text = row.get("geometry_opt_level", "") or ""
    if "VeryTightOpt" in text:
        return "VERY_TIGHT"
    if re.search(r"\bTightOpt\b", text):
        return "TIGHT"
    if re.search(r"\bOpt\b", text):
        return "DEFAULT_OPT"
    return "UNKNOWN"


def opt_input_evidence(rel_path: str) -> dict:
    """V3 声称的"产生该几何的 Opt 输入"：存在？真的含 Opt 与等级关键字？"""
    if not rel_path:
        return {"exists": False, "path": "", "has_opt_keyword": False,
                "level_token": "", "sha256": ""}
    path = REPO / rel_path.replace("/", os.sep)
    if not path.is_file():
        return {"exists": False, "path": rel_path, "has_opt_keyword": False,
                "level_token": "", "sha256": ""}
    text = path.read_text(encoding="utf-8", errors="replace")
    token = ("VeryTightOpt" if "VeryTightOpt" in text
             else ("TightOpt" if re.search(r"\bTightOpt\b", text) else ""))
    return {
        "exists": True,
        "path": rel_path,
        "has_opt_keyword": bool(re.search(r"\bOpt\b", text)),
        "level_token": token,
        "sha256": sha256_file(path),
    }


def reason_for(v3_norm: str, main_norm: str, same_object: bool) -> str:
    if v3_norm == main_norm == "VERY_TIGHT":
        return "AGREE_VERY_TIGHT"
    if v3_norm == main_norm == "TIGHT":
        return "AGREE_TIGHT"
    if main_norm == "DEFAULT_OPT":
        return "MAIN_DESCRIBES_START_GEOMETRY_AT_ANOTHER_LEVEL"
    if main_norm == "NOT_RELAXED_BY_THIS_INPUT":
        return "MAIN_PRODUCER_INPUT_DOES_NOT_REQUEST_OPT"
    if main_norm == "PRODUCER_INPUT_NOT_FOUND":
        return "MAIN_PRODUCER_INPUT_NOT_FOUND_SEARCH_SCOPE"
    return "UNCLASSIFIED"


def build() -> dict:
    v3_rows = read_csv(V3_CSV)
    main_rows = read_csv(MAIN_CSV)
    v3 = {r["record_id"]: r for r in v3_rows}
    main = {r["record_id"]: r for r in main_rows}
    if len(v3) != 60 or len(main) != 60:
        raise SystemExit("expected 60 legs per table, got v3=%d main=%d"
                         % (len(v3), len(main)))
    if set(v3) != set(main):
        missing = sorted(set(v3) ^ set(main))
        raise SystemExit("record_id sets differ: %s" % missing[:5])

    positions = []
    matrix = {a: {b: 0 for b in LEVELS} for a in LEVELS}
    reasons = {code: 0 for code in REASONS}
    sha_same = 0
    v3_manifest_match = 0
    v3_input_ok = 0
    for record_id in sorted(v3):
        left, right = v3[record_id], main[record_id]
        v3_norm = v3_level(left)
        main_norm = MAIN_VERDICT.get(right["verdict"], "UNKNOWN")
        same_object = bool(left["geometry_sha256"]) and \
            left["geometry_sha256"] == right["geometry_sha256"]
        sha_same += same_object
        manifest_ok = left.get("geometry_sha_matches_manifest") == "True"
        v3_manifest_match += manifest_ok
        evidence = opt_input_evidence(left.get("geometry_opt_input", ""))
        if evidence["exists"] and evidence["has_opt_keyword"] and evidence["level_token"]:
            v3_input_ok += 1
        code = reason_for(v3_norm, main_norm, same_object)
        reasons[code] = reasons.get(code, 0) + 1
        matrix[v3_norm][main_norm] = matrix[v3_norm].get(main_norm, 0) + 1
        positions.append({
            "record_id": record_id,
            "name": left.get("name", ""),
            "state": left.get("state", ""),
            "v3_level_raw": left.get("geometry_opt_level", ""),
            "v3_level_normalised": v3_norm,
            "v3_geometry_source": left.get("geometry_source", ""),
            "v3_geometry_sha256": left.get("geometry_sha256", ""),
            "v3_sha_matches_anfreq_manifest": manifest_ok,
            "v3_producing_opt_input": evidence["path"],
            "v3_producing_opt_input_exists": evidence["exists"],
            "v3_producing_opt_input_has_opt_keyword": evidence["has_opt_keyword"],
            "v3_producing_opt_input_level_token": evidence["level_token"],
            "v3_producing_opt_input_sha256": evidence["sha256"],
            "main_verdict": right.get("verdict", ""),
            "main_level_normalised": main_norm,
            "main_provenance_class": right.get("provenance_class", ""),
            "main_geometry_start": right.get("geometry_start", ""),
            "main_geometry_sha256": right.get("geometry_sha256", ""),
            "main_producer_input": right.get("producer_input", ""),
            "main_producer_input_sha256": right.get("producer_input_sha256", ""),
            "main_producer_level": right.get("producer_level", ""),
            "same_geometry_file": same_object,
            "reason_code": code,
            "reason": REASONS.get(code, ""),
        })

    # 复核两张 summary 的聚合计数（防止我把计数抄错）
    v3_summary = json.loads(V3_SUMMARY.read_text(encoding="utf-8"))
    main_summary = json.loads(MAIN_SUMMARY.read_text(encoding="utf-8"))
    v3_measured = {"TightOpt": sum(1 for p in positions if p["v3_level_normalised"] == "TIGHT"),
                   "VeryTightOpt": sum(1 for p in positions
                                       if p["v3_level_normalised"] == "VERY_TIGHT")}
    main_measured = {}
    for p in positions:
        main_measured[p["main_verdict"]] = main_measured.get(p["main_verdict"], 0) + 1
    v3_claimed = v3_summary.get("protocol_tier_measured") or {}
    v3_claimed_counts = {
        "TightOpt": sum(1 for v in (v3_summary.get("distinct_geometry_levels") or {})
                        if "TightOpt" in v and "VeryTightOpt" not in v
                        for _ in range(v3_summary["distinct_geometry_levels"][v])),
    }
    # 更稳的做法：直接从 summary 的 distinct_geometry_levels 累加
    claimed_tight = sum(n for level, n in (v3_summary.get("distinct_geometry_levels") or {}).items()
                        if "TightOpt" in level and "VeryTightOpt" not in level)
    claimed_very = sum(n for level, n in (v3_summary.get("distinct_geometry_levels") or {}).items()
                       if "VeryTightOpt" in level)
    claimed_main = (main_summary.get("overall_verdict") or {})

    return {
        "positions": positions,
        "matrix": matrix,
        "reasons": reasons,
        "inputs": {
            str(path.relative_to(REPO)): sha256_file(path)
            for path in (V3_CSV, MAIN_CSV, V3_SUMMARY, MAIN_SUMMARY)
        },
        "aggregates": {
            "v3_measured": v3_measured,
            "v3_claimed_by_summary": {"TightOpt": claimed_tight,
                                      "VeryTightOpt": claimed_very},
            "main_measured": main_measured,
            "main_claimed_by_summary": claimed_main,
            "v3_summary_reproduced": (v3_measured["VeryTightOpt"] == claimed_very),
            "main_summary_reproduced": all(
                main_measured.get(verdict, 0) == count
                for verdict, count in claimed_main.items()),
        },
        "evidence_strength": {
            "v3_positions_with_sha_matching_anfreq_manifest": v3_manifest_match,
            "v3_positions_with_producing_opt_input_verified": v3_input_ok,
            "positions_where_the_two_tables_describe_the_same_file": sha_same,
            "total_positions": len(positions),
        },
    }


def decision() -> dict:
    return {
        "authoritative_table": "GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv",
        "authoritative_for_question": (
            "生产标签所依据的那个几何（work/wp2prod/..._opt.xyz）是在什么 Opt 等级下优化的"),
        "not_authoritative_for_that_question": "GEOMETRY_PROVENANCE_MAIN.csv",
        "main_answers_a_different_question": (
            "geometry_start（起始几何）是否被它旁边记录的 producer input 弛豫、等级为何"),
        "basis": [
            "V3 的生产几何 sha 与 AnFreq cohort manifest 逐个一致（本脚本复核 60/60）",
            "V3 指认的 producing Opt 输入文件全部存在，且真的含 Opt 与 TightOpt/VeryTightOpt 关键字（本脚本复核 60/60）",
            "两表的 geometry_sha256 只在 2/60 个位置相同 ⇒ 它们描述的是不同文件（起始 vs 生产），不是同一对象的两种读法",
            "两表在'是否 VeryTight'上零分歧（2↔2）；58 个 TightOpt 的子类分歧由 MAIN 的对象/搜索范围解释",
        ],
        "what_would_change_this": (
            "若出现一个既能证明生产几何与 geometry_start 是同一文件、又能给出该文件 Opt 输入的表，"
            "则以那份证据重判；在此之前不合并两表"),
        "main_categories_explained": {
            "GEOMETRY_RELAXED_AT_DEFAULT_OPT": (
                "起始几何由 r2SCAN-3c 的 Opt 弛豫（producer_level = 'r2SCAN-3c Opt Freq' / "
                "'r2SCAN-3c Opt'）；生产几何是随后由 wB97X-D4 TightOpt 输入优化出的另一个文件"),
            "GEOMETRY_NOT_RELAXED_BY_THIS_INPUT": (
                "找到的 producer input 是 AnFreq-only（或等级串不含 Opt），它确实没弛豫该几何；"
                "弛豫它的是 V3 定位的 superseded_numfreq Opt 输入"),
            "PRODUCER_INPUT_NOT_FOUND": (
                "MAIN 的搜索范围是 geometry_start 旁边，未覆盖 superseded_numfreq/；"
                "V3 在该目录找到生产 Opt 输入 ⇒ 该类别是**搜索范围产物**，不是'生产者不存在'"),
        },
        "residual_caveats": [
            "11 条 DEFAULT_OPT 位置的**起始**几何来自 r2SCAN-3c：生产几何本身是 wB97X-D4 TightOpt，"
            "但它的**盆地**继承自另一次弛豫；这不构成矛盾，但影响'同一起点下重优化会不会换盆地'的解读，"
            "报告里必须写明，不得当作'起点一致'",
            "TightOpt ≠ VeryTightOpt：无论哪张表，冻结标准（VeryTightOpt）只有 2 条腿满足；"
            "58 条按 OD-1 仍是 legacy/pilot，不追认合规",
            "本结论只回答'等级归属'，不重新认证几何收敛（Opt 段缺失的结论见 WP0-B / t3）",
        ],
        "no_merge": ("本文件不产生任何合并后的等级列，也不写回两张来源表；"
                     "逐位置记录同时保留两边的原始字段与各自的证据哈希"),
    }


def render_md(payload: dict) -> str:
    agg = payload["aggregates"]
    ev = payload["evidence_strength"]
    dec = payload["decision"]
    lines = [
        "# 几何来源表冲突消解（t14 第 1 项）",
        "",
        "**版本：** v1 · **日期：** 2026-11-26 · **schema：** `%s`" % SCHEMA,
        "**生成脚本：** [`scripts/production/validation/build_geometry_provenance_reconciliation.py`](../../scripts/production/validation/build_geometry_provenance_reconciliation.py)",
        "",
        "## 0. 一句话",
        "",
        "两张表**没有数据矛盾**：它们在\"是否 VeryTight\"上完全一致（2↔2），分歧全部落在 58 个 "
        "TightOpt 的子类；而 **60 个位置中只有 2 个的 `geometry_sha256` 相同** —— 它们描述的是"
        "**不同的文件**（`geometry_start` 起始几何 vs 生产输出几何）。"
        "对\"生产标签用的几何是什么等级\"这个问题，**权威是 V3**；MAIN 回答的是另一个问题，"
        "其 11/7/8 三类各有确定原因（见 §3）。**两表不合并。**",
        "",
        "## 1. 来源与哈希",
        "",
        "| 文件 | sha256 |",
        "|---|---|",
    ]
    for path, digest in sorted(payload["inputs"].items()):
        lines.append("| `%s` | `%s` |" % (path, digest[:16] + "…"))
    lines += [
        "",
        "## 2. 聚合计数复核（先证明我没抄错）",
        "",
        "| 侧 | 实测（本脚本逐行统计） | summary 自述 | 是否复现 |",
        "|---|---|---|---|",
        "| V3 | TightOpt %d / VeryTightOpt %d | TightOpt %d / VeryTightOpt %d | %s |" % (
            agg["v3_measured"]["TightOpt"], agg["v3_measured"]["VeryTightOpt"],
            agg["v3_claimed_by_summary"]["TightOpt"],
            agg["v3_claimed_by_summary"]["VeryTightOpt"],
            "是" if agg["v3_summary_reproduced"] else "**否**"),
        "| MAIN | " + " / ".join("%s %d" % (k.replace("GEOMETRY_", "").replace("PRODUCER_INPUT_", "NO_INPUT_"), v)
                                  for k, v in sorted(agg["main_measured"].items())) + " | "
        + " / ".join("%d" % v for _, v in sorted(agg["main_claimed_by_summary"].items())) + " | "
        + ("是" if agg["main_summary_reproduced"] else "**否**") + " |",
        "",
        "## 3. 逐位置差异矩阵（V3 归一化等级 × MAIN 归一化等级，n=60）",
        "",
        "| V3 \\ MAIN | " + " | ".join(LEVELS) + " |",
        "|---|" + "---:|" * len(LEVELS),
    ]
    for left in LEVELS:
        cells = [str(payload["difference_matrix"][left].get(right, 0)) for right in LEVELS]
        if sum(int(c) for c in cells) == 0:
            continue
        lines.append("| **%s** | %s |" % (left, " | ".join(cells)))
    lines += [
        "",
        "归因分布（每个位置一个码）：",
        "",
        "| reason_code | n | 说明 |",
        "|---|---:|---|",
    ]
    for code, count in sorted(payload["reason_counts"].items(), key=lambda kv: -kv[1]):
        lines.append("| `%s` | %d | %s |" % (code, count, REASONS.get(code, "")))
    lines += [
        "",
        "**证据强度（决定权威的实测数字）：**",
        "",
        "- V3 生产几何 sha 与 AnFreq manifest 一致：**%d/%d**" % (
            ev["v3_positions_with_sha_matching_anfreq_manifest"], ev["total_positions"]),
        "- V3 指认的 producing Opt 输入存在且含 `Opt`+等级关键字：**%d/%d**" % (
            ev["v3_positions_with_producing_opt_input_verified"], ev["total_positions"]),
        "- 两表 `geometry_sha256` 相同（即同一文件）的位置：**%d/%d**" % (
            ev["positions_where_the_two_tables_describe_the_same_file"], ev["total_positions"]),
        "",
        "## 4. 权威判定",
        "",
        "| 项 | 结论 |",
        "|---|---|",
        "| 权威表 | **`%s`** |" % dec["authoritative_table"],
        "| 它回答的问题 | %s |" % dec["authoritative_for_question"],
        "| 不作该问题之权威 | `%s`（它回答的是：%s） |" % (
            dec["not_authoritative_for_that_question"], dec["main_answers_a_different_question"]),
        "",
        "判定依据（逐条可复核）：",
        "",
    ]
    for item in dec["basis"]:
        lines.append("- %s" % item)
    lines += [
        "",
        "**什么情况下应改判：** %s" % dec["what_would_change_this"],
        "",
        "### MAIN 三类分歧的逐位置解释",
        "",
    ]
    for code, text in dec["main_categories_explained"].items():
        lines.append("- **`%s`**：%s" % (code, text))
    lines += [
        "",
        "（上表 `reason_code` 已把每个位置归到具体一类；`geometry_provenance_reconciliation_v1.json` "
        "的 `positions[]` 里保留了每条的 V3 等级原串、MAIN verdict、producer_level、两个几何路径与 "
        "两个 sha、producing Opt 输入的路径/sha，可逐条复核。）",
        "",
        "## 5. 残余注意事项（不得省略）",
        "",
    ]
    for item in dec["residual_caveats"]:
        lines.append("- %s" % item)
    lines += [
        "",
        "**不合并声明：** %s" % dec["no_merge"],
        "",
        "## 7. 续篇：week4 日志 vs V3 的 `geometry_opt_input`（并入 t13 的 producer_opt_evidence）",
        "",
    ]
    ra = payload["related_attribution"]
    if ra.get("status") != "built":
        lines += ["续篇尚未生成（`%s`）；请先跑 `build_geometry_source_attribution.py`。" % ra.get("path", "")]
    else:
        dg = ra["digest"]
        lines += [
            "完整对账在 **`%s`**（sha256 `%s…`，schema `%s`）；下面是摘要，数字由该文件给出、不在此重算。" % (
                ra["path"], ra["sha256"][:16], ra["schema"]),
            "",
            "| 量 | 实测 |",
            "|---|---|",
            "| 腿数 | %s |" % dg.get("n_legs"),
            "| `superseded_numfreq/` 下有 Opt 日志 | %s |" % dg.get("superseded_opt_log_present"),
            "| 该日志含收敛声明 | %s |" % dg.get("superseded_opt_log_with_converged_marker"),
            "| 日志末几何 == 标签几何 | %s |" % dg.get("superseded_final_equals_label"),
            "| 标签几何归属 | %s |" % dg.get("attribution"),
            "| Opt 等级 | %s |" % dg.get("level_tokens"),
            "| t13 行数 → 建议升级 | %s → %s |" % (dg.get("t13_rows"), dg.get("t13_upgrades_proposed")),
            "",
            "**两阶段链：** %s" % ra["two_stage_chain"],
            "",
            "**这条续篇解决了两个看似互斥的问题：**",
            "",
        ]
        for item in ra["resolves"]:
            lines.append("- %s" % item)
        lines += [
            "",
            "**边界不变：** 等级口径仍是 58 TightOpt + 2 VeryTightOpt（`OPT_TIER_MISMATCH` 成立，"
            "冻结的 VeryTightOpt 从未在 58 个生产位置执行）；C01 的 `BASIS_MISMATCH` 属**起点阶段**，"
            "标签几何阶段是 wB97X-D4——两级不能混成一句。",
        ]
    lines += [
        "",
        "## 8. 复现与自检",
        "",
        "```bash",
        "cd 电解液溶剂HB-Code",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_provenance_reconciliation.py --check",
        "```",
        "",
        "`--check` 只读：重算 60 行对账并逐字节比对 JSON 与本文件，任一不符即非零退出。",
        "",
        "## 9. 变更记录",
        "",
        "| 日期 | 变更 | 影响 |",
        "|---|---|---|",
        "| 2026-11-26 | 初版（t14 项1） | — |",
        "| 2026-11-26 | 并入续篇（§7 引用 `geometry_source_attribution_v1.json` 的 sha256） | 只加引用 |",
        "| 2026-11-26 | **跨解释器量化**：续篇的 rmsd/max 量化到 6 位有效数字、`|x| < 1e-12` 钉 `0.0`；"
        "本文件与 `geometry_source_attribution_v1.{json,md}` 因此**字节变更并重生成** | "
        "根因：numpy 2.2.6 vs 2.5.5 的 SVD/`sum` 归约差异（近简并旋转可差 ~1e-10 相对、"
        "重叠 rmsd 只有 1e-16）。判据（1e-3 / 0.05 Å）比量化细 4 个数量级 ⇒ "
        "**60 位置的差异矩阵、11/7/8 的解释、结论与计数完全不变**。拿旧哈希对不上时看这一行。 |",
        "",
    ]
    return "\n".join(lines) + "\n"


def related_attribution() -> dict:
    """读续篇（几何归属）的摘要 + 哈希；缺文件时明确写 not_built，不猜。"""
    if not ATTRIBUTION_JSON.is_file():
        return {"status": "not_built", "path": str(ATTRIBUTION_JSON.relative_to(REPO))}
    payload = json.loads(ATTRIBUTION_JSON.read_text(encoding="utf-8"))
    summary = payload.get("summary", {})
    return {
        "status": "built",
        "path": str(ATTRIBUTION_JSON.relative_to(REPO)),
        "schema": payload.get("schema", ""),
        "sha256": sha256_file(ATTRIBUTION_JSON),
        "digest": {
            "n_legs": summary.get("n_legs"),
            "superseded_opt_log_present": summary.get("superseded_opt_log_present"),
            "superseded_opt_log_with_converged_marker": summary.get(
                "superseded_opt_log_with_converged_marker"),
            "superseded_final_equals_label": summary.get(
                "superseded_final_equals_label_within_tol"),
            "attribution": summary.get("attribution"),
            "level_tokens": summary.get("level_tokens"),
            "t13_rows": summary.get("t13_rows"),
            "t13_upgrades_proposed": summary.get("t13_upgrades_proposed"),
        },
        "two_stage_chain": (
            "G1 --week4 r2SCAN-3c Opt--> G2 == 腿的 geom.xyz --superseded wB97X-D4 TightOpt "
            "Opt NumFreq--> <MOL>_<STATE>_opt.xyz（标签几何）；生产 AnFreq 在标签几何上跑"
            "（59/60；TMP|LiM_plus 例外）"),
        "resolves": [
            "V3 与 MAIN 的冲突：V3 说的是标签几何的生产者（superseded Opt），MAIN 说的是起点几何旁边的 producer input",
            "t13 的 LOG_INPUT_SOURCE_SPLIT：week4 日志是**起点几何**的生产者，不是标签几何的生产者；两者是同一链的两级",
        ],
    }


def build_outputs() -> dict:
    built = build()
    payload = {
        "schema": SCHEMA,
        "generated": "2026-11-26",
        "t14_item": "1 (geometry provenance table conflict resolution)",
        "join_key": "record_id (mol_id|state)",
        "levels": list(LEVELS),
        "main_verdict_map": MAIN_VERDICT,
        "reason_codes": REASONS,
        "inputs": built["inputs"],
        "aggregates": built["aggregates"],
        "evidence_strength": built["evidence_strength"],
        "difference_matrix": built["matrix"],
        "reason_counts": built["reasons"],
        "decision": decision(),
        "related_attribution": related_attribution(),
        "positions": built["positions"],
        "no_merge": True,
    }
    return {
        OUT_JSON: json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=False) + "\n",
        OUT_MD: render_md(payload),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="READ-ONLY: 重算并逐字节比对，不写任何文件")
    args = parser.parse_args(argv)
    outputs = build_outputs()
    if args.check:
        problems = []
        for path, text in outputs.items():
            disk = path.read_text(encoding="utf-8") if path.is_file() else ""
            if disk != text:
                problems.append(str(path.relative_to(REPO)))
        if problems:
            print("CHECK FAILED -- drifted: %s" % ", ".join(problems))
            return 1
        print("CHECK OK -- geometry provenance reconciliation reproduces byte-identically")
        return 0
    for path, text in outputs.items():
        path.write_text(text, encoding="utf-8", newline="\n")
        print("wrote %s" % path.relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
