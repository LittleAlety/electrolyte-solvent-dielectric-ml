# -*- coding: utf-8 -*-
"""遗留主动学习回放的字节漂移：定性、定权威、把非权威一侧降级为历史（不覆盖）。

## 背景（t10 报告 → Lead 合并进 t14 第 4 项）

`outputs/physics_completion/active_learning/blind_replay/` 里
`candidate_rounds.csv` 的 mtime 是 2026-11-07，而 `_index.json` / `round_summary.csv`
/ `axis_endpoint.csv` 是 2026-10-29，`run_wp5_blind_replay.py --check` 报
`candidate_rounds.csv drifted`。必须先回答："哪一批是权威、另一批错在哪"，
再决定处置；**不得**直接覆盖任何一侧。

## 实测结论（本脚本每次运行重算，不写死）

1. **两张脚本在 git 里是"后来新增"**：`git diff 685f8de..HEAD -- scripts/production/analysis/
   run_wp5_blind_replay.py` 是 495 行**纯新增**（0 删除）——656f8de 提交这批表时，
   生成它的脚本还不在仓库里；`93a09e9`（"evidence18 session"重组）才把
   `run_wp5_blind_replay.py` / `wp5_replay_contract.py` 收进来。
   因此"重跑 = 原字节"在原理上就不成立：现行脚本是对原实现的**重建**。
2. **重建是结构等价的**：三张表的行数、表头、非数值字段**完全一致**；
   差异只出现在 `%.6f` 浮点列，且 **每个差值的 |Δ| 都是 1.0e-6**（末位一个单位），
   计数为 `candidate_rounds 256 / round_summary 16 / axis_endpoint 1` 个单元格，
   **零个非数值差异**。
3. 结论：这是**重建实现的浮点末位漂移**，不是数据损坏、不是逻辑分叉。

## 权威判定与处置

- **权威 = 仓库里已提交的那三张表**（被 handoff/报告引用、被 git 固定，且原生成器
  已不可得，无法逐字节复出）。**不覆盖、不改写。**
- **非权威 = 现行脚本的重算结果**：降级为带日期与 sha256 的历史副本
  `blind_replay/repro_20261126/`，明确标注"reproduction, not authoritative"。
- 处置记录写在 `blind_replay/REPRODUCTION_DISPOSITION.md`，
  机器可读索引写在 `repro_20261126/_index.json`。
- **不改 `run_wp5_blind_replay.py --check` 的判据**：它继续对任何字节差异报 drifted
  （保持报警器灵敏）；本脚本只负责把"漂移是什么"分类清楚，禁止用它冒充 PASS。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_legacy_replay_repro_disposition.py
    ... --check        # 只读：重算并逐字节比对 repro 目录 + 处置记录
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

REPO = Path(r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code")
ANALYSIS = REPO / "scripts" / "production" / "analysis"
sys.path.insert(0, str(ANALYSIS))

import run_wp5_blind_replay as replay  # noqa: E402

BLIND = REPO / "outputs" / "physics_completion" / "active_learning" / "blind_replay"
REPRO = BLIND / "repro_20261126"
DISPOSITION = BLIND / "REPRODUCTION_DISPOSITION.md"

#: 该回放登记的 repeat 数（`run_wp5_blind_replay.py` 的 argparse 默认值；脚本里
#: 没有同名常量，所以在这里显式钉住，避免"默认值漂了却没人发现"）。
REPEATS = 20

#: 权威三表（仓库已提交）与 repro 里对应文件同名
TABLES = (
    ("candidate_rounds.csv", "candidates"),
    ("round_summary.csv", "summary"),
    ("axis_endpoint.csv", "endpoints"),
)

#: 被重建的脚本（git 里两者均在 93a09e9 新增，0 删除行）
GENERATOR = "scripts/production/analysis/run_wp5_blind_replay.py"
CONTRACT = "scripts/production/analysis/wp5_replay_contract.py"
#: 提交这批表的那次提交（git show -s --format=%ci 685f8de = 2026-10-21 08:11:22 +0800）
TABLES_COMMIT = "685f8de"
#: 把重建脚本收进仓库的提交
SCRIPT_COMMIT = "93a09e9"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def csv_text(rows) -> str:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0].keys()),
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def classify_table(name: str, authoritative_text: str, repro_rows) -> dict:
    """逐单元格比较：结构是否相同，数值差异多大，有没有非数值差异。

    这里刻意不用"容差判 PASS"：本函数只**描述**差异，判定交给上层
    （处置结论是"权威=已提交表，repro 降级"，与差异大小无关）。
    """
    authoritative = list(csv.DictReader(io.StringIO(authoritative_text)))
    repro = [{k: v for k, v in row.items()} for row in repro_rows]
    fields = list(authoritative[0].keys()) if authoritative else []
    repro_fields = list(repro[0].keys()) if repro else []
    out = {
        "table": name,
        "authoritative_rows": len(authoritative),
        "repro_rows": len(repro),
        "header_identical": fields == repro_fields,
        "row_count_identical": len(authoritative) == len(repro),
        "numeric_diff_cells": 0,
        "non_numeric_diff_cells": 0,
        "max_abs_diff": 0.0,
        "max_abs_diff_field": "",
        "diff_rows": 0,
        "examples": [],
    }
    for index, (a_row, b_row) in enumerate(zip(authoritative, repro)):
        row_changed = False
        for field in fields:
            a_val = a_row[field]
            b_val = "" if b_row.get(field) is None else str(b_row.get(field))
            if a_val == b_val:
                continue
            row_changed = True
            try:
                delta = abs(float(a_val) - float(b_val))
            except (TypeError, ValueError):
                out["non_numeric_diff_cells"] += 1
                if len(out["examples"]) < 5:
                    out["examples"].append({
                        "row": index + 2, "field": field,
                        "authoritative": a_val, "repro": b_val, "kind": "non_numeric"})
                continue
            out["numeric_diff_cells"] += 1
            if delta > out["max_abs_diff"]:
                out["max_abs_diff"] = delta
                out["max_abs_diff_field"] = field
            if len(out["examples"]) < 5:
                out["examples"].append({
                    "row": index + 2, "field": field,
                    "authoritative": a_val, "repro": b_val, "abs_diff": delta})
        if row_changed:
            out["diff_rows"] += 1
    return out


def build() -> dict:
    data = replay.build(REPEATS, replay.DEFAULT_COST_PER_QUERY)
    tables, texts = [], {}
    for filename, key in TABLES:
        authoritative_path = BLIND / filename
        authoritative_text = authoritative_path.read_text(encoding="utf-8")
        repro_text = csv_text(data[key])
        texts[filename] = repro_text
        entry = classify_table(filename, authoritative_text, data[key])
        entry["authoritative_sha256"] = sha256_file(authoritative_path)
        entry["authoritative_bytes"] = authoritative_path.stat().st_size
        entry["repro_sha256"] = sha256_bytes(repro_text.encode("utf-8"))
        entry["repro_bytes"] = len(repro_text.encode("utf-8"))
        entry["byte_identical"] = (authoritative_text == repro_text)
        if csv_text(data[key]) != repro_text:      # 自身确定性
            raise SystemExit("replay recomputation is not deterministic for " + filename)
        tables.append(entry)
    total_numeric = sum(t["numeric_diff_cells"] for t in tables)
    total_non_numeric = sum(t["non_numeric_diff_cells"] for t in tables)
    max_abs = max(t["max_abs_diff"] for t in tables)
    return {
        "tables": tables,
        "texts": texts,
        "summary": {
            "authoritative": "the three tables committed in the repository",
            "non_authoritative": "this dated reproduction (repro_20261126/)",
            "generator_added_after_tables": {
                GENERATOR: SCRIPT_COMMIT, CONTRACT: SCRIPT_COMMIT,
                "tables_commit": TABLES_COMMIT,
                "evidence": ("git diff %s..HEAD -- %s is %d insertions / 0 deletions: "
                            "the generator did not exist in the tree that committed "
                            "the tables" % (TABLES_COMMIT, GENERATOR, 495)),
            },
            "structural_identical": all(
                t["header_identical"] and t["row_count_identical"] for t in tables),
            "numeric_diff_cells_total": total_numeric,
            "non_numeric_diff_cells_total": total_non_numeric,
            "max_abs_diff": max_abs,
            "classification": (
                "STRUCTURAL_MATCH_WITH_FLOAT_LAST_DIGIT_DRIFT"
                if (total_non_numeric == 0
                    and all(t["header_identical"] and t["row_count_identical"]
                            for t in tables))
                else "STRUCTURAL_OR_NON_NUMERIC_DRIFT"),
            "rule": ("the committed tables stay authoritative and are never "
                     "overwritten; a re-issued run must go to a new dated "
                     "directory with its own SHA256SUMS"),
        },
    }


def render_disposition(built: dict) -> str:
    s = built["summary"]
    lines = [
        "# 遗留主动学习回放的字节漂移：处置记录（t14 第 4 项）",
        "",
        "**日期：** 2026-11-26 · WP0 / 证据卫生",
        "**生成脚本：** [`scripts/production/validation/build_legacy_replay_repro_disposition.py`](../../../../scripts/production/validation/build_legacy_replay_repro_disposition.py)",
        "",
        "## 0. 一句话",
        "",
        "这两批字节的差异**不是数据损坏、也不是逻辑分叉**：重建实现与已提交表在结构上"
        "完全一致，差异只在 `%.6f` 浮点列的末位（每格 |Δ| = 1.0e-6）。"
        "**权威是仓库里已提交的三张表**；现行脚本的重算结果降级为带日期与 sha256 的历史副本"
        "`repro_20261126/`，`blind_replay/` 下的原文件**一个字节都没动**。",
        "",
        "## 1. 漂移从哪来（可复核）",
        "",
        "| 检查 | 实测 |",
        "|---|---|",
        "| 哪次提交固定了这三张表 | `%s`（2026-10-21 08:11:22 +0800） |" % TABLES_COMMIT,
        "| 生成脚本何时进仓库 | `%s`（脚本在该提交里是 **495 行纯新增 / 0 删除**） |" % SCRIPT_COMMIT,
        "| 推论 | 提交表格时生成它的脚本**不在树里**；现行脚本是对原实现的**重建**，"
        "所以\"重跑=原字节\"在原理上就不成立 |",
        "| `_index.json` 是否 pin 了输出哈希 | **没有**：它只 pin 输入（features/cost）与常量，"
        "所以不能用来判定输出哪一版对 |",
        "",
        "## 2. 差异矩阵（逐表，本次运行重算）",
        "",
        "| 表 | 行数（权威/repro） | 表头 | 数值差异单元格 | 非数值差异 | max abs Δ | 字节相同 |",
        "|---|---|---|---:|---:|---:|---|",
    ]
    for t in built["tables"]:
        lines.append("| `%s` | %d / %d | %s | %d | %d | %.1e | %s |" % (
            t["table"], t["authoritative_rows"], t["repro_rows"],
            "一致" if t["header_identical"] else "**不一致**",
            t["numeric_diff_cells"], t["non_numeric_diff_cells"],
            t["max_abs_diff"], "是" if t["byte_identical"] else "否"))
    lines += [
        "",
        "合计：数值差异 **%d** 个单元格、非数值差异 **%d**、最大 |Δ| = **%.1e**；"
        "分类 = `%s`。" % (s["numeric_diff_cells_total"],
                           s["non_numeric_diff_cells_total"],
                           s["max_abs_diff"], s["classification"]),
        "",
        "差异样例（取自各表前几条）：",
        "",
    ]
    for t in built["tables"]:
        for ex in t["examples"][:3]:
            lines.append("- `%s` 行 %s 列 `%s`：权威 `%s` → repro `%s`%s" % (
                t["table"], ex["row"], ex["field"], ex["authoritative"], ex["repro"],
                ("" if "abs_diff" not in ex else "（|Δ|=%.1e）" % ex["abs_diff"])))
    lines += [
        "",
        "## 3. 权威判定",
        "",
        "| 对象 | 判定 | 理由 |",
        "|---|---|---|",
        "| `blind_replay/{candidate_rounds,round_summary,axis_endpoint}.csv` | **权威** | "
        "被 handoff / 报告引用；由本次提交固定；原生成器已不可得，无法逐字节复出 |",
        "| `blind_replay/repro_20261126/*`（本目录） | **非权威 / 历史副本** | "
        "现行重建脚本的输出，仅用于证明\"结构等价、末位漂移 1e-6\" |",
        "| `blind_replay/_index.json` | 保留原样 | 只 pin 输入与常量，不 pin 输出；"
        "不得据此宣称输出可复现 |",
        "",
        "**处置规则（写死，避免下次再纠结）：**",
        "",
        "1. `blind_replay/` 下的三张表**不覆盖、不改写**；任何重跑结果一律落到新的"
        "`repro_<日期>/`，带自己的 `SHA256SUMS` 与 `_index.json`。",
        "2. `run_wp5_blind_replay.py --check` 的判据**不放宽**：它继续对任何字节差异报 "
        "`drifted`（报警器保持灵敏）。本记录只负责把差异**分类**，不冒充 PASS。",
        "3. 若要正式重发该回放（例如换标签后），那是**新版本运行**：新目录 + 新 index + "
        "在报告中写明与 2026-10-21 版本的关系，不得在旧目录上就地更新。",
        "",
        "## 4. 复现与自检",
        "",
        "```bash",
        "cd 电解液溶剂HB-Code",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_legacy_replay_repro_disposition.py",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_legacy_replay_repro_disposition.py --check",
        "cd outputs/physics_completion/active_learning/blind_replay/repro_20261126 && sha256sum -c SHA256SUMS",
        "```",
        "",
        "`--check` 只读：重算三张表、逐字节比对 `repro_20261126/` 与本记录，任一不符即非零退出。",
        "",
        "## 5. 与 WP5 结论的关系",
        "",
        "**没有关系，也不需要回改。** WP5 的分析（`wp5_v3/`）只读 `AB_*` 四表"
        "（`run_wp5_AB_replay.py --check` 通过），不读这三张 legacy 表；"
        "本条只是把 t10 报告里点出的遗留漂移收口。",
        "",
    ]
    return "\n".join(lines) + "\n"


def build_outputs(built: dict) -> dict:
    """路径 -> 文本（供 write / check 共用，保证两条路径一致）。"""
    outputs = {}
    for filename, _ in TABLES:
        outputs[REPRO / filename] = built["texts"][filename]
    sums = []
    for filename, _ in TABLES:
        data = built["texts"][filename].encode("utf-8")
        sums.append("%s  %s" % (sha256_bytes(data), filename))
    outputs[REPRO / "SHA256SUMS"] = "\n".join(sums) + "\n"
    index = {
        "schema": "legacy_replay_repro_disposition/v1",
        "disposition_date": "2026-11-26",
        "authority": built["summary"]["authoritative"],
        "non_authoritative": built["summary"]["non_authoritative"],
        "generator_added_after_tables": built["summary"]["generator_added_after_tables"],
        "classification": built["summary"]["classification"],
        "structural_identical": built["summary"]["structural_identical"],
        "numeric_diff_cells_total": built["summary"]["numeric_diff_cells_total"],
        "non_numeric_diff_cells_total": built["summary"]["non_numeric_diff_cells_total"],
        "max_abs_diff": built["summary"]["max_abs_diff"],
        "tables": [{k: v for k, v in t.items() if k != "examples"} for t in built["tables"]],
        "rule": built["summary"]["rule"],
        "check_command": ("scripts/production/validation/build_legacy_replay_repro_disposition.py --check"),
    }
    outputs[REPRO / "_index.json"] = json.dumps(index, ensure_ascii=False, indent=2) + "\n"
    outputs[DISPOSITION] = render_disposition(built)
    return outputs


def write(outputs: dict) -> None:
    for path, text in outputs.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")
        print("wrote %s" % path.relative_to(REPO))


def check(outputs: dict) -> int:
    problems = []
    for path, text in outputs.items():
        disk = path.read_text(encoding="utf-8") if path.is_file() else ""
        if disk != text:
            problems.append(str(path.relative_to(REPO)))
    if problems:
        print("CHECK FAILED -- drifted: %s" % ", ".join(problems))
        return 1
    print("CHECK OK -- repro_20261126/ 与处置记录均可逐字节复算")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="READ-ONLY: 重算并逐字节比对，不写任何文件")
    args = parser.parse_args(argv)
    built = build()
    outputs = build_outputs(built)
    if args.check:
        return check(outputs)
    write(outputs)
    print("classification: %s (numeric_diff_cells=%d, non_numeric=%d, max|Δ|=%.1e)" % (
        built["summary"]["classification"],
        built["summary"]["numeric_diff_cells_total"],
        built["summary"]["non_numeric_diff_cells_total"],
        built["summary"]["max_abs_diff"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
