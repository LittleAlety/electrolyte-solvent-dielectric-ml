# -*- coding: utf-8 -*-
"""t18 B/C 段：SN 四位置裁决落地 + C04 正式口径入档（**纯追加，不碰任何冻结表**）。

## 边界

t18 分三段。A 段（C17 端到端迁移：改 `build_physics_completion_batch.py` 的硬编码格 +
规范重生成 3 张冻结表）是**改生产表 + 改生成器**，必须 `--check` 与 pytest 同时全绿才允许提交，
所以单独做。本脚本只做 **B/C 两段**，特征：

- **不写任何冻结表**：所有裁决都是版本化记录 + 矩阵的 v2 派生；
- **append-only**：SN|M 的接受裁决不改旧表的 accepted 字符串，而是"旧表 + 裁决记录"共同构成结论；
- **降级可回溯**：三个 `sampling_limited` 位置的 accepted→limited 记录 old/new/reason/生效范围；
- 前后对冻结表 sha256 做相等断言，证明"只写账本"。

## B) SN 四位置（Lead 决定）

| 位置 | 旧 | 新 | 依据 |
|---|---|---|---|
| `SN|M` | accepted | **accepted 确认**（append-only 裁决） | 7 项清单 6/7 PASS，唯一缺口是"从未做过 per-position 裁决"；零计算 |
| `SN|M_plus` | accepted | **limited** | `sampling_limited` 却标 accepted，违反冻结规则；不补采样 |
| `SN|LiM_plus` | accepted | **limited** | 同上 |
| `SN|LiM_2plus` | accepted | **limited** | 同上 |

落账后矩阵 confirmed 从 **0 → 1**；措辞保留"0/24 = 当前可确认数量，不是全部失败"。

## C) C04 正式口径

三位置 = QC 失败的单成员点估计、**不作系综**；现有起始材料无法闭合（几何重复 0.035–0.120 Å），
闭合需**不同起始池**（新计算）。权威分工：验收问题→冻结表；池深问题→A5；能否升级→owner。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp0d2_change_control.py
"""
import csv
import hashlib
import json
import os
import sys
from collections import Counter, OrderedDict
from datetime import datetime, timezone

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
OUT = os.path.join(REPO, "outputs/physics_completion_v2/wp0d_hold_adjudication")
MATRIX = os.path.join(OUT, "extension_label_matrix_24.csv")
CHECKLIST = os.path.join(OUT, "extension_label_evidence_check.csv")
C04 = os.path.join(OUT, "c04_reconciliation_v1.json")

#: 需要证明"未被改写"的冻结表
FROZEN = [
    "outputs/physics_completion/ensembles/production_ensemble_labels.csv",
    "outputs/physics_completion/ensembles/production_ensemble_labels_extension_v1.csv",
    "outputs/physics_completion/free_states/production_ledger.csv",
    "outputs/physics_completion/free_states/production_qc.csv",
    "outputs/physics_completion/state_identity/state_identity_qc.csv",
]

SN_ACCEPT = "SN|M"
SN_DOWNGRADE = ["SN|M_plus", "SN|LiM_plus", "SN|LiM_2plus"]


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    before = {rel: sha256_file(os.path.join(REPO, rel.replace("/", os.sep))) for rel in FROZEN}
    problems = []

    matrix = read_csv(MATRIX)
    checklist = read_csv(CHECKLIST)
    if len(matrix) != 24:
        problems.append("MATRIX_ROWS=%d" % len(matrix))

    # 逐位置证据摘要（来自 7 项清单）
    by_pos = {}
    for row in checklist:
        by_pos.setdefault(row["position_id"], {})[row["evidence_item"]] = row["status"]

    adjudications = []
    by_id = {r["position_id"]: r for r in matrix}
    if SN_ACCEPT not in by_id:
        problems.append("SN_M_ROW_MISSING")
    for pos in [SN_ACCEPT] + SN_DOWNGRADE:
        row = by_id.get(pos, {})
        items = by_pos.get(pos, {})
        failing = [k for k, v in items.items() if v != "PASS"]
        if pos == SN_ACCEPT:
            decision, new_tier, basis = "CONFIRMED_ACCEPTED", "accepted", (
                "append-only 裁决：6/7 技术项 PASS（候选清单/去重 0.9058 Å≥0.35/Opt 三态 PASS/"
                "Σw=1 且 G_ens 复算差 −4e−06/来源与协议一致/sampling=complete），"
                "唯一缺口是此前从未做过 per-position 裁决，本轮补做；零新增计算")
            if failing != ["consistent_acceptance_flow"]:
                problems.append("SN_M_FAILING_ITEMS_UNEXPECTED: %s" % failing)
        else:
            decision, new_tier, basis = "DOWNGRADED_TO_LIMITED", "limited", (
                "`sampling_status=sampling_limited` 却 `acceptance_status=accepted`，违反冻结裁定"
                "「sampling_limited ⇒ limited」；不补采样（配额已占，且该判断不改变任何科学结论）")
            if "frozen_acceptance_rule" not in failing:
                problems.append("SN_DOWNGRADE_MISSING_RULE_VIOLATION: " + pos)
        adjudications.append(OrderedDict([
            ("position_id", pos), ("molecule", row.get("molecule", "")),
            ("state", row.get("state", "")),
            ("old_acceptance", row.get("label_table_acceptance", "")),
            ("old_sampling", row.get("label_table_sampling", "")),
            ("new_acceptance", new_tier),
            ("decision", decision),
            ("basis", basis),
            ("failing_items_before", ";".join(failing) if failing else ""),
            ("zero_new_compute", True),
            ("scope", "本位置验收档位；不改任何已完成计算的能量/权重/几何"),
            ("frozen_table_rewritten", False),
            ("authority", "Lead 2026-11-26 决定（t18 B 段）"),
        ]))
    ids = [a["position_id"] for a in adjudications]
    if len(set(ids)) != 4:
        problems.append("ADJUDICATION_DUPLICATE")

    with open(os.path.join(OUT, "sn_adjudication_v1.csv"), "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(adjudications[0].keys()))
        writer.writeheader()
        writer.writerows(adjudications)

    # 矩阵 v2：应用裁决
    v2 = []
    for row in matrix:
        entry = OrderedDict(row)
        pos = row["position_id"]
        if pos == SN_ACCEPT:
            entry["verdict"], entry["ensemble_claim"] = "CONFIRMED_ACCEPTED", "CONFIRMED_ACCEPTED"
            entry["failing_items"] = ""
            entry["adjudication"] = "append_only_confirmed"
        elif pos in SN_DOWNGRADE:
            entry["verdict"] = "NOT_ACCEPTED_LIMITED"
            entry["ensemble_claim"] = "DOWNGRADED_TO_LIMITED"
            entry["failing_items"] = "frozen_acceptance_rule;consistent_acceptance_flow"
            entry["adjudication"] = "downgraded_to_limited"
        else:
            entry["adjudication"] = "none"
        v2.append(entry)
    with open(os.path.join(OUT, "extension_label_matrix_24_v2.csv"), "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(v2[0].keys()))
        writer.writeheader()
        writer.writerows(v2)

    counts = Counter(r["verdict"] for r in v2)
    confirmed = [r["position_id"] for r in v2 if r["verdict"] == "CONFIRMED_ACCEPTED"]
    if confirmed != [SN_ACCEPT]:
        problems.append("CONFIRMED_UNEXPECTED: %s" % confirmed)

    # C) C04 正式口径
    c04 = json.load(open(C04, encoding="utf-8"))
    wording = OrderedDict([
        ("schema", "wp0d_c04_official_wording/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("status", "OFFICIAL"),
        ("authority", "Lead 2026-11-26 决定（t18 C 段）：保守读法作为正式口径"),
        ("positions", [p["position"] for p in c04["positions"]]),
        ("official_reading",
         "三个位置（C01|M_plus、C01|LiM_2plus、C04|LiM_2plus）一律视为 **QC 筛选失败后的单成员点估计**，"
         "**不作为系综**使用，也不计入 accepted。"),
        ("why", "冻结表档位 = limited/limited/provisional（均非 accepted）；A5/FINAL_VERDICT 证据类 = "
                "E_single_screened_QC_failed（3–5 候选仅留 1，2–4 个 QC 未解，2 次救援预算耗尽）。"
                "两者回答不同问题，不矛盾。"),
        ("why_no_new_budget",
         "FINAL_VERDICT 已证明继续候选是同一起始物料的几何重复（0.0351–0.0483 / 0.0432–0.0773 / "
         "0.1199 Å）⇒ 同一盆地继续采样不能新增成员。闭合需**不同起始池**，属新计算。"),
        ("authority_split", OrderedDict([
            ("acceptance_question", "冻结标签表（production_ensemble_labels.csv）"),
            ("pool_depth_question", "A5_EVIDENCE.csv / FINAL_VERDICT.json"),
            ("upgrade_question", "owner（OD-4 / OD-7）"),
        ])),
        ("must_not_say", [
            "不得写成 accepted / 已完成系综",
            "不得把 limited/provisional 读成失败（失败的是筛选，不是分子的可计算性）",
            "不得在未换起始池的情况下再申请同一位置的救援预算",
        ]),
        ("frozen_tables_modified", False),
    ])
    with open(os.path.join(OUT, "c04_official_wording_v1.json"), "w", encoding="utf-8") as fh:
        json.dump(wording, fh, ensure_ascii=False, indent=2)

    # 冻结表未被改写（前后 sha256 相等）
    after = {rel: sha256_file(os.path.join(REPO, rel.replace("/", os.sep))) for rel in FROZEN}
    if before != after:
        problems.append("FROZEN_TABLE_CHANGED: %s" % [k for k in before if before[k] != after[k]])

    summary = OrderedDict([
        ("schema", "wp0d2_change_control/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("segment", "B + C（A 段 = C17 端到端迁移，需 --check + pytest 同绿，另行提交）"),
        ("sn_adjudications", len(adjudications)),
        ("matrix_v2_verdicts", dict(counts)),
        ("confirmed_positions", confirmed),
        ("confirmed_changed_from", 0),
        ("confirmed_changed_to", len(confirmed)),
        ("wording_kept",
         "0/24 是「当前可确认的数量」，不是「24 个全部失败」；本文件不改变该措辞"),
        ("frozen_tables_sha256_before", before),
        ("frozen_tables_sha256_after", after),
        ("invariant_failures", problems),
        ("verdict_ok", "PASS" if not problems else "FAIL"),
    ])
    with open(os.path.join(OUT, "wp0d2_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)

    print("SN adjudications:", len(adjudications))
    for a in adjudications:
        print("  %-14s %s -> %s (%s)" % (a["position_id"], a["old_acceptance"],
                                         a["new_acceptance"], a["decision"]))
    print("matrix v2:", dict(counts), "| confirmed:", confirmed)
    print("frozen tables unchanged:", before == after)
    print("invariants:", problems if problems else "(none)")
    print("wrote:", OUT)
    return 0 if not problems else 4


if __name__ == "__main__":
    raise SystemExit(main())
