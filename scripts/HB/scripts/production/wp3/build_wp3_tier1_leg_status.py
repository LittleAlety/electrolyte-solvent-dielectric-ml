# -*- coding: utf-8 -*-
"""WP3 Tier 1 的 8 腿最终可用性清单（Lead 2026-11-30 裁决的落账）。

依据（全部来自已入库的 QC 产物，不重新计算）：
* ``wp3_pilot_qc_v1.json``：wave A 的 4 条腿（4624847）
* ``wp3_anion_retry_qc_v1.json``：DMC/DME 阴离子重跑（4662751）
* ``wp3_anion_diag_a_qc_v1.json``：A 档诊断（4666761，频率证据）
* ``wp3_anion_saddle_c_qc_v1.json``：C 档 attempt 1（4667848，SADDLE_PERSISTS）
* ``wp3_pilot_v1/pilot_manifest.json``：8 腿定义（wave A 4 + wave B 4）

Lead 裁决要点：
* DME SMD M− = 「该条件下无稳定极小点」，停止重试（不跑 attempt 2、不改起点、不换溶剂模型）；
* 该腿从决策统计中**排除**，成本模型里**单独标记**；
* DMC SMD M− 与两条气相腿 = ``CONVERGED_HURRAY_STRICT_TABLE_UNMET``，可用但带 ``strict_table_unmet``；
* Tier 1 可以释放。

状态机（本清单）：
* ``USABLE_MARKED``：有 QC 证据且通过/带标记通过；
* ``UNUSABLE``：物理判定不可用（鞍点）；
* ``NOT_RUN``：从未提交（无 job.out），不能算「可用」。
"""

from __future__ import annotations

import argparse
import json
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
OUT = REPO / "outputs" / "physics_completion" / "production"

MANIFEST = OUT / "wp3_pilot_v1" / "pilot_manifest.json"
PILOT_QC = OUT / "wp3_pilot_qc_v1.json"
RETRY_QC = OUT / "wp3_anion_retry_qc_v1.json"
DIAG_QC = OUT / "wp3_anion_diag_a_qc_v1.json"
SADDLE_QC = OUT / "wp3_anion_saddle_c_qc_v1.json"
WAVE_B_QC = OUT / "wp3_wave_b_qc_v1.json"


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def build() -> dict:
    manifest = load(MANIFEST)
    legs = manifest["legs"]
    pilot = {leg["leg"]: leg for leg in load(PILOT_QC)["legs"]}
    retry = {leg["leg"]: leg for leg in load(RETRY_QC)["legs"]}
    diag = {leg["leg"]: leg for leg in load(DIAG_QC)["legs"]}
    saddle = load(SADDLE_QC)
    wave_b = {leg["leg"]: leg for leg in load(WAVE_B_QC)["legs"]}

    rows = []
    for leg in legs:
        leg_id = leg["leg_id"]
        row = OrderedDict([
            ("leg_id", leg_id), ("wave", leg["wave"]), ("molecule", leg["name"]),
            ("state", leg["state"]), ("medium", leg["medium"]),
            ("expected_core_hours", leg["expected_core_hours"]),
        ])
        if leg_id == "DMC_smd_M_minus_opt_freq":
            d = diag["DMC_smd_M_minus_diagA"]
            row["status"] = "USABLE_MARKED"
            row["evidence"] = "4662751_1 几何（HURRAY 4/5，ΔE 2.796e-7）+ 4666761_1 频率（36=3N、0 虚频、Gibbs）"
            row["strict_table_unmet"] = d["strict_table_unmet"]
            row["imaginary_modes"] = 0
        elif leg_id == "DME_smd_M_minus_opt_freq":
            row["status"] = "UNUSABLE"
            row["evidence"] = "4662751_2 + 4666761_2 + 4667848（虚频 −41.02→−43.12→−42.78，位移后结构回弹 max 0.030 Å）"
            row["exclusion_reason"] = "SADDLE_PERSISTS：SMD(acetonitrile) 下该构象空间无稳定极小点；不再重试"
        elif leg_id in wave_b:
            w = wave_b[leg_id]
            row["status"] = "USABLE_SP"
            row["evidence"] = "4704463_%s；SCF %s 圈；E=%.10f；垂直 %s=%+.2f eV%s" % (
                w["job_id"].split("_")[-1], w["scf_cycles"], w["final_energy_eh"], w["kind"],
                w["vertical_eV"], "（unbound_anion）" if w["flag"] else "")
            if leg_id == "DME_gas_M_minus_sp_at_gasM":
                row["exclusion_reason"] = "数值可用，但 DME 溶液侧 EA 随 SMD M− 无定义；决策统计需排除"
        elif leg_id in pilot:
            q = pilot[leg_id]
            row["status"] = "USABLE_MARKED" if q["verdict"] == "CONVERGED_HURRAY_STRICT_TABLE_UNMET" else q["verdict"]
            row["evidence"] = "4624847_%s；%s" % (q["job_id"].split("_")[-1], q["verdict"])
            row["strict_table_unmet"] = q["strict_table_unmet"]
            row["imaginary_modes"] = q["imaginary_modes"]
        else:
            row["status"] = "NOT_RUN"
            row["evidence"] = "无 job.out（wave B 从未提交，目录为空）"
            row["exclusion_reason"] = None
        rows.append(row)

    counts = OrderedDict()
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1

    payload = OrderedDict([
        ("schema", "wp3.tier1_leg_status/v1"),
        ("authority", "Lead 2026-11-30：DME SMD M− 判「该条件下无稳定极小点」并停止重试；Tier 1 可释放；"
                      "排除腿从决策统计剔除、成本模型单独标记"),
        ("tier1_scope", "pilot 8 腿 = 2 分子 × {气相 M Opt+AnFreq, SMD M− Opt+AnFreq, 气相 M+ 单点, 气相 M− 单点}"),
        ("legs", rows),
        ("summary", OrderedDict([
            ("n_legs", len(rows)),
            ("state_counts", dict(sorted(counts.items()))),
            ("usable", [r["leg_id"] for r in rows if r["status"] == "USABLE_MARKED"]),
            ("unusable", [r["leg_id"] for r in rows if r["status"] == "UNUSABLE"]),
            ("not_run", [r["leg_id"] for r in rows if r["status"] == "NOT_RUN"]),
        ])),
        ("decision_stats_exclusion", ["DME_smd_M_minus_opt_freq"]),
        ("cost_model_marking", OrderedDict([
            ("excluded_legs", ["DME_smd_M_minus_opt_freq"]),
            ("note", "该腿 5.840 core-h（C 档）+ 前序失败尝试只进失败账；不计入模型代价"),
            ("certified_core_hours", 3.642),
            ("non_certifying_core_hours", 35.715),
        ])),
        ("caveats", [
            "wave B 的 4 条单点腿已补跑并 QC（4704463，4/4 USABLE_SP，实测 1.057 core-h）；"
            "SP 腿没有几何/频率判据，QC=正常终止+SCF 收敛+自旋合理。",
            "DME_gas_M_minus_sp_at_gasM 数值可用，但 DME 溶液侧 EA 已无定义；决策统计应把它与 DME SMD M− 一起排除。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines = ["# WP3 Tier 1 八腿可用性清单（Lead 2026-11-30 裁决）", ""]
    add = lines.append
    add("- 清单口径：%s" % payload["tier1_scope"])
    add("- 状态合计：%s" % payload["summary"]["state_counts"])
    add("- Tier 1 释放：可（排除 DME SMD M− 后）")
    add("")
    add("| # | 腿 | 分子/态/介质 | 模型核时 | 状态 | 证据 | 排除/备注 |")
    add("| --- | --- | --- | --- | --- | --- | --- |")
    for i, row in enumerate(payload["legs"], start=1):
        add("| %d | %s | %s/%s/%s | %.3f | **%s** | %s | %s |" % (
            i, row["leg_id"], row["molecule"], row["state"], row["medium"],
            row["expected_core_hours"], row["status"], row["evidence"],
            row.get("exclusion_reason") or "-"))
    add("")
    add("## 决策统计排除")
    add("")
    for leg in payload["decision_stats_exclusion"]:
        add("- `%s`" % leg)
    add("")
    add("## 成本模型标记")
    add("")
    cm = payload["cost_model_marking"]
    add("- 排除腿：%s" % ", ".join("`%s`" % x for x in cm["excluded_legs"]))
    add("- 已认证核时：%.3f core-h（仅通过门的腿）" % cm["certified_core_hours"])
    add("- 非认证核时：%.3f core-h" % cm["non_certifying_core_hours"])
    add("- %s" % cm["note"])
    add("")
    add("## 注意")
    add("")
    for caveat in payload["caveats"]:
        add("- %s" % caveat)
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    payload = build()
    markdown = render_markdown(payload)
    json_text = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    json_path = OUT / "wp3_tier1_leg_status_v1.json"
    md_path = OUT / "wp3_tier1_leg_status_v1.md"
    if args.check:
        problems = []
        for path, expected in ((json_path, json_text), (md_path, markdown)):
            if not path.is_file():
                problems.append("%s missing" % path.name)
            elif path.read_text(encoding="utf-8").replace("\r\n", "\n") != expected:
                problems.append("%s differs" % path.name)
        for problem in problems:
            print("CHECK FAIL:", problem)
        if not problems:
            print("CHECK OK - tier 1 leg status artefacts reproduce byte-identically")
        return 1 if problems else 0
    OUT.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json_text, encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print(json.dumps(payload["summary"]["state_counts"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
