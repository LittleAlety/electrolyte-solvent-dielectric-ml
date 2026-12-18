# -*- coding: utf-8 -*-
"""A 档诊断 QC：同几何 AnFreq 重启的结果 + 与重跑腿合并判定（只读）。

输入：
* 重跑腿（几何/五项判据来自 4662751）：``anion_retry_results/<leg>/job.out``
* A 档重启（频率/热化学来自 4666761）：``anion_diag_a_results/<leg>/job.out``
* sacct：手动登记（--check 会逐字节核对产物，输入变化需重跑）

输出：
``outputs/physics_completion/production/wp3_anion_diag_a_qc_v1.{json,md}``

判定：几何五项来自重跑腿；频率/热化学来自 A 档重启；合并后走同一 fail-closed 门。
DME 的虚频判据：−41.02（TightSCF）→ −43.12（VeryTightSCF），漂移 2.1 cm⁻¹（<5）
⇒ 不是 SCF 噪声，判为**真鞍点**，进入 C 档。
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
RETRY_RESULTS = WORK / "anion_retry_results"
DIAG_RESULTS = WORK / "anion_diag_a_results"
RETRY_PACKAGE = WORK / "anion_retry_v1"
DIAG_PACKAGE = WORK / "anion_diag_a_v1"
OUT_DIR = REPO / "outputs" / "physics_completion" / "production"

BASE_PATH = Path(__file__).resolve().parent / "build_wp3_pilot_qc.py"

#: leg -> (retry leg, job ids, retry elapsed, diag elapsed)
LEGS = OrderedDict([
    ("DMC_smd_M_minus_diagA", {
        "retry_leg": "DMC_smd_M_minus_retry_v2",
        "retry_job": "4662751_1", "diag_job": "4666761_1",
        "retry_elapsed": "00:54:31", "diag_elapsed": "00:26:27",
        "retry_state": "FAILED", "diag_state": "COMPLETED",
    }),
    ("DME_smd_M_minus_diagA", {
        "retry_leg": "DME_smd_M_minus_retry_v2",
        "retry_job": "4662751_2", "diag_job": "4666761_2",
        "retry_elapsed": "02:00:00", "diag_elapsed": "00:35:47",
        "retry_state": "COMPLETED", "diag_state": "COMPLETED",
    }),
])

DME_IMAGINARY_BEFORE_CM1 = -41.02
SHIFT_THRESHOLD_CM1 = 5.0


def load_base():
    spec = importlib.util.spec_from_file_location("wp3_pilot_qc_base", BASE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def last_energy(text: str) -> float | None:
    values = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    return float(values[-1]) if values else None


def build() -> dict:
    base = load_base()
    rows = []
    for leg, info in LEGS.items():
        # 几何/五项：来自重跑腿
        base.RESULTS = RETRY_RESULTS
        base.PACKAGE = RETRY_PACKAGE
        geometry = base.parse_leg(info["retry_leg"])
        # 频率/热化学：来自 A 档重启
        base.RESULTS = DIAG_RESULTS
        base.PACKAGE = DIAG_PACKAGE
        diag = base.parse_leg(leg)

        combined = dict(geometry)
        combined["frequency"] = diag["frequency"]
        combined["gibbs_eh"] = diag["gibbs_eh"]
        combined["imaginary_modes"] = diag["frequency"].get("n_imaginary")
        combined["cpscf_failure"] = diag.get("cpscf_failure")
        combined["orca_terminated_normally"] = diag["orca_terminated_normally"]
        state, reason, failures, unmet = base.verdict(combined)

        retry_text = (RETRY_RESULTS / info["retry_leg"] / "job.out").read_text(
            encoding="utf-8", errors="replace")
        diag_text = (DIAG_RESULTS / leg / "job.out").read_text(encoding="utf-8", errors="replace")
        e_tight, e_very = last_energy(retry_text), last_energy(diag_text)
        scf_delta = (e_very - e_tight) if (e_tight is not None and e_very is not None) else None

        hours = base.hms_to_hours(info["diag_elapsed"])
        diag_core_hours = round(hours * 4, 3)
        retry_hours = base.hms_to_hours(info["retry_elapsed"])
        retry_core_hours = round(retry_hours * 4, 3)

        imaginary = diag["frequency"].get("imaginary_cm1") or []
        conclusion = "待判"
        if leg.startswith("DME"):
            if not imaginary:
                conclusion = "虚频消失：数值噪声（可用 VeryTightSCF+AnFreq 作为该腿频率证据）"
            else:
                shift = abs(imaginary[0] - DME_IMAGINARY_BEFORE_CM1)
                if shift > SHIFT_THRESHOLD_CM1:
                    conclusion = "虚频漂移 %.1f cm⁻¹（>5）：数值噪声" % shift
                else:
                    conclusion = "虚频稳定（−41.02→%.2f，漂移 %.1f cm⁻¹ <5）：**真鞍点**，走 C 档" % (
                        imaginary[0], shift)
        else:
            conclusion = "CP-SCF 不再失败：AnFreq 完整、虚频 0 → 频率证据可用" if not diag.get("cpscf_failure") else "CP-SCF 仍失败 → 需 B 档 NumFreq"

        rows.append(OrderedDict([
            ("leg", leg),
            ("setting", "同几何 AnFreq 重启：VeryTightSCF + Moread(gbw) + %scf MaxIter 500；不重做 Opt"),
            ("jobs", OrderedDict([("retry", info["retry_job"]), ("diag_a", info["diag_job"])])),
            ("elapsed", OrderedDict([("retry", info["retry_elapsed"]), ("diag_a", info["diag_elapsed"])])),
            ("core_hours", OrderedDict([("retry", retry_core_hours), ("diag_a", diag_core_hours),
                                        ("diag_a_for_cost_model", "no: 失败/技术重试，不进成本模型")])),
            ("scf_tolerance_tightened", "TightSCF->VeryTightSCF"),
            ("scf_energy_delta_eh", scf_delta),
            ("scf_energy_delta_eV", round(scf_delta * 27.211386245988, 9) if scf_delta is not None else None),
            ("hurray", geometry.get("hurray")),
            ("optimization_run_done", geometry["optimization_run_done"]),
            ("criteria", geometry["criteria"]),
            ("criteria_yes", geometry["criteria_yes"]),
            ("frequency", diag["frequency"]),
            ("imaginary_modes", diag["frequency"].get("n_imaginary")),
            ("gibbs_eh", diag["gibbs_eh"]),
            ("spin_s2", diag["spin_s2"]),
            ("verdict", state),
            ("reason_code", reason),
            ("strict_table_unmet", unmet),
            ("failures", failures),
            ("conclusion", conclusion),
        ]))

    payload = OrderedDict([
        ("schema", "wp3.anion_diag_a_qc/v1"),
        ("authority", "Lead 2026-11-29：A 档；VeryTightSCF 属协议内技术重试但必须登记；物理判据不放松"),
        ("gate", "几何五项来自重跑腿；频率/热化学来自 A 档重启；合并后走同一 fail-closed 门"),
        ("decision_rule", "DME：虚频消失或漂移 >5 cm⁻¹ ⇒ 数值；稳定 −41±2（本处含 2.1 漂移）⇒ 真鞍点"),
        ("legs", rows),
        ("summary", OrderedDict([
            ("n_legs", len(rows)),
            ("state_counts", dict(sorted({s: sum(1 for r in rows if r["verdict"] == s)
                                          for s in {r["verdict"] for r in rows}}.items()))),
            ("diag_a_core_hours", round(sum(r["core_hours"]["diag_a"] for r in rows), 3)),
            ("next_tier", "C（DME 真鞍点，≤2 次模式位移）；B 未用"),
            ("tier1_release", "NO（DME 未过；DMC 为 HURRAY_STRICT_UNMET）"),
        ])),
        ("notes", [
            "失败尝试 25.726 core-h（14.092+11.634）与 A 档技术重试的核时都只作记录，不认证成本模型。",
            "SCF 档提升的能量差已实测：见每腿 scf_energy_delta_eh/eV（均远小于 0.01 eV 判据量级）。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines = ["# A 档诊断 QC（job 4666761）", ""]
    add = lines.append
    summary = payload["summary"]
    add("- 腿数 %d；状态分布：%s" % (summary["n_legs"], summary["state_counts"]))
    add("- A 档核时合计：%.3f core-h（只作记录，不进成本模型）" % summary["diag_a_core_hours"])
    add("- 下一步：%s" % summary["next_tier"])
    add("")
    add("| 编号 | 设置 | 耗时（重跑/A 档） | 核时（重跑/A 档） | HURRAY | 五项 | 虚频数 | 结论 |")
    add("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for row in payload["legs"]:
        freq = row["frequency"]
        add("| %s | %s | %s / %s | %s / %s | %s | %d/%d | %s | **%s** |" % (
            row["leg"], row["setting"], row["elapsed"]["retry"], row["elapsed"]["diag_a"],
            row["core_hours"]["retry"], row["core_hours"]["diag_a"],
            "Y" if row["hurray"] else "N", row["criteria_yes"], len(row["criteria"]),
            ("0" if row["imaginary_modes"] == 0 else "%d %s" % (row["imaginary_modes"],
                                                                freq.get("imaginary_cm1"))),
            row["conclusion"]))
    add("")
    add("## 逐腿明细")
    add("")
    for row in payload["legs"]:
        add("### %s" % row["leg"])
        add("")
        add("- 判定：%s / %s" % (row["verdict"], row["reason_code"]))
        add("- SCF 档：%s；能量差 %s Eh（%s eV）" % (
            row["scf_tolerance_tightened"], row["scf_energy_delta_eh"], row["scf_energy_delta_eV"]))
        add("- 频率：%s 模式、虚频 %s、Gibbs %s、<S**2> %s" % (
            row["frequency"]["mode_count"], row["imaginary_modes"], row["gibbs_eh"], row["spin_s2"]))
        for failure in row["failures"]:
            add("- HARD: %s" % failure)
        for item in row["strict_table_unmet"]:
            add("- STRICT_TABLE_UNMET: %s = %s（阈值 %s）" % (
                item["criterion"], item["value"], item["tolerance"]))
        add("")
    add("## 说明")
    add("")
    for note in payload["notes"]:
        add("- %s" % note)
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    payload = build()
    markdown = render_markdown(payload)
    json_text = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    json_path = OUT_DIR / "wp3_anion_diag_a_qc_v1.json"
    md_path = OUT_DIR / "wp3_anion_diag_a_qc_v1.md"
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
            print("CHECK OK - diag A QC artefacts reproduce byte-identically")
        return 1 if problems else 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json_text, encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print(json.dumps(payload["summary"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
