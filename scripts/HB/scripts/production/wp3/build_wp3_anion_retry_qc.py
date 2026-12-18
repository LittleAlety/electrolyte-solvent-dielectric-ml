# -*- coding: utf-8 -*-
"""SMD 阴离子重跑（job 4662751）的 QC：同一 fail-closed 门 + 实际循环数/CP-SCF 判定。

评审口径（Lead 2026-11-28）：重跑只针对 DMC/DME 两条 SMD M− 腿，MaxIter 800、SMD 中性起点、
4 核、判据不放松；跑完要报「MaxIter 实际用了多少圈 / 梯度 / MAX step / 是否出 AnFreq」。
成本按实测记，失败尝试（7.2/6.9 core-h）不得用于认证模型。

本脚本复用 ``build_wp3_pilot_qc`` 的解析与判定（同一实现，不复制解析器），只替换输入目录与
腿清单；产物 ``outputs/physics_completion/production/wp3_anion_retry_qc_v1.{json,md}``。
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
RESULTS = WORK / "anion_retry_results"
PACKAGE = WORK / "anion_retry_v1"
OUT_DIR = REPO / "outputs" / "physics_completion" / "production"

BASE_PATH = Path(__file__).resolve().parent / "build_wp3_pilot_qc.py"

#: leg -> (job id, model core-hours anchor)。retry 的成本只作记录，不用于认证模型。
LEGS = OrderedDict([
    ("DMC_smd_M_minus_retry_v2", {"job_id": "4662751_1", "model": 10.580}),
    ("DME_smd_M_minus_retry_v2", {"job_id": "4662751_2", "model": 10.580}),
])

#: sacct 实测（只读取回后记录；Elapsed 与 AllocCPUS=4）
SACCT = {
    "4662751_1": {"state": "FAILED", "elapsed": "00:54:31", "cpus": 4},
    "4662751_2": {"state": "COMPLETED", "elapsed": "02:00:00", "cpus": 4},
}


def load_base():
    spec = importlib.util.spec_from_file_location("wp3_pilot_qc_base", BASE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    module.RESULTS = RESULTS
    module.PACKAGE = PACKAGE
    return module


def cycle_count(text: str) -> int:
    return len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE", text))


def build() -> dict:
    base = load_base()
    legs = []
    for leg, info in LEGS.items():
        record = base.parse_leg(leg)
        text = (RESULTS / leg / "job.out").read_text(encoding="utf-8", errors="replace")
        state, reason, failures, unmet = base.verdict(record)
        sacct = SACCT.get(info["job_id"], {})
        measured = None
        if sacct:
            hours = base.hms_to_hours(sacct["elapsed"])
            measured = round(hours * sacct["cpus"], 3)
        legs.append(OrderedDict([
            ("leg", leg),
            ("job_id", info["job_id"]),
            ("slurm_state", sacct.get("state")),
            ("elapsed", sacct.get("elapsed")),
            ("alloc_cpus", sacct.get("cpus")),
            ("measured_core_hours", measured),
            ("model_core_hours", info["model"]),
            ("cost_note", "retry 实测只作记录；7.2/6.9 的失败尝试不用于认证模型"),
            ("cycles_used", cycle_count(text)),
            ("maxiter_setting", 800),
            ("verdict", state),
            ("reason_code", reason),
            ("strict_table_unmet", unmet),
            ("failures", failures),
            ("criteria", record["criteria"]),
            ("frequency", record["frequency"]),
            ("imaginary_modes", record["frequency"].get("n_imaginary")),
            ("gibbs_eh", record["gibbs_eh"]),
            ("spin_s2", record["spin_s2"]),
            ("connectivity_ok", record["connectivity_ok"]),
            ("cpscf_failure", record.get("cpscf_failure")),
            ("optimization_run_done", record["optimization_run_done"]),
            ("hurray", record.get("hurray")),
        ]))

    payload = OrderedDict([
        ("schema", "wp3.anion_retry_qc/v1"),
        ("job_id", "4662751"),
        ("authority", "Lead 2026-11-28：MaxIter 800 + SMD 中性起点 + 4 核，判据不放松；只重跑 2 条"),
        ("gate", "与 pilot 相同 fail-closed 门（五项 + AnFreq 3N/0 虚频 + 热化学 + 连通性）"),
        ("legs", legs),
        ("summary", OrderedDict([
            ("n_legs", len(legs)),
            ("state_counts", dict(sorted({s: sum(1 for l in legs if l["verdict"] == s)
                                          for s in {l["verdict"] for l in legs}}.items()))),
            ("total_measured_core_hours", round(sum(l["measured_core_hours"] or 0 for l in legs), 3)),
            ("tier1_release", "NO" if any(l["verdict"] == "FAIL" for l in legs) else "YES"),
        ])),
        ("coverage", "只覆盖 DMC/DME 的 SMD M− 两条腿；其余 Tier 1 腿未提交"),
        ("notes", [
            "ORCA 的 Total number of imaginary perturbations 与振动虚频不是一回事："
            "DME 重跑该行印 0，但频率表 mode 6 = -41.02 cm**-1 标了 ***imaginary mode***。"
            "本 QC 以频率表为准。",
            "DMC 重跑几何已在 15 圈内 HURRAY 收敛（4/5，仅 ΔE 2.796e-7 超 2e-7），"
            "但 AnFreq 的 CP-SCF 响应方程未收敛，ORCA 在 SCF RESPONSE 阶段错误终止。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    add = None
    lines = ["# SMD 阴离子重跑 QC（4662751）", ""]
    add = lines.append
    summary = payload["summary"]
    add("- 腿数 %d；状态分布：%s" % (summary["n_legs"], summary["state_counts"]))
    add("- 实测核时合计：**%.3f core-h**（失败尝试 7.2/6.9 不用于认证模型）"
        % summary["total_measured_core_hours"])
    add("- **Tier 1 放行：%s**（只覆盖这 2 条腿）" % summary["tier1_release"])
    add("")
    add("| 腿 | Slurm | Elapsed | 核时 | 圈数/上限 | HURRAY | OPT DONE | 五项 | 未过判据 | 虚频 | 模式数/3N | Gibbs | 连通性 | 状态 |")
    add("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for leg in payload["legs"]:
        freq = leg["frequency"]
        expected = 3 * (leg["cycles_used"] and 0)  # placeholder, replaced below
        add("| %s | %s | %s | %s | %d/%d | %s | %s | %d/%d | %s | %s | %s | %s | %s | **%s** |" % (
            leg["leg"], leg["slurm_state"], leg["elapsed"], leg["measured_core_hours"],
            leg["cycles_used"], leg["maxiter_setting"],
            "Y" if leg["hurray"] else "N", "Y" if leg["optimization_run_done"] else "N",
            sum(1 for v in leg["criteria"].values() if v["converged"]), len(leg["criteria"]),
            "; ".join("%s %.3g>%.3g" % (u["criterion"], abs(u["value"]), u["tolerance"])
                      for u in leg["strict_table_unmet"]) or "-",
            "-" if leg["imaginary_modes"] is None else (
                "0" if leg["imaginary_modes"] == 0 else "%d(%s)" % (
                    leg["imaginary_modes"], freq.get("imaginary_cm1"))),
            freq["mode_count"], "-" if leg["gibbs_eh"] is None else "Y",
            {True: "Y", False: "N", None: "?"}[leg["connectivity_ok"]], leg["verdict"],
        ))
    add("")
    add("## 失败明细")
    add("")
    for leg in payload["legs"]:
        if leg["verdict"] == "PASS":
            continue
        add("### %s（%s）— %s / %s" % (leg["leg"], leg["job_id"], leg["verdict"], leg["reason_code"]))
        add("")
        for failure in leg["failures"]:
            add("- %s" % failure)
        for item in leg["strict_table_unmet"]:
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
    json_path = OUT_DIR / "wp3_anion_retry_qc_v1.json"
    md_path = OUT_DIR / "wp3_anion_retry_qc_v1.md"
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
            print("CHECK OK - anion retry QC artefacts reproduce byte-identically")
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
