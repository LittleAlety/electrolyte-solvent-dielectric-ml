# -*- coding: utf-8 -*-
"""C 档 attempt 1（4667848）的 QC：鞍点是否被模式位移消除。

判断链（Lead 判决口径）：
* 0 虚频 ⇒ 极小点确认，该腿 PASS；
* 仍有虚频（无论 −41/−43）⇒ ``SADDLE_PERSISTS``，按停止规则不再追；
* 出现另一条更小的虚频 ⇒ 报新值并说明性质。

本腿实测：−41.02（重跑 TightSCF）→ −43.12（A 档 VeryTightSCF）→ **−42.78**（C 档位移后），
且沿 +mode 位移 0.20 Å 后优化**回到同一结构**（与鞍点的最大原子位移 0.030 Å、ΔE −2.9e-6 Eh），
故判 SADDLE_PERSISTS。按 Lead 指示 attempt 2（sign −1）**未提交**。

输出 ``outputs/physics_completion/production/wp3_anion_saddle_c_qc_v1.{json,md}``。
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
RESULTS = WORK / "anion_saddle_c_results"
PACKAGE = WORK / "anion_saddle_c_v1"
SOURCE = WORK / "anion_retry_results" / "DME_smd_M_minus_retry_v2" / "job.xyz"
DIAG = WORK / "anion_diag_a_results" / "DME_smd_M_minus_diagA" / "job.out"
OUT_DIR = REPO / "outputs" / "physics_completion" / "production"

LEG = "DME_smd_M_minus_saddleC_s1"
JOB_ID = "4667848"
ELAPSED = "01:27:36"
CORES = 4

BASE_PATH = Path(__file__).resolve().parent / "build_wp3_pilot_qc.py"


def load_base():
    spec = importlib.util.spec_from_file_location("wp3_pilot_qc_base", BASE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    module.RESULTS = RESULTS
    module.PACKAGE = PACKAGE
    return module


def coords(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    return [(float(p[1]), float(p[2]), float(p[3]))
            for p in (line.split() for line in lines[2:2 + n])]


def energy(path: Path) -> float:
    values = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)",
                        path.read_text(encoding="utf-8", errors="replace"))
    return float(values[-1])


def build() -> dict:
    base = load_base()
    record = base.parse_leg(LEG)
    text = (RESULTS / LEG / "job.out").read_text(encoding="utf-8", errors="replace")
    cycles = len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE", text))
    state, reason, failures, unmet = base.verdict(record)

    final_xyz = RESULTS / LEG / "job.xyz"
    saddle_xyz = SOURCE
    max_disp = mean_disp = None
    if final_xyz.is_file() and saddle_xyz.is_file():
        final, saddle = coords(final_xyz), coords(saddle_xyz)
        disp = [math.dist(final[i], saddle[i]) for i in range(len(saddle))]
        max_disp, mean_disp = round(max(disp), 4), round(sum(disp) / len(disp), 4)
    delta_e = None
    if final_xyz.is_file() and DIAG.is_file():
        delta_e = round(energy(RESULTS / LEG / "job.out") - energy(DIAG), 12)

    hours = base.hms_to_hours(ELAPSED)
    imaginary = record["frequency"].get("imaginary_cm1") or []
    saddle_persists = bool(imaginary)
    conclusion = ("SADDLE_PERSISTS：−41.02→−43.12→%.2f cm⁻¹，位移后未消除；"
                  "且优化回到同一结构（max_disp %.3f Å，ΔE %.2e Eh）" % (
                      imaginary[0] if imaginary else float("nan"),
                      max_disp if max_disp is not None else float("nan"),
                      delta_e if delta_e is not None else float("nan"))) if saddle_persists else \
                 "0 虚频：极小点确认"

    payload = OrderedDict([
        ("schema", "wp3.anion_saddle_c_qc/v1"),
        ("job_id", JOB_ID), ("leg", LEG),
        ("elapsed", ELAPSED), ("alloc_cpus", CORES),
        ("measured_core_hours", round(hours * CORES, 3)),
        ("cycles_used", cycles), ("maxiter_setting", 800),
        ("orca_terminated_normally", record["orca_terminated_normally"]),
        ("hurray", record.get("hurray")),
        ("optimization_run_done", record["optimization_run_done"]),
        ("criteria", record["criteria"]), ("criteria_yes", record["criteria_yes"]),
        ("frequency", record["frequency"]),
        ("imaginary_modes", record["frequency"].get("n_imaginary")),
        ("gibbs_eh", record["gibbs_eh"]), ("spin_s2", record["spin_s2"]),
        ("connectivity_ok", record["connectivity_ok"]),
        ("displacement_check", OrderedDict([
            ("final_vs_saddle_max_disp_angstrom", max_disp),
            ("final_vs_saddle_mean_disp_angstrom", mean_disp),
            ("final_minus_saddle_energy_eh", delta_e),
        ])),
        ("verdict", "FAIL" if saddle_persists else state),
        ("reason_code", "SADDLE_PERSISTS" if saddle_persists else reason),
        ("strict_table_unmet", unmet),
        ("failures", failures),
        ("conclusion", conclusion),
        ("attempt_2", "未提交（Lead 指示：仍有虚频即报 SADDLE_PERSISTS、不再追）"),
        ("imaginary_history_cm1", [-41.02, -43.12, imaginary[0] if imaginary else None]),
        ("notes", [
            "位移幅度 0.20 Å（最大单原子，peak atom 13）；20 圈后回到与鞍点几乎一致的结构。",
            "非认证支出：本条 5.840 core-h 与技术重试/失败尝试一起排除在成本模型外。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines = ["# C 档 attempt 1 QC（4667848）", ""]
    add = lines.append
    add("| 编号 | 设置 | 耗时 | 核时 | 圈数/上限 | HURRAY | 五项 | 虚频数 | 最低频率 | 结论 |")
    add("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    freq = payload["frequency"]
    add("| %s | 沿 mode 6 位移 0.20 Å 后 Opt+AnFreq（VeryTightOpt, MaxIter 800） | %s | %.3f | %d/%d | %s | %d/%d | %s | %s cm⁻¹ | **%s** |" % (
        payload["leg"], payload["elapsed"], payload["measured_core_hours"], payload["cycles_used"],
        payload["maxiter_setting"], "Y" if payload["hurray"] else "N",
        payload["criteria_yes"], len(payload["criteria"]), payload["imaginary_modes"],
        freq.get("lowest_nonzero_cm1"), payload["verdict"]))
    add("")
    add("- 结论：%s" % payload["conclusion"])
    add("- 虚频历史：%s" % payload["imaginary_history_cm1"])
    add("- 结构对比：max_disp %s Å、mean_disp %s Å、ΔE %s Eh" % (
        payload["displacement_check"]["final_vs_saddle_max_disp_angstrom"],
        payload["displacement_check"]["final_vs_saddle_mean_disp_angstrom"],
        payload["displacement_check"]["final_minus_saddle_energy_eh"]))
    add("- attempt 2：%s" % payload["attempt_2"])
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
    json_path = OUT_DIR / "wp3_anion_saddle_c_qc_v1.json"
    md_path = OUT_DIR / "wp3_anion_saddle_c_qc_v1.md"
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
            print("CHECK OK - saddle C QC artefacts reproduce byte-identically")
        return 1 if problems else 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json_text, encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print(json.dumps({k: payload[k] for k in ("verdict", "reason_code", "imaginary_modes")}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
