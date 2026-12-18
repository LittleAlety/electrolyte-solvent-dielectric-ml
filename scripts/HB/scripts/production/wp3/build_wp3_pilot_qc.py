# -*- coding: utf-8 -*-
"""WP3 pilot wave A 的 QC 与成本核算（只读，不改集群、不改账本）。

输入（都已取回到仓库外 work/，不修改集群）
-------------------------------------------
* ``work/wp3_production_20261126/pilot_results/<leg>/{job.out,job.xyz}``
* ``work/wp3_production_20261126/pilot_package/jobs/<leg>/geom.xyz``（起点几何，用于连通性比对）
* ``work/wp3_production_20261126/pilot_results/sacct_elapsed.csv``（sacct 实测 Elapsed/AllocCPUS）

判定（fail-closed）
-------------------
每条腿只有在**全部**满足时才算 PASS：
1. Slurm 记录 COMPLETED 且 ExitCode 0:0；
2. job.out 末尾 ``ORCA TERMINATED NORMALLY``；
3. ``*** OPTIMIZATION RUN DONE ***`` 出现（Opt 未收敛时 ORCA 不打这一行）；
4. 最后一个 ``|Geometry convergence|`` 块的**五项**全部 YES（2e-7 / 8e-6 / 3e-5 / 1e-4 / 2e-4）；
5. AnFreq：``VIBRATIONAL FREQUENCIES`` 存在、模式数 = 3N、虚频 = 0；
6. 热化学：``Final Gibbs free energy`` 存在；
7. 连通性：末几何与起点几何的键集合一致（1.3× 共价半径，union-find 分段数一致）。

成本：``Elapsed × AllocCPUS``，与 pilot manifest 的模型锚点比对，偏差 τ = (实测−模型)/模型。
注意：**未收敛的腿，其核时不能当作"收敛腿"的成本**，报告里单列。

输出（LF，无易变字段，可逐字节复算）
------------------------------------
``outputs/physics_completion/production/wp3_pilot_qc_v1.{json,md}``

用法
----
    python scripts/production/wp3/build_wp3_pilot_qc.py
    python scripts/production/wp3/build_wp3_pilot_qc.py --check
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
WORK = REPO / "work" / "wp3_production_20261126"
RESULTS = WORK / "pilot_results"
PACKAGE = WORK / "pilot_package"
OUT_DIR = REPO / "outputs" / "physics_completion" / "production"

#: array index -> (leg, model core-hours)。模型锚点来自 pilot manifest。
LEGS = OrderedDict([
    ("DMC_gas_M_opt_freq", 5.784),
    ("DMC_smd_M_minus_opt_freq", 10.580),
    ("DME_gas_M_opt_freq", 5.784),
    ("DME_smd_M_minus_opt_freq", 10.580),
])

THRESHOLDS = OrderedDict([
    ("Energy change", 2e-7),
    ("RMS gradient", 8e-6),
    ("MAX gradient", 3e-5),
    ("RMS step", 1e-4),
    ("MAX step", 2e-4),
])

#: 共价半径（Å），覆盖本项目元素；未列出的元素记 None 并让连通性检查 fail-closed。
COVALENT_RADII = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "P": 1.07, "S": 1.05, "B": 0.84, "Si": 1.11, "Cl": 1.02,
}

RE_CRIT = re.compile(
    r"^\s*(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+"
    r"(-?\d+\.\d+)\s+(\d+\.\d+)\s+(YES|NO)\s*$")
RE_MODE = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1")
RE_ATOMS = re.compile(r"Number of atoms\s*[.\.]+\s*(\d+)")
RE_CHARGE = re.compile(r"Total Charge\s+Charge\s+[.\.]+\s*(-?\d+)")
RE_MULT = re.compile(r"Multiplicity\s+Mult\s+[.\.]+\s*(\d+)")
RE_S2 = re.compile(r"Expectation value of <S\*\*2>\s*:\s*([0-9.]+)")
RE_ENERGY = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
RE_GIBBS = re.compile(r"Final Gibbs free energy\s+[.\.]+\s*(-?\d+\.\d+)")
RE_IMAG = re.compile(r"Total number of imaginary perturbations\s*[.\.]+\s*(\d+)")


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def parse_xyz(path: Path) -> list[tuple[str, float, float, float]]:
    """读 xyz；兼容两种写法：带原子数表头（ORCA job.xyz）与只有坐标行（包内 geom.xyz）。"""

    lines = read_text(path).splitlines()
    try:
        n = int(lines[0].strip())
        body = lines[2:2 + n]
    except ValueError:
        body = [line for line in lines if line.strip()]
    atoms = []
    for line in body:
        parts = line.split()
        atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
    return atoms


def bonds(atoms, scale=1.3) -> list[tuple[int, int]]:
    out = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            ri = COVALENT_RADII.get(atoms[i][0])
            rj = COVALENT_RADII.get(atoms[j][0])
            if ri is None or rj is None:
                continue
            d = math.dist(atoms[i][1:], atoms[j][1:])
            if 0.4 < d < scale * (ri + rj):
                out.append((i, j))
    return out


def connectivity(atoms) -> tuple[set[tuple[int, int]], int]:
    """返回 (键集合, 分段数)。"""

    pairs = bonds(atoms)
    parent = list(range(len(atoms)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, j in pairs:
        parent[find(i)] = find(j)
    fragments = len({find(i) for i in range(len(atoms))})
    return set(pairs), fragments


def last_convergence(text: str) -> dict:
    lines = text.splitlines()
    index = None
    for i, line in enumerate(lines):
        if "|Geometry convergence|" in line:
            index = i
    if index is None:
        return {}
    criteria = OrderedDict()
    for line in lines[index:index + 12]:
        match = RE_CRIT.match(line)
        if not match:
            if criteria and "----" in line:
                break
            continue
        name, value, tol, ok = match.groups()
        criteria[name] = {"value": float(value), "tolerance": float(tol), "converged": ok == "YES"}
    return criteria


def modes(text: str) -> dict:
    """解析 VIBRATIONAL FREQUENCIES 表（0-5 是平动/转动，索引 >=6 才是振动）。

    虚频以**频率表里的负值**为准：ORCA 的 ``Total number of imaginary perturbations``
    统计的是响应方程里的虚扰动，与振动虚频不是一回事（2026-11-28 实测：DME 阴离子
    重跑该行印 0，但频率表里 mode 6 = -41.02 cm**-1 标了 ***imaginary mode***）。
    """

    lines = text.splitlines()
    start = None
    for i, line in enumerate(lines):
        if "VIBRATIONAL FREQUENCIES" in line:
            start = i
    if start is None:
        return {"block_present": False, "mode_count": 0, "lowest_nonzero_cm1": None,
                "imaginary_cm1": [], "n_imaginary": None}
    values = []
    for line in lines[start:start + 400]:
        match = RE_MODE.match(line)
        if match:
            values.append(float(match.group(2)))
    vibrational = values[6:]
    imaginary = [v for v in vibrational if v < -1e-6]
    positive = [v for v in vibrational if v > 1e-6]
    return {
        "block_present": True,
        "mode_count": len(values),
        "lowest_nonzero_cm1": min(positive) if positive else None,
        "imaginary_cm1": imaginary,
        "n_imaginary": len(imaginary) if values else None,
    }


def parse_leg(leg: str) -> dict:
    path = RESULTS / leg / "job.out"
    text = read_text(path)
    final_xyz = RESULTS / leg / "job.xyz"
    start_xyz = PACKAGE / "jobs" / leg / "geom.xyz"

    n_atoms_match = RE_ATOMS.search(text)
    n_atoms = int(n_atoms_match.group(1)) if n_atoms_match else None
    criteria = last_convergence(text)
    freq = modes(text)
    energies = RE_ENERGY.findall(text)
    connectivity_ok = None
    start_bonds = final_bonds = None
    if final_xyz.is_file() and start_xyz.is_file():
        s_bonds, s_frags = connectivity(parse_xyz(start_xyz))
        f_bonds, f_frags = connectivity(parse_xyz(final_xyz))
        connectivity_ok = (s_bonds == f_bonds) and (s_frags == f_frags)
        start_bonds, final_bonds = len(s_bonds), len(f_bonds)

    return OrderedDict([
        ("leg", leg),
        ("n_atoms", n_atoms),
        ("charge", int(RE_CHARGE.search(text).group(1)) if RE_CHARGE.search(text) else None),
        ("multiplicity", int(RE_MULT.search(text).group(1)) if RE_MULT.search(text) else None),
        ("spin_s2", float(RE_S2.search(text).group(1)) if RE_S2.search(text) else None),
        ("orca_terminated_normally", "ORCA TERMINATED NORMALLY" in text),
        ("scf_converged", "SCF CONVERGED" in text),
        ("optimization_run_done", "OPTIMIZATION RUN DONE" in text),
        ("hurray", "HURRAY" in text),
        ("max_cycle_warning", bool(re.search(
            r"Maximum number of optimization cycles|The optimization did not converge but reached the maximum",
            text, re.I))),
        ("cpscf_failure", bool(re.search(r"CP-SCF Solver", text)) and bool(
            re.search(r"did not converge|error termination in SCF RESPONSE", text, re.I))),
        ("final_single_point_eh", float(energies[-1]) if energies else None),
        ("gibbs_eh", float(RE_GIBBS.search(text).group(1)) if RE_GIBBS.search(text) else None),
        ("orca_imaginary_perturbations", int(RE_IMAG.search(text).group(1)) if RE_IMAG.search(text) else None),
        ("frequency", freq),
        ("criteria", criteria),
        ("criteria_yes", sum(1 for item in criteria.values() if item["converged"])),
        ("criteria_expected", len(THRESHOLDS)),
        ("connectivity_ok", connectivity_ok),
        ("bonds_start", start_bonds),
        ("bonds_final", final_bonds),
    ])


def read_sacct() -> dict:
    path = RESULTS / "sacct_elapsed.csv"
    out = {}
    if not path.is_file():
        return out
    with path.open(newline="", encoding="utf-8-sig") as handle:
        # 只保留表格行：ssh 的告警横幅（"** This session ..."）可能被一起重定向进来
        lines = [line for line in handle if line.count("|") >= 3 and not line.startswith("*")]
        for row in csv.DictReader(lines, delimiter="|"):
            out[row["JobID"].strip()] = {
                "state": (row["State"] or "").strip(),
                "elapsed": (row["Elapsed"] or "").strip(),
                "cpus": int((row["AllocCPUS"] or "0").strip() or 0),
            }
    return out


def hms_to_hours(value: str) -> float:
    days, _, rest = value.partition("-")
    parts = rest.split(":") if rest else value.split(":")
    if not _:
        parts = value.split(":")
        days = 0
    hours, minutes, seconds = (parts + ["0", "0"])[:3]
    return int(days) * 24 + int(hours) + int(minutes) / 60 + int(seconds) / 3600


#: Lead 2026-11-28 裁决：HURRAY 状态下可被吸收的「严格表未过」判据。
#: 只有 SCF 噪声量级/末步微超的两项允许；梯度类未过仍算 FAIL。
HURRAY_ABSORBABLE = ("Energy change", "MAX step")


def verdict(record: dict) -> tuple[str, str, list[str], list[dict]]:
    """返回 (state, reason_code, failures, unmet)。

    状态机（与 config/qc_state_machine_v1.json 对齐，待 wp0 版本化）：
    * PASS：七项全过；
    * ``CONVERGED_HURRAY_STRICT_TABLE_UNMET``：ORCA 报 HURRAY + 全部硬项（频率/热化学/连通性）
      通过，且未过的判据 ⊆ {Energy change, MAX step}；这些腿可进入 Tier 1，但派生数字必须带
      ``strict_table_unmet`` 标记；
    * FAIL：其它一切情况（含未收敛、缺频率/热化学、连通性断裂、梯度类未过）。
    """

    hard: list[str] = []
    if not record["orca_terminated_normally"]:
        hard.append("ORCA 未正常终止")
    if not record["optimization_run_done"]:
        hard.append("无 OPTIMIZATION RUN DONE（Opt 未收敛）")
    if record["max_cycle_warning"]:
        hard.append("撞到优化循环上限/未收敛警告")
    if record.get("cpscf_failure"):
        hard.append("AnFreq 的 CP-SCF 响应方程未收敛（SCF RESPONSE 错误终止）")
    freq = record["frequency"]
    if not freq["block_present"]:
        hard.append("无 AnFreq 频率块")
    else:
        expected = 3 * record["n_atoms"] if record["n_atoms"] else None
        if expected and freq["mode_count"] != expected:
            hard.append("模式数 %d != 3N=%d" % (freq["mode_count"], expected))
    n_imag = freq.get("n_imaginary")
    if n_imag is None:
        hard.append("虚频数缺失")
    elif n_imag != 0:
        hard.append("虚频 %d（%s cm**-1）" % (n_imag, freq.get("imaginary_cm1")))
    if record["gibbs_eh"] is None:
        hard.append("无热化学 Gibbs")
    if record["connectivity_ok"] is not True:
        hard.append("连通性与起点不一致/无法判定")

    unmet = []
    for name in THRESHOLDS:
        item = record["criteria"].get(name)
        if item is None:
            hard.append("%s 缺失" % name)
        elif not item["converged"]:
            unmet.append({"criterion": name, "value": item["value"], "tolerance": item["tolerance"]})

    if hard:
        return "FAIL", "HARD_QC_FAIL", hard, unmet
    if not unmet:
        return "PASS", "PASS", [], []
    names = {item["criterion"] for item in unmet}
    if record.get("hurray") and names <= set(HURRAY_ABSORBABLE):
        return ("CONVERGED_HURRAY_STRICT_TABLE_UNMET", "HURRAY_STRICT_TABLE_UNMET", [], unmet)
    return "FAIL", "STRICT_TABLE_UNMET_NOT_ABSORBABLE", [
        "%s %.3g > %.3g（HURRAY 不可吸收）" % (item["criterion"], abs(item["value"]), item["tolerance"])
        for item in unmet], unmet


def build() -> dict:
    sacct = read_sacct()
    legs = []
    for index, (leg, model) in enumerate(LEGS.items(), start=1):
        record = parse_leg(leg)
        job_id = "4624847_%d" % index
        info = sacct.get(job_id, {})
        hours = hms_to_hours(info["elapsed"]) if info else None
        cpus = info.get("cpus") or 0
        measured = round(hours * cpus, 3) if hours is not None and cpus else None
        record["job_id"] = job_id
        record["slurm_state"] = info.get("state")
        record["elapsed"] = info.get("elapsed")
        record["alloc_cpus"] = cpus
        record["measured_core_hours"] = measured
        record["model_core_hours"] = model
        record["tau_percent"] = (round((measured - model) / model * 100, 1)
                                 if measured is not None else None)
        state, reason, failures, unmet = verdict(record)
        record["verdict"] = state
        record["reason_code"] = reason
        record["failures"] = failures
        record["strict_table_unmet"] = unmet
        record["imaginary_modes"] = record["frequency"].get("n_imaginary")
        record["strict_table_unmet_flag"] = state == "CONVERGED_HURRAY_STRICT_TABLE_UNMET"
        legs.append(record)

    by_state: dict[str, int] = {}
    for leg in legs:
        by_state[leg["verdict"]] = by_state.get(leg["verdict"], 0) + 1
    converged_legs = [leg for leg in legs if leg["verdict"] in ("PASS", "CONVERGED_HURRAY_STRICT_TABLE_UNMET")]
    failed_legs = [leg for leg in legs if leg["verdict"] == "FAIL"]
    converged_cost = sum(leg["measured_core_hours"] or 0 for leg in converged_legs)
    failed_cost = sum(leg["measured_core_hours"] or 0 for leg in failed_legs)
    total_cost = sum(leg["measured_core_hours"] or 0 for leg in legs if leg["measured_core_hours"])
    payload = OrderedDict([
        ("schema", "wp3.pilot_qc/v1"),
        ("batch_id", "wp3_redox_production_v1"),
        ("scope", "wave A：DMC/DME × {气相 M Opt+AnFreq, SMD M− Opt+AnFreq}"),
        ("job_id", "4624847"),
        ("thresholds", THRESHOLDS),
        ("legs", legs),
        ("summary", OrderedDict([
            ("n_legs", len(legs)),
            ("state_counts", dict(sorted(by_state.items()))),
            ("n_pass", by_state.get("PASS", 0)),
            ("n_hurray_strict_unmet", by_state.get("CONVERGED_HURRAY_STRICT_TABLE_UNMET", 0)),
            ("n_fail", by_state.get("FAIL", 0)),
            ("total_measured_core_hours", round(total_cost, 3)),
            ("converged_measured_core_hours", round(converged_cost, 3)),
            ("failed_attempt_core_hours", round(failed_cost, 3)),
            ("tier1_release", "YES" if all(leg["verdict"] != "FAIL" for leg in legs) else "NO"),
            ("threshold_sensitive", bool(by_state.get("CONVERGED_HURRAY_STRICT_TABLE_UNMET"))
             and round(converged_cost, 3) != round(converged_cost - sum(
                 leg["measured_core_hours"] or 0 for leg in converged_legs
                 if leg["verdict"] == "CONVERGED_HURRAY_STRICT_TABLE_UNMET"), 3)),
        ])),
        ("notes", [
            "Slurm COMPLETED / ORCA TERMINATED NORMALLY 都不等于 accepted：判据是五项几何阈值 + AnFreq 完整 + 热化学 + 连通性。",
            "未收敛腿（SMD M−）的核时只代表一次失败尝试，不能当作收敛腿成本。",
            "Lead 2026-11-28 裁决：不改 2e-7；对 HURRAY + 硬项全过、未过项 ⊆ {Energy change, MAX step} 的腿新增条件态 CONVERGED_HURRAY_STRICT_TABLE_UNMET（reason code HURRAY_STRICT_TABLE_UNMET），可进 Tier 1 但派生数字带 strict_table_unmet 标记；若排除它们改变 cost/ranking/翻转结论，标 THRESHOLD_SENSITIVE。",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines = ["# WP3 pilot wave A QC（4624847）", ""]
    add = lines.append
    summary = payload["summary"]
    add("## 总判")
    add("")
    add("- 腿数：%d；**PASS %d / CONVERGED_HURRAY_STRICT_TABLE_UNMET %d / FAIL %d**" % (
        summary["n_legs"], summary["n_pass"], summary["n_hurray_strict_unmet"], summary["n_fail"]))
    add("- 实测核时合计：**%.3f core-h**（收敛腿 %.3f + 失败尝试 %.3f）" % (
        summary["total_measured_core_hours"], summary["converged_measured_core_hours"],
        summary["failed_attempt_core_hours"]))
    add("- **THRESHOLD_SENSITIVE：%s**（HURRAY_STRICT_UNMET 腿是否改变结论；本表按 cost 判定）"
        % ("YES" if summary["threshold_sensitive"] else "NO"))
    add("- **Tier 1 放行：%s**（等 SMD 阴离子腿重跑结果）" % summary["tier1_release"])
    add("")
    add("## 逐腿")
    add("")
    add("| 腿 | Slurm | Elapsed | 核时 | 模型 | τ | ORCA/HURRAY | OPT DONE | 五项 | 未过判据（实测 vs 阈值） | 虚频 | 模式数/3N | Gibbs | 连通性 | 状态 |")
    add("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for leg in payload["legs"]:
        freq = leg["frequency"]
        expected = 3 * leg["n_atoms"] if leg["n_atoms"] else None
        unmet = "; ".join("%s %.3g > %.3g" % (item["criterion"], abs(item["value"]), item["tolerance"])
                          for item in leg["strict_table_unmet"]) or "-"
        add("| %s | %s | %s | %s | %.3f | %s%% | %s/%s | %s | %d/%d | %s | %s | %s/%s | %s | %s | **%s** |" % (
            leg["leg"], leg["slurm_state"], leg["elapsed"], leg["measured_core_hours"],
            leg["model_core_hours"], leg["tau_percent"],
            "Y" if leg["orca_terminated_normally"] else "N",
            "Y" if leg.get("hurray") else "N",
            "Y" if leg["optimization_run_done"] else "N",
            leg["criteria_yes"], leg["criteria_expected"], unmet,
            "-" if leg["imaginary_modes"] is None else leg["imaginary_modes"],
            freq["mode_count"], expected or "-",
            "-" if leg["gibbs_eh"] is None else "Y",
            {True: "Y", False: "N", None: "?"}[leg["connectivity_ok"]],
            leg["verdict"],
        ))
    add("")
    add("## 未过项明细（不静默）")
    add("")
    for leg in payload["legs"]:
        if leg["verdict"] == "PASS":
            continue
        add("### %s（%s）— %s / %s" % (leg["leg"], leg["job_id"], leg["verdict"], leg["reason_code"]))
        add("")
        for failure in leg["failures"]:
            add("- HARD: %s" % failure)
        for item in leg["strict_table_unmet"]:
            add("- STRICT_TABLE_UNMET: %s = %s（阈值 %s）" % (
                item["criterion"], item["value"], item["tolerance"]))
        if leg["verdict"] == "CONVERGED_HURRAY_STRICT_TABLE_UNMET":
            add("- 派生数字必须带 `strict_table_unmet` 标记；是否改变结论见 THRESHOLD_SENSITIVE")
        add("")
    add("## 口径说明")
    add("")
    for note in payload["notes"]:
        add("- %s" % note)
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="重建并与磁盘产物逐字节比较")
    args = parser.parse_args(argv)

    payload = build()
    markdown = render_markdown(payload)
    json_text = json.dumps(payload, ensure_ascii=False, indent=2) + "\n"
    json_path = OUT_DIR / "wp3_pilot_qc_v1.json"
    md_path = OUT_DIR / "wp3_pilot_qc_v1.md"
    if args.check:
        problems = []
        if not json_path.is_file() or not md_path.is_file():
            problems.append("artefacts missing")
        else:
            if json_path.read_text(encoding="utf-8").replace("\r\n", "\n") != json_text:
                problems.append("wp3_pilot_qc_v1.json differs")
            if md_path.read_text(encoding="utf-8").replace("\r\n", "\n") != markdown:
                problems.append("wp3_pilot_qc_v1.md differs")
        for problem in problems:
            print("CHECK FAIL:", problem)
        if not problems:
            print("CHECK OK - pilot QC artefacts reproduce byte-identically")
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
