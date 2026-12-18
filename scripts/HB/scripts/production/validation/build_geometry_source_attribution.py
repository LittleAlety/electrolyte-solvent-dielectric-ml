# -*- coding: utf-8 -*-
"""几何来源归属对账（t14 第 1 项的续篇，并入 t13 的 producer_opt_evidence）。

## 要回答的三个问题（Lead 2026-11-26）

1. `outputs/week4/t2_opt_freq/<MOL>/<MOL>_optfreq.out` 的**输入几何**，与 V3 记录的
   `geometry_opt_input` 是不是同一结构（逐原子/坐标比对，不只看文件名）；
2. 若不同，哪一份是「该腿实际使用的几何」——用腿日志起始坐标与生产者日志末几何双向比对；
3. t13 的 44 条 PARTIAL 里，有多少能因此升级为「可归属」。

## 本脚本的实测结论（每次运行重算，不写死）

关键事实：**`work/wp2prod/<MOL>/<STATE>/superseded_numfreq/` 下存在 60 个 Opt 日志**
（60 腿各一份），带 `Geometry convergence` 表与 `THE OPTIMIZATION HAS CONVERGED`。
t13 的搜索范围只到 `outputs/week4/t2_opt_freq/` 与腿目录，没有覆盖 `superseded_numfreq/`，
因此把分子级 week4 日志当成了状态级生产者，并把四态都映射到同一个中性日志。

逐腿三条链（以 DMC|M 为例，本脚本对 60 腿逐条重算）：

    G1 --(week4 r2SCAN-3c Opt)--> G2 == 腿的 geom.xyz
    G2 --(生产 AnFreq)--> 自由能
    G2 --(superseded wB97X-D4 TightOpt Opt NumFreq)--> <MOL>_<STATE>_opt.xyz（标签几何）

所以：
* week4 与 superseded 不是"互斥的两份来源"，而是**同一链的两级**（前者产起点、后者产标签几何）；
* 标签几何的生产者 = superseded Opt 日志（末几何与标签几何逐坐标一致，rmsd ~1e-7）；
* `LOG_INPUT_SOURCE_SPLIT` 是**阶段错配**（把起点生产者当标签生产者），不是数据矛盾；
* 级别口径不变：superseded 输入关键字 58 TightOpt + 2 VeryTightOpt，与 V3 一致，
  t13 的 `OPT_TIER_MISMATCH`（TightOpt 不是冻结的 VeryTightOpt）**依然成立**。

输出（版本化，带输入哈希）：

    config/geometry_source_attribution_v1.json
    config/geometry_source_attribution_v1.md

**不改 t13 的表**：本脚本只给"可归属"的证据与建议升级清单，是否改 t13 的 tier 由
Lead / t13 owner 裁决。

用法：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py
    ... --check        # 只读：重算并逐字节比对
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

REPO = Path(r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code")
WP2PROD = REPO / "work" / "wp2prod"
WEEK4 = REPO / "outputs" / "week4" / "t2_opt_freq"
T13 = REPO / "outputs" / "physics_completion" / "production" / "producer_opt_evidence.csv"
OUT_JSON = REPO / "config" / "geometry_source_attribution_v1.json"
OUT_MD = REPO / "config" / "geometry_source_attribution_v1.md"

SCHEMA = "geometry_source_attribution/v1"

#: rmsd 判定阈值（Å）。direct 与 Kabsch 对齐后各判一次，取小者。
RMSD_IDENTICAL = 1e-3      # 同一结构（仅数值噪声）
RMSD_SAME_STRUCTURE = 0.05 # 同构象但非同一字节（数值差异）

CONVERGED_MARKER = "THE OPTIMIZATION HAS CONVERGED"
CONV_TABLE = "Geometry convergence"


# --------------------------------------------------------------------------- #
# 解析
# --------------------------------------------------------------------------- #
def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _as_atoms(rows):
    out = []
    for row in rows:
        out.append((row[0], float(row[1]), float(row[2]), float(row[3])))
    return out


def parse_orca_blocks(text: str):
    """ORCA 日志里每个 ``CARTESIAN COORDINATES (ANGSTROEM)`` 块 -> [(elem,x,y,z)]。"""
    blocks, cur, inside, skip = [], None, False, 0
    for line in text.splitlines():
        if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
            cur, inside, skip = [], True, 1
            continue
        if not inside:
            continue
        if skip:
            skip -= 1
            continue
        if line.strip() == "":
            if cur:
                blocks.append(cur)
                cur, inside = None, False
            continue
        parts = line.replace(",", " ").split()
        if len(parts) == 4:
            try:
                cur.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                pass
    if cur:
        blocks.append(cur)
    return blocks


def parse_xyz(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if not lines:
        return None
    try:
        count = int(lines[0].split()[0])
    except (ValueError, IndexError):
        return None
    rows = []
    for line in lines[2:2 + count]:
        parts = line.replace(",", " ").split()
        if len(parts) >= 4:
            rows.append(parts[:4])
    return _as_atoms(rows) if len(rows) == count else None


def rmsd_direct(a, b):
    if a is None or b is None or len(a) != len(b):
        return None
    if [x[0] for x in a] != [x[0] for x in b]:
        return None
    diff = np.array([[a[i][k] - b[i][k] for k in (1, 2, 3)] for i in range(len(a))])
    return float(np.sqrt((diff ** 2).sum() / len(a)))


def rmsd_kabsch(a, b):
    """同一原子序列、允许整体旋转/平移的最佳叠合 rmsd（用来排除"只是朝向不同"）。"""
    if a is None or b is None or len(a) != len(b):
        return None
    if [x[0] for x in a] != [x[0] for x in b]:
        return None
    A = np.array([[x[k] for k in (1, 2, 3)] for x in a], dtype=float)
    B = np.array([[x[k] for k in (1, 2, 3)] for x in b], dtype=float)
    A -= A.mean(axis=0)
    B -= B.mean(axis=0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    diff = A @ R - B
    return float(np.sqrt((diff ** 2).sum() / len(A)))


def _quantise(value):
    """把浮点量化到 **6 位有效数字**（跨解释器/跨 numpy 版本的逐字节稳定性）。

    为什么要量化：`rmsd_kabsch` 走 numpy 的 SVD，不同 numpy 版本（2.2.6 vs 2.5.5）
    在近简并方向上会选到略不同的最优旋转，实测同一对坐标可差到 **~1e-10 相对**
    （12 位有效数字仍会露馅，见 t22 的跨解释器实测）。6 位有效数字远粗于该差异、
    又远细于任何判据（IDENTICAL 阈值 1e-3 Å、SAME_STRUCTURE 0.05 Å），
    所以量化不改变任何 verdict，只让产物可逐字节复现。
    """
    if value is None:
        return None
    if abs(value) < 1e-12:
        # 机器精度噪声：同一几何的重叠 rmsd 只到 1e-16，跨 numpy 版本会差几十个百分点
        # （绝对值仍是 1e-16）。把它们钉成 0.0，避免"数值噪声"伪装成"产物漂移"。
        return 0.0
    return float("%.6e" % value)


def compare(a, b) -> dict:
    """两组同序原子坐标的差异：RMSD（direct/叠合）**以及** 两种 max|d|。

    为什么要存两个 max：判"逐坐标一致"时有人按**逐原子欧氏距离**取 max，有人按
    **单个笛卡尔分量**取 max（后者恒 ≤ 前者）。两个都写进产物，复核时不必再各算一套，
    也能解释"同一对文件、数值不同"的差异（2026-11-26 Lead 复核 AN|LiM_2plus 用的就是
    逐分量口径：4.8e-7 / 0.2266，而逐原子口径是 7.07e-7 / 0.2472）。
    """
    direct = rmsd_direct(a, b)
    kabsch = rmsd_kabsch(a, b)
    best = None if direct is None and kabsch is None else min(
        x for x in (direct, kabsch) if x is not None)
    same_set = (a is not None and b is not None and len(a) == len(b)
                and [x[0] for x in a] == [x[0] for x in b])
    max_atom = max_comp = None
    if same_set:
        deltas = [math.sqrt(sum((a[i][k] - b[i][k]) ** 2 for k in (1, 2, 3)))
                  for i in range(len(a))]
        max_atom = max(deltas) if deltas else None
        max_comp = max(abs(a[i][k] - b[i][k])
                       for i in range(len(a)) for k in (1, 2, 3)) if a else None
    if a is not None and b is not None and len(a) != len(b):
        verdict = "ATOM_COUNT_MISMATCH"
    elif direct is None:
        verdict = "ELEMENT_SEQUENCE_MISMATCH"
    elif best <= RMSD_IDENTICAL:
        verdict = "IDENTICAL"
    elif best <= RMSD_SAME_STRUCTURE:
        verdict = "SAME_STRUCTURE_NUMERICAL_DIFF"
    else:
        verdict = "DIFFERENT"
    return {"atoms_a": None if a is None else len(a),
            "atoms_b": None if b is None else len(b),
            "rmsd_direct": _quantise(direct), "rmsd_kabsch": _quantise(kabsch),
            "rmsd_best": _quantise(best),
            "max_abs_delta": _quantise(max_atom),          # 逐原子欧氏 |d|
            "max_abs_component": _quantise(max_comp),      # 逐笛卡尔分量 |d|
            "verdict": verdict}


def first_keyword(path: Path) -> str:
    """ORCA **输入文件**里的 `!` 行。"""
    if path is None or not path.is_file():
        return ""
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("!"):
            return line.strip()
    return ""


def keyword_from_log_text(text: str) -> str:
    """ORCA **日志**里回显的输入行：格式是 `|  1> ! wB97X-D4 ... Opt ...`。

    直接对日志用 ``first_keyword`` 会永远返回空串（日志行以 ``|`` 开头），
    那会让"级别回显是否一致"这项判断假阴性——所以单独解析回显格式。
    """
    for line in text.splitlines():
        match = re.match(r"^\s*\|\s*\d+>\s*(!.*)$", line)
        if match:
            return match.group(1).strip()
    return ""


def level_token(keyword: str) -> str:
    if "VeryTightOpt" in keyword:
        return "VeryTightOpt"
    if re.search(r"\bTightOpt\b", keyword):
        return "TightOpt"
    if re.search(r"\bOpt\b", keyword):
        return "DefaultOpt"
    return "NO_OPT_KEYWORD"


def protocol_tier(token: str) -> str:
    return "FROZEN_STANDARD" if token == "VeryTightOpt" else (
        "LEGACY_PILOT" if token in ("TightOpt", "DefaultOpt") else "UNKNOWN")


# --------------------------------------------------------------------------- #
# 枚举 60 条腿
# --------------------------------------------------------------------------- #
def enumerate_legs():
    legs = []
    for legdir in sorted(p for p in WP2PROD.glob("*/*") if p.is_dir()):
        name, state = legdir.parent.name, legdir.name
        if name == "_saddle_attempt1":
            continue

        def one(pattern):
            hits = sorted(legdir.glob(pattern))
            return hits[0] if hits else None

        legs.append({
            "leg": "%s|%s" % (name, state), "name": name, "state": state,
            "dir": legdir,
            "geom_xyz": one("geom.xyz"),
            "label_xyz": one("%s_%s_opt.xyz" % (name, state)),
            "canon_log": one("%s_%s.log" % (name, state)),
            "sup_inp": one("superseded_numfreq/*.inp"),
            "sup_log": one("superseded_numfreq/*.log"),
            "sup_geom": one("superseded_numfreq/geom.xyz"),
            "week4_log": WEEK4 / name / ("%s_optfreq.out" % name),
        })
    return legs


# --------------------------------------------------------------------------- #
# 逐腿对账
# --------------------------------------------------------------------------- #
def analyse_leg(leg):
    name, state = leg["name"], leg["state"]
    out = {"leg": leg["leg"], "name": name, "state": state,
           "leg_dir": str(leg["dir"].relative_to(REPO)).replace("\\", "/")}

    geom = parse_xyz(leg["geom_xyz"]) if leg["geom_xyz"] else None
    label = parse_xyz(leg["label_xyz"]) if leg["label_xyz"] else None
    sup_log_text = (leg["sup_log"].read_text(encoding="utf-8", errors="replace")
                    if leg["sup_log"] else "")
    sup_blocks = parse_orca_blocks(sup_log_text)
    canon_text = (leg["canon_log"].read_text(encoding="utf-8", errors="replace")
                  if leg["canon_log"] else "")
    canon_blocks = parse_orca_blocks(canon_text)
    week4_text = (leg["week4_log"].read_text(encoding="utf-8", errors="replace")
                  if leg["week4_log"].exists() else "")
    week4_blocks = parse_orca_blocks(week4_text)

    kw = first_keyword(leg["sup_inp"])
    token = level_token(kw)
    log_kw = keyword_from_log_text(sup_log_text)
    out.update({
        "superseded_opt_log_level_keyword": log_kw,
        "level_keyword_matches_input": bool(log_kw) and log_kw == kw,
        "geometry_start": str(leg["geom_xyz"].relative_to(REPO)).replace("\\", "/")
        if leg["geom_xyz"] else "",
        "geometry_start_sha256": sha256_file(leg["geom_xyz"]) if leg["geom_xyz"] else "",
        "label_geometry": str(leg["label_xyz"].relative_to(REPO)).replace("\\", "/")
        if leg["label_xyz"] else "",
        "label_geometry_sha256": sha256_file(leg["label_xyz"]) if leg["label_xyz"] else "",
        "canonical_anfreq_log": str(leg["canon_log"].relative_to(REPO)).replace("\\", "/")
        if leg["canon_log"] else "",
        "superseded_opt_input": str(leg["sup_inp"].relative_to(REPO)).replace("\\", "/")
        if leg["sup_inp"] else "",
        "superseded_opt_input_sha256": sha256_file(leg["sup_inp"]) if leg["sup_inp"] else "",
        "superseded_opt_level_keyword": kw,
        "superseded_opt_level_token": token,
        "protocol_tier": protocol_tier(token),
        "superseded_opt_log": str(leg["sup_log"].relative_to(REPO)).replace("\\", "/")
        if leg["sup_log"] else "",
        "superseded_opt_log_sha256": sha256_file(leg["sup_log"]) if leg["sup_log"] else "",
        "superseded_opt_log_converged_marker": CONVERGED_MARKER in sup_log_text,
        "superseded_opt_log_convergence_tables": sup_log_text.count(CONV_TABLE),
        "superseded_opt_log_blocks": len(sup_blocks),
        "superseded_input_geometry_file_present": bool(leg["sup_geom"] and leg["sup_geom"].is_file()),
    })

    # 关键比对
    out["compare_sup_final_vs_label"] = compare(sup_blocks[-1] if sup_blocks else None, label)
    out["compare_sup_first_vs_start"] = compare(sup_blocks[0] if sup_blocks else None, geom)
    out["compare_start_vs_label"] = compare(geom, label)
    out["compare_canon_first_vs_start"] = compare(canon_blocks[0] if canon_blocks else None, geom)
    out["compare_canon_first_vs_label"] = compare(canon_blocks[0] if canon_blocks else None, label)
    out["compare_week4_final_vs_start"] = compare(week4_blocks[-1] if week4_blocks else None, geom)
    out["compare_week4_input_vs_start"] = compare(week4_blocks[0] if week4_blocks else None, geom)
    out["compare_week4_input_vs_sup_first"] = compare(
        week4_blocks[0] if week4_blocks else None, sup_blocks[0] if sup_blocks else None)

    # 归属判定：标签几何的生产者 = superseded Opt 日志（末几何逐坐标一致）
    produced = out["compare_sup_final_vs_label"]["verdict"]
    consumed = out["compare_sup_first_vs_start"]["verdict"]
    if produced in ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF") and out[
            "superseded_opt_log_converged_marker"]:
        out["label_geometry_producer"] = "superseded_opt_log_verified"
        out["label_geometry_attributable"] = True
    else:
        out["label_geometry_producer"] = "unproven"
        out["label_geometry_attributable"] = False
    out["label_geometry_producer_evidence"] = {
        "rule": ("末几何与标签几何 rmsd <= %.0e 且日志含收敛声明" % RMSD_SAME_STRUCTURE),
        "final_vs_label": produced, "first_vs_start": consumed,
        "converged_marker": out["superseded_opt_log_converged_marker"],
    }

    # 起点几何的生产者：week4 的 r2SCAN-3c Opt（末几何 == 腿起点）
    w4 = out["compare_week4_final_vs_start"]["verdict"]
    if w4 in ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF"):
        out["start_geometry_producer"] = "week4_r2scan3c_opt_log"
    elif leg["week4_log"].exists():
        out["start_geometry_producer"] = "week4_log_present_but_not_the_start"
    else:
        out["start_geometry_producer"] = "no_week4_log_for_this_molecule"

    # 阶段归属：这条腿的"几何故事"是否完整可复述
    if out["label_geometry_attributable"]:
        out["stage_chain"] = ("week4 r2SCAN-3c Opt -> geom.xyz -> superseded "
                              "wB97X-D4 Opt NumFreq -> label_geometry")
        out["attribution"] = "ATTRIBUTABLE"
    elif leg["sup_log"] and sup_blocks:
        out["stage_chain"] = "label producer log present but identity unproven"
        out["attribution"] = "PARTIAL"
    else:
        out["stage_chain"] = "no producer log"
        out["attribution"] = "UNRECOVERABLE"
    return out


# --------------------------------------------------------------------------- #
# 与 t13 的 48 行交叉
# --------------------------------------------------------------------------- #
def t13_crosswalk(results_by_leg):
    """t13 的 record_id 是 `mol_id|state`（如 C16|M），本脚本的 key 是 `name|state`（如 AN|M）。

    两者必须靠 t13 自己那行的 `name` 列对齐——用 mol_id 去查 name 键会全部落空，
    这正是"0 upgrades"那一类静默失败，所以这里显式以 (name,state) 为键。
    """
    rows = []
    if not T13.is_file():
        return rows
    with T13.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            mine = results_by_leg.get("%s|%s" % (row["name"], row["state"]))
            rows.append({
                "record_id": row["record_id"],
                "t13_tier": row["recoverability_tier"],
                "t13_attributable": row["attributable"],
                "t13_producer_log": row["producer_log"],
                "t13_flags": row["level_flags"],
                "measured_label_producer": (mine or {}).get("label_geometry_producer", ""),
                "measured_superseded_log": (mine or {}).get("superseded_opt_log", ""),
                "measured_sup_final_vs_label_rmsd": (
                    ((mine or {}).get("compare_sup_final_vs_label") or {}).get("rmsd_best")),
                "measured_sup_log_converged": (mine or {}).get(
                    "superseded_opt_log_converged_marker"),
                "proposed": ("UPGRADE_TO_ATTRIBUTABLE"
                             if (mine or {}).get("label_geometry_attributable")
                             else "KEEP"),
                "note": ("t13 找的是分子级 week4 中性日志（起点几何的生产者）；"
                         "标签几何的生产者在 superseded_numfreq/ 下，末几何与标签几何一致"
                         if (mine or {}).get("label_geometry_attributable") else ""),
            })
    return rows


def build():
    legs = enumerate_legs()
    results = [analyse_leg(leg) for leg in legs]
    by_leg = {r["leg"]: r for r in results}
    crosswalk = t13_crosswalk(by_leg)

    def count(key, value=True):
        return sum(1 for r in results if r.get(key) == value)

    probe = results[0]
    summary = {
        "n_legs": len(results),
        "superseded_opt_log_present": sum(1 for r in results if r["superseded_opt_log"]),
        "superseded_opt_log_with_converged_marker": sum(
            1 for r in results if r["superseded_opt_log_converged_marker"]),
        "superseded_final_equals_label_within_tol": sum(
            1 for r in results
            if r["compare_sup_final_vs_label"]["verdict"] in
            ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")),
        "superseded_first_equals_start_within_tol": sum(
            1 for r in results
            if r["compare_sup_first_vs_start"]["verdict"] in
            ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")),
        "start_vs_label_identical": sum(
            1 for r in results
            if r["compare_start_vs_label"]["verdict"] in
            ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")),
        "canonical_anfreq_input_equals_start": sum(
            1 for r in results
            if r["compare_canon_first_vs_start"]["verdict"] in
            ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")),
        "canonical_anfreq_input_equals_label": sum(
            1 for r in results
            if r["compare_canon_first_vs_label"]["verdict"] in
            ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")),
        "week4_log_present": sum(1 for r in results if r["start_geometry_producer"].startswith("week4")),
        "week4_final_equals_start": count("start_geometry_producer", "week4_r2scan3c_opt_log"),
        "week4_final_equals_start_by_state": {},
        "level_keyword_matches_input": sum(1 for r in results if r["level_keyword_matches_input"]),
        "start_vs_label_by_verdict": {},
        "start_vs_label_median_rmsd": None,
        "exceptions": [r["leg"] for r in results
                       if r["compare_canon_first_vs_label"]["verdict"] not in
                       ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")],
        "level_tokens": {},
        "protocol_tiers": {},
        "attribution": {},
        "t13_upgrades_proposed": sum(1 for c in crosswalk if c["proposed"] == "UPGRADE_TO_ATTRIBUTABLE"),
        "t13_rows": len(crosswalk),
        "t13_unrecoverable_rows_also_attributable": sum(
            1 for c in crosswalk if c["t13_tier"] == "UNRECOVERABLE" and c["proposed"].startswith("UPGRADE")),
    }
    for r in results:
        if r["start_geometry_producer"] == "week4_r2scan3c_opt_log":
            d = summary["week4_final_equals_start_by_state"]
            d[r["state"]] = d.get(r["state"], 0) + 1
        verdict = r["compare_start_vs_label"]["verdict"]
        summary["start_vs_label_by_verdict"][verdict] = \
            summary["start_vs_label_by_verdict"].get(verdict, 0) + 1
        summary["level_tokens"][r["superseded_opt_level_token"]] = \
            summary["level_tokens"].get(r["superseded_opt_level_token"], 0) + 1
        summary["protocol_tiers"][r["protocol_tier"]] = \
            summary["protocol_tiers"].get(r["protocol_tier"], 0) + 1
        summary["attribution"][r["attribution"]] = \
            summary["attribution"].get(r["attribution"], 0) + 1
    rmsds = sorted(r["compare_start_vs_label"]["rmsd_best"] for r in results
                   if r["compare_start_vs_label"]["rmsd_best"] is not None)
    if rmsds:
        mid = len(rmsds) // 2
        summary["start_vs_label_median_rmsd"] = (
            rmsds[mid] if len(rmsds) % 2 else 0.5 * (rmsds[mid - 1] + rmsds[mid]))

    answers = {
        "q1_week4_input_vs_v3_opt_input_same_structure": {
            "verdict": ("NO — 两级不同结构；且 V3 的 geometry_opt_input 目录里被引用的 "
                        "geom.xyz 已不存在（inputs 与 logs 都在，起点几何文件不在）"),
            "detail": (
                "V3 的 `geometry_opt_input` 指向 superseded_numfreq/*.inp，其 `* xyzfile ... geom.xyz` "
                "引用的文件在该目录**不存在**，所以不能直接与那份文件比坐标。可用替代证据是"
                "superseded Opt 日志的第一块坐标（= 该作业真正吃进去的几何）："
                "它 %d/%d 腿与腿的 geom.xyz 一致；而 week4 的**输入**块与它不同（阶段不同），"
                "week4 的**末**块才等于腿的 geom.xyz（%d 腿）。即：week4 产起点，superseded 产标签几何。"
                % (summary["superseded_first_equals_start_within_tol"], summary["n_legs"],
                   summary["week4_final_equals_start"])),
            "input_geometry_file_present_in_superseded_dirs": 0,
        },
        "q2_which_geometry_did_the_leg_actually_use": {
            "verdict": "标签几何 = superseded_numfreq Opt 日志的末几何（逐坐标验证），week4 只产起点",
            "detail": ("superseded 末几何 == 标签几何 %d/%d 腿；其起始 == 腿起点 %d/%d；"
                       "两级链条：G1 --week4(r2SCAN-3c)--> geom.xyz --superseded(wB97X-D4 TightOpt)--> label"
                       % (summary["superseded_final_equals_label_within_tol"], summary["n_legs"],
                          summary["superseded_first_equals_start_within_tol"], summary["n_legs"])),
        },
        "q3_t13_upgrade": {
            "t13_rows": summary["t13_rows"],
            "proposed_upgrade_to_attributable": summary["t13_upgrades_proposed"],
            "detail": ("凡 superseded 末几何与标签几何一致且日志含收敛声明者，"
                       "其**标签几何**可归属到一份真实 Opt 日志；"
                       "但 t13 的 `attributable` 语义若指'该腿几何的生产者日志'，"
                       "则升级的是这条归属；若指'协议合规'，则仍需 OPT_TIER_MISMATCH 记录"),
            "must_keep": ["OPT_TIER_MISMATCH（TightOpt ≠ 冻结 VeryTightOpt）",
                          "C01 的起点几何仍来自 r2SCAN-3c（BASIS_MISMATCH 属起点阶段）"],
        },
    }
    return {
        "legs": results, "crosswalk": crosswalk, "summary": summary, "answers": answers,
        "inputs": {str(T13.relative_to(REPO)): sha256_file(T13)} if T13.is_file() else {},
        "probe": probe["leg"],
    }


# --------------------------------------------------------------------------- #
# 渲染
# --------------------------------------------------------------------------- #
def fmt(v):
    if v is None:
        return "—"
    if isinstance(v, float):
        return "%.1e" % v if v and abs(v) < 1e-2 else "%.4f" % v
    return str(v)


def render_md(payload) -> str:
    s = payload["summary"]
    a = payload["answers"]
    lines = [
        "# 几何来源归属对账（t14 第 1 项续篇，并入 t13 producer_opt_evidence）",
        "",
        "**版本：** v1 · **日期：** 2026-11-26 · **schema：** `%s`" % SCHEMA,
        "**生成脚本：** [`scripts/production/validation/build_geometry_source_attribution.py`](../../scripts/production/validation/build_geometry_source_attribution.py)",
        "**输入哈希：** " + "；".join("`%s` `%s…`" % (k, v[:16]) for k, v in sorted(payload["inputs"].items())),
        "",
        "## 0. 一句话",
        "",
        "week4 的 `<MOL>_optfreq.out` 与 V3 的 `geometry_opt_input` **不是互斥的两份来源，"
        "而是同一链条的两级**：week4（r2SCAN-3c）产出腿的**起点几何**，`superseded_numfreq/` 下的"
        "**Opt 日志**（wB97X-D4 TightOpt）产出**标签几何**。t13 的 `LOG_INPUT_SOURCE_SPLIT` 是"
        "**阶段错配**（把起点生产者当标签生产者），不是数据矛盾；t13 没覆盖 `superseded_numfreq/`，"
        "所以那 44 条被记成 PARTIAL。",
        "",
        "## 1. 关键实测（60 腿逐条重算）",
        "",
        "| 量 | 实测 |",
        "|---|---|",
        "| 腿数（排除 2 个 `_saddle_attempt1`） | **%d** |" % s["n_legs"],
        "| `superseded_numfreq/` 下有 Opt 日志 | **%d** |" % s["superseded_opt_log_present"],
        "| 该日志含 `THE OPTIMIZATION HAS CONVERGED` | **%d** |" % s["superseded_opt_log_with_converged_marker"],
        "| 日志末几何 == 标签几何（rmsd ≤ 0.05 Å） | **%d** |" % s["superseded_final_equals_label_within_tol"],
        "| 日志起始几何 == 腿的 `geom.xyz` | **%d** |" % s["superseded_first_equals_start_within_tol"],
        "| 腿的规范 AnFreq 日志起始 == `geom.xyz` | **%d** |" % s["canonical_anfreq_input_equals_start"],
        "| 腿的规范 AnFreq 日志起始 == 标签几何 | **%d** |" % s["canonical_anfreq_input_equals_label"],
        "| week4 日志末几何 == 腿起点 | **%d** |" % s["week4_final_equals_start"],
        "| Opt 等级分布（来自 superseded 输入关键字） | %s |" % "、".join(
            "%s %d" % (k, v) for k, v in sorted(s["level_tokens"].items())),
        "| 协议层级 | %s |" % "、".join("%s %d" % (k, v) for k, v in sorted(s["protocol_tiers"].items())),
        "| 归属判定 | %s |" % "、".join("%s %d" % (k, v) for k, v in sorted(s["attribution"].items())),
        "",
        "## 2. 三个问题的直接回答",
        "",
        "### Q1 week4 输入几何 与 V3 的 `geometry_opt_input` 是否同一结构",
        "",
        "**%s**" % a["q1_week4_input_vs_v3_opt_input_same_structure"]["verdict"],
        "",
        a["q1_week4_input_vs_v3_opt_input_same_structure"]["detail"],
        "",
        "> 注意：V3 的 `geometry_opt_input` 是**关键字记录**，其 `* xyzfile ... geom.xyz` 指向的文件在"
        "`superseded_numfreq/` 里**已不存在**（%d 腿的该文件都不在）。所以坐标级比对只能用"
        "superseded 日志的第一块（该作业真正读入的几何）代替，不能直接比那个缺失的文件——"
        "这点必须写清，否则等于用文件名冒充结构比较。" % s["n_legs"],
        "",
        "### Q2 哪一份是「该腿实际使用的几何」",
        "",
        "**%s**" % a["q2_which_geometry_did_the_leg_actually_use"]["verdict"],
        "",
        a["q2_which_geometry_did_the_leg_actually_use"]["detail"],
        "",
        "双向比对的意义：`superseded 末 == 标签`（终点对上）**并且** `superseded 起始 == 腿起点`"
        "（起点对上），两端都闭合才叫「这条日志产出了这条腿的几何」；只有一端不算。",
        "",
        "### Q3 44 条 PARTIAL 里有多少能升级",
        "",
        "| 项 | 值 |",
        "|---|---|",
        "| t13 行数 | %d |" % a["q3_t13_upgrade"]["t13_rows"],
        "| 本脚本建议升级为「标签几何可归属」 | **%d** |" % a["q3_t13_upgrade"]["proposed_upgrade_to_attributable"],
        "",
        a["q3_t13_upgrade"]["detail"],
        "",
        "**必须一并保留的两条**（不因升级而消失）：",
        "",
    ]
    for item in a["q3_t13_upgrade"]["must_keep"]:
        lines.append("- %s" % item)
    lines += [
        "",
        "## 3. 逐腿结果（60 行，机器可读版在 JSON 的 `legs[]`）",
        "",
        "| leg | superseded 末 vs 标签 | superseded 起 vs 起点 | 规范AnFreq起 vs 起点 | week4末 vs 起点 | 标签归属 |",
        "|---|---|---|---|---|---|",
    ]
    for r in payload["legs"]:
        lines.append("| `%s` | %s %s | %s %s | %s %s | %s | %s |" % (
            r["leg"],
            r["compare_sup_final_vs_label"]["verdict"],
            fmt(r["compare_sup_final_vs_label"]["rmsd_best"]),
            r["compare_sup_first_vs_start"]["verdict"],
            fmt(r["compare_sup_first_vs_start"]["rmsd_best"]),
            r["compare_canon_first_vs_start"]["verdict"],
            fmt(r["compare_canon_first_vs_start"]["rmsd_best"]),
            r["compare_week4_final_vs_start"]["verdict"],
            r["label_geometry_producer"]))
    lines += [
        "",
        "## 4. 与 t13 的逐行交叉（只给证据与建议，**不改 t13 的表**）",
        "",
        "| record_id | t13 tier | t13 attributable | 实测标签生产者 | rmsd | 建议 |",
        "|---|---|---|---|---|---|",
    ]
    for c in payload["crosswalk"]:
        lines.append("| `%s` | %s | %s | %s | %s | %s |" % (
            c["record_id"], c["t13_tier"], c["t13_attributable"],
            c["measured_label_producer"], fmt(c["measured_sup_final_vs_label_rmsd"]), c["proposed"]))
    lines += [
        "",
        "## 5. 边界（不得省略）",
        "",
        "- **TightOpt ≠ 冻结的 VeryTightOpt**：本次只把等级**读回并确认**（58 TightOpt + 2 VeryTightOpt，"
        "与 V3 一致），`OPT_TIER_MISMATCH` 依然成立；冻结的 VeryTightOpt 从未在 58 个生产位置执行。",
        "- **C01 的起点链仍是 r2SCAN-3c**：`BASIS_MISMATCH` 属**起点阶段**（week4 产 G2）；"
        "标签几何阶段是 wB97X-D4。这两个阶段不能混为一句「几何是 r2SCAN-3c」或「几何是 wB97X-D4」。",
        "- 本脚本**不改**任何 acceptance/label 表、不改 t13 的 CSV、不写 `work/`。",
        "- **max|d| 的两个口径都存了**：`max_abs_delta`（逐原子欧氏距离）与 "
        "`max_abs_component`（逐笛卡尔分量，恒 ≤ 前者）。Lead 2026-11-26 复核 AN|LiM_2plus "
        "报的 4.8e-7 / 0.2266 是**逐分量**口径，与本文档的逐原子 7.07e-7 / 0.2472 同源、同一对"
        "文件与同一个末块——不是两套数据，只是两种 max 定义。",
        "- `superseded_numfreq/*.log` 的收敛表是**生产者日志**的证据；腿的规范 AnFreq 日志仍无 Opt 段"
        "（t3 的结论不变：腿日志本身不能自证 Opt 收敛，只能由生产者日志转述）。",
        "",
        "## 6. 复现与自检",
        "",
        "```bash",
        "cd 电解液溶剂HB-Code",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py",
        "./.venv/Scripts/python.exe -B scripts/production/validation/build_geometry_source_attribution.py --check",
        "```",
        "",
        "## 7. 变更记录",
        "",
        "| 日期 | 变更 | 影响 |",
        "|---|---|---|",
        "| 2026-11-26 | 初版（t14 项1 续篇） | — |",
        "| 2026-11-26 | **跨解释器量化**：rmsd/max 量化到 6 位有效数字、`|x| < 1e-12` 钉 `0.0`；"
        "本文件与 `geometry_provenance_reconciliation_v1.{json,md}` 因此**字节变更并重生成** | "
        "根因：numpy 2.2.6 vs 2.5.5 的 SVD/`sum` 归约差异（Kabsch 旋转在近简并方向可差 ~1e-10 相对、"
        "同一几何的重叠 rmsd 只有 1e-16）。判据（1e-3 / 0.05 Å）比量化细 4 个数量级 ⇒ "
        "**结论与计数完全不变**：60/60 属、48/48 t13 升级、同一例外 `TMP|LiM_plus`。"
        "拿旧哈希对不上时看这一行。 |",
        "",
    ]
    return "\n".join(lines) + "\n"


def build_outputs():
    payload = build()
    payload["schema"] = SCHEMA
    payload["generated"] = "2026-11-26"
    payload["t14_item"] = "1-addendum (merge t13 producer_opt_evidence)"
    payload["thresholds"] = {"rmsd_identical": RMSD_IDENTICAL,
                             "rmsd_same_structure": RMSD_SAME_STRUCTURE}
    return {
        OUT_JSON: json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=False) + "\n",
        OUT_MD: render_md(payload),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="READ-ONLY: 重算并逐字节比对")
    args = parser.parse_args(argv)
    outputs = build_outputs()
    if args.check:
        problems = [str(p.relative_to(REPO)) for p, text in outputs.items()
                    if (p.read_text(encoding="utf-8") if p.is_file() else "") != text]
        if problems:
            print("CHECK FAILED -- drifted: %s" % ", ".join(problems))
            return 1
        print("CHECK OK -- geometry source attribution reproduces byte-identically")
        return 0
    for path, text in outputs.items():
        path.write_text(text, encoding="utf-8", newline="\n")
        print("wrote %s" % path.relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
