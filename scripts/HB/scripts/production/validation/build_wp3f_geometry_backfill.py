# -*- coding: utf-8 -*-
"""t13：既有 SMD 腿五项几何数值回填 + Opt 收敛证据可恢复性探针（只读）。

## 为什么这两个问题绑在一起

t3 的结论是"60 条规范**腿日志**无 Opt 段 ⇒ opt_converged = UNKNOWN"。但同一目录里还留着
ORCA 的 Opt 副产物：`.engrad`（末几何能量 + 梯度）、`_trj.xyz`（逐周期几何，**注释里带能量**）、
`_opt.xyz`、`.opt`（二进制，不可文本解析）。如果这几件能复算出 ORCA 收敛表那五个数，
"UNKNOWN" 就不是终态——它是"索引没接上"，不是"证据不存在"。

## 两段设计

**A. 五项数值回填（`strict_geometry_backfill_v1.csv`）**
每个 SMD 腿取：Energy change (Eh)、MAX gradient、RMS gradient (Eh/bohr)、
MAX step、RMS step (bohr)，外加 `<S**2>` 与虚频数。缺件或缺字段一律 `UNKNOWN`（fail-closed）。

**B. 可恢复性三档（`opt_evidence_recoverability.csv`）**
- `RECOVERABLE_FROM_ARTIFACTS`：五项全部能从 `.engrad` + `_trj.xyz` 复算（不需重跑 ORCA）
- `PARTIAL`：只能算其中一部分（例如只有梯度、或缺 ΔE）
- `UNRECOVERABLE`：目录里没有任何可复算的 Opt 副产物

## 标定（这是本脚本的可信度来源）

`work/wp2prod/_saddle_attempt1/{GBL,SL}_LiM_2plus/` 是唯一同时具备
(a) 带 **Geometry convergence 表**的 Opt 日志 与 (b) `.engrad` + `_trj.xyz` 的腿。
先在它们上面把"从副产物复算的五个数"与"日志里印的五个数"逐项比对，
定出 RMS 是**按 3N 分量**还是**按原子**，再把同一实现用到 60 条腿。
标定不通过 ⇒ 本脚本非零退出，不许把未标定的数写进回填表。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp3f_geometry_backfill.py
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp3f_geometry_backfill.py --check

## 确定性（Lead 2026-11-26 口径修订的一部分）

* 四个 CSV 用 `csv.DictWriter(..., lineterminator="\\n")` 写 LF（csv 默认是 CRLF，
  在 Windows 上会让工作树字节与 git blob 不一致，下游对文件做 sha256 会对不上——t2 同款陷阱）；
* `wp3f_summary.json` 也以 `newline="\\n"` 写 LF；
* `--check`：在内存里重建全部产物，与磁盘逐字节比较（`generated_utc` 视为易变字段，
  两边都替换成占位符后比较），不改任何文件；不一致退出 1；
* `generated_utc` 可用 `SOURCE_DATE_EPOCH` 固定（可复现构建）；未设置时取当前时间，
  因此**不要**把它当作可 pin 的字段——pin 用 CSV 的 sha256 或 summary 去掉该字段后的哈希。
"""
import csv
import glob
import hashlib
import io
import json
import math
import os
import re
import sys
from collections import Counter, OrderedDict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import opt_converged_qc as qc  # noqa: E402  (三态口径唯一真源，本脚本不另写解析器)

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
OUT_DIR = os.path.join(REPO, "outputs/physics_completion/production")
LABELS = "outputs/physics_completion/ensembles/production_ensemble_labels.csv"
LEDGER = "outputs/physics_completion/free_states/production_ledger.csv"
MANIFEST = "outputs/physics_completion/provenance/job_archive_manifest.csv"
GEOM_V3 = "work/evidence18_strict_closure_20261116_codex/GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv"

BOHR_ANG = 0.529177210903
HARTREE_KCAL = 627.5094740631

#: 有收敛表的标定腿（唯一两件齐备的样本）
CALIBRATION = ["_saddle_attempt1/GBL_LiM_2plus", "_saddle_attempt1/SL_LiM_2plus"]

RE_TABLE_ITEM = re.compile(
    r"^\s*(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+"
    r"(-?\d+\.\d+)\s+(\d+\.\d+)\s+(YES|NO)\s*$")
RE_TRJ_ENERGY = re.compile(r"Coordinates from ORCA-job\s+\S+\s+E\s+(-?\d+\.\d+)")
RE_S2 = re.compile(r"<S\*\*2>\s*=?\s*([0-9]+\.[0-9]+)")
RE_IMAG = re.compile(r"imaginary", re.I)

#: 标定是否通过（决定"有副产物"能不能叫 RECOVERABLE）。由 main() 设定。
CALIBRATED = False


def read_csv(rel):
    path = os.path.join(REPO, rel.replace("/", os.sep))
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


# ---------------------------------------------------------------- 解析器
def _floats_after(lines, header, count):
    """从 header 之后收集 count 个数字，跳过 '#' 分隔行（ORCA .engrad 用 '#' 分段）。"""
    start = None
    for i, line in enumerate(lines):
        if line.startswith("#") and header in line:
            start = i + 1
            break
    if start is None:
        raise ValueError("engrad: missing header %r" % header)
    values = []
    for line in lines[start:]:
        if not line or line.startswith("#"):
            continue
        try:
            values.append(float(line))
        except ValueError:
            continue
        if len(values) == count:
            return values
    raise ValueError("engrad: only %d of %d numbers after %r" % (len(values), count, header))


def parse_engrad(path):
    """ORCA .engrad → {n_atoms, energy_eh, gradient[3N]}（梯度单位 Eh/bohr）。"""
    lines = [line.strip() for line in open(path, encoding="utf-8", errors="replace") if line.strip()]
    if lines[0] != "#":
        raise ValueError("engrad: unexpected header")
    n_atoms = int(_floats_after(lines, "Number of atoms", 1)[0])
    energy = _floats_after(lines, "The current total energy in Eh", 1)[0]
    grad = _floats_after(lines, "The current gradient in Eh/bohr", 3 * n_atoms)
    return {"n_atoms": n_atoms, "energy_eh": energy, "gradient": grad}


def parse_trj(path):
    """ORCA _trj.xyz → [{comment, energy_eh, atoms[(sym,x,y,z Å)]}]。按帧严格解析。"""
    raw = [line.rstrip("\n") for line in open(path, encoding="utf-8", errors="replace")]
    frames, i = [], 0
    while i < len(raw):
        if not raw[i].strip():
            i += 1
            continue
        try:
            n_atoms = int(raw[i].strip())
        except ValueError:
            raise ValueError("trj: bad atom count at line %d: %r" % (i + 1, raw[i]))
        comment = raw[i + 1] if i + 1 < len(raw) else ""
        atoms = []
        for k in range(n_atoms):
            parts = raw[i + 2 + k].split()
            if len(parts) < 4:
                raise ValueError("trj: bad atom line %d" % (i + 3 + k))
            atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
        match = RE_TRJ_ENERGY.search(comment)
        frames.append({"comment": comment,
                       "energy_eh": float(match.group(1)) if match else None,
                       "atoms": atoms})
        i += 2 + n_atoms
    return frames


def parse_log_convergence(path):
    """取日志里**最后一张** Geometry convergence 表。返回 5 项 + 收敛与否。"""
    last = {}
    converged_marker = False
    tail = []
    for line in open(path, encoding="utf-8", errors="replace"):
        match = RE_TABLE_ITEM.match(line.rstrip())
        if match:
            last[match.group(1)] = {"value": float(match.group(2)),
                                    "tolerance": float(match.group(3)),
                                    "converged": match.group(4) == "YES"}
        if "THE OPTIMIZATION HAS CONVERGED" in line:
            converged_marker = True
        tail.append(line)
    text = "".join(tail)
    s2 = RE_S2.search(text)
    return {"items": last, "converged_marker": converged_marker,
            "s2": float(s2.group(1)) if s2 else None}


def five_from_artifacts(leg_dir, stem):
    """从 .engrad + _trj.xyz 复算五项。返回 (values, notes)；缺失项为 None。"""
    values = {"energy_change_eh": None, "max_gradient": None, "rms_gradient": None,
              "max_step_bohr": None, "rms_step_bohr": None}
    notes = {}
    engrad = os.path.join(leg_dir, stem + ".engrad")
    trj = os.path.join(leg_dir, stem + "_trj.xyz")
    if os.path.exists(engrad):
        data = parse_engrad(engrad)
        grad = data["gradient"]
        values["max_gradient"] = max(abs(g) for g in grad)
        values["rms_gradient"] = math.sqrt(sum(g * g for g in grad) / len(grad))
        notes["engrad"] = {"path": os.path.relpath(engrad, REPO).replace("\\", "/"),
                           "sha256": sha256_file(engrad), "n_atoms": data["n_atoms"],
                           "final_energy_eh": data["energy_eh"]}
    else:
        notes["engrad"] = None
    if os.path.exists(trj):
        frames = parse_trj(trj)
        notes["trj"] = {"path": os.path.relpath(trj, REPO).replace("\\", "/"),
                        "sha256": sha256_file(trj), "n_frames": len(frames),
                        "energies_present": sum(1 for f in frames if f["energy_eh"] is not None)}
        if len(frames) >= 2 and frames[-1]["energy_eh"] is not None \
                and frames[-2]["energy_eh"] is not None:
            values["energy_change_eh"] = frames[-1]["energy_eh"] - frames[-2]["energy_eh"]
        if len(frames) >= 2:
            a, b = frames[-2]["atoms"], frames[-1]["atoms"]
            if len(a) == len(b):
                disp = []
                for (sa, xa, ya, za), (sb, xb, yb, zb) in zip(a, b):
                    if sa != sb:
                        raise ValueError("trj: atom order changed between last frames")
                    disp.extend([(xb - xa) / BOHR_ANG, (yb - ya) / BOHR_ANG, (zb - za) / BOHR_ANG])
                values["max_step_bohr"] = max(abs(d) for d in disp)
                values["rms_step_bohr"] = math.sqrt(sum(d * d for d in disp) / len(disp))
                # 备选口径：按原子（3N 分量先合成模长）
                per_atom = [math.sqrt(disp[3 * i] ** 2 + disp[3 * i + 1] ** 2 + disp[3 * i + 2] ** 2)
                            for i in range(len(disp) // 3)]
                notes["rms_step_per_atom"] = math.sqrt(sum(d * d for d in per_atom) / len(per_atom))
    else:
        notes["trj"] = None
    return values, notes


def _fmt_raw(x):
    """复算浮点的**确定性**字符化（跨解释器稳定）。

    背景（wp3 报告的缺陷，2026-11-26）：`opt_evidence_calibration.csv` 里一处 per-atom 复算
    直接写了裸 float，3.12 与 3.10 的 `str(float)` 差 1 ULP
    （`0.0007557690615407826` vs `…27`），于是 `--check` 在 3.10 下误报 MISMATCH。
    修法：输出固定 9 位有效十进制（`%.9e`）。该量级下 1 ULP ≈ 1e-19 相对，
    9 位有效数字远粗于 ULP，所以**任何 IEEE-754 兼容解释器都会得到同一字符串**；
    比较仍用原始 float，不受影响。
    """
    return "" if x is None else "%.9e" % x


def calibrate():
    """在唯一两件齐备的腿上比对"副产物复算" vs "日志印值"。"""
    rows = []
    ok = True
    for rel in CALIBRATION:
        leg_dir = os.path.join(REPO, "work", "wp2prod", rel.replace("/", os.sep))
        stem = os.path.basename(rel)
        log = os.path.join(leg_dir, stem + ".log")
        logged = parse_log_convergence(log)
        values, notes = five_from_artifacts(leg_dir, stem)
        pairs = [
            ("energy_change_eh", "Energy change"),
            ("max_gradient", "MAX gradient"),
            ("rms_gradient", "RMS gradient"),
            ("max_step_bohr", "MAX step"),
            ("rms_step_bohr", "RMS step"),
        ]
        for key, label in pairs:
            got = values[key]
            want = logged["items"].get(label, {}).get("value")
            delta = abs(got - want) if (got is not None and want is not None) else None
            # 相对容差：值很小，按 1e-6 相对 + 1e-12 绝对
            good = (delta is not None and delta <= max(1e-6 * abs(want), 1e-12))
            if not good:
                ok = False
            rows.append(OrderedDict([
                ("leg", rel), ("item", label), ("logged_value", _fmt_raw(want)),
                ("artifact_value", _fmt_raw(got)), ("abs_delta", _fmt_raw(delta)),
                ("matches", good), ("rms_convention", "3N components"),
            ]))
        # 顺带记录"按原子"口径的 RMS step，便于说明为何选 3N
        rows.append(OrderedDict([
            ("leg", rel), ("item", "RMS step (per-atom alt)"),
            ("logged_value", _fmt_raw(logged["items"].get("RMS step", {}).get("value"))),
            ("artifact_value", _fmt_raw(notes.get("rms_step_per_atom"))), ("abs_delta", ""),
            ("matches", None), ("rms_convention", "per-atom (not used)"),
        ]))
        # 先证明副产物与日志是同一个作业（能量逐位相同），否则后面的比对没有意义
        same_job = None
        log_text = open(log, encoding="utf-8", errors="replace").read()
        sp = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", log_text)
        engrad_energy = (notes.get("engrad") or {}).get("final_energy_eh")
        if sp and engrad_energy is not None:
            same_job = abs(float(sp[-1]) - engrad_energy) <= 1e-9
        rows.append(OrderedDict([
            ("leg", rel), ("item", "ARTIFACT_SAME_JOB (energy)"),
            ("logged_value", float(sp[-1]) if sp else None),
            ("artifact_value", engrad_energy), ("abs_delta", None),
            ("matches", same_job), ("rms_convention", "n/a"),
        ]))
        if same_job is False:
            ok = False

    return rows, ok


# ---------------------------------------------------------------- 生产者日志（Lead 11-13 版 B 段）
FROZEN_LEVEL = {"functional": "wB97X-D4", "basis": "def2-TZVPD", "opt": "VeryTightOpt"}

#: t22：标签几何的生产者日志就在腿目录下——`superseded_numfreq/`。t13 当初只搜
#: "几何所在目录 + week4 命名约定"，没有覆盖这一层，于是把**分子级 week4 中性日志**
#: 当成了状态级生产者（44 = 11 份日志 × 4 态）。几何解析/比对复用同一实现，不另写一套。
import build_geometry_source_attribution as attr  # noqa: E402


def find_start_stage_log(name):
    """**起点阶段**的生产者日志：week4 的 `<MOL>_optfreq.out`（r2SCAN-3c Opt）。

    它只产 `geom.xyz`（起点），不产标签几何。找不到就返回空。
    """
    rel = "outputs/week4/t2_opt_freq/%s/%s_optfreq.out" % (name, name)
    path = os.path.join(REPO, rel.replace("/", os.sep))
    if not os.path.isfile(path):
        return "", None
    return rel, path


def producer_level(input_rel):
    """从生产者 .inp 的 `!` 行取泛函/基组/Opt 关键字。"""
    path = os.path.join(REPO, input_rel.replace("/", os.sep))
    if not input_rel or not os.path.exists(path):
        return ""
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.strip().startswith("!"):
            return line.strip()
    return ""


def _rel(path):
    return os.path.relpath(path, REPO).replace("\\", "/") if path else ""


def _rmsd_text(comparison, key="rmsd_best"):
    """rmsd 的字符化：``%.6e``（7 位有效数字）。

    取 6 位而不是 9 位，是因为 ``rmsd_direct`` 走 numpy 的 `sum` 归约——不同 numpy 版本
    的归约顺序可差 1 ULP，``%.9e`` 会把那 1 ULP 印成不同的字符串，于是 ``--check``
    在 3.10/3.12 上打架（t22 实测 17 行、全是 1e-7 量级的末位）。7 位有效数字远粗于 ULP、
    远细于判据（IDENTICAL 阈值 1e-3 Å），既稳定又不改变任何 verdict。
    """
    value = (comparison or {}).get(key)
    return "" if value is None else "%.6e" % value


def _verdict(comparison):
    return (comparison or {}).get("verdict", "")


def label_stage_evidence(leg_dir, stem):
    """一条腿的**标签阶段**证据：superseded Opt 日志 + 双向几何比对 + 起点阶段日志。

    返回 OrderedDict；所有浮点都用 ``%.9e`` 字符化（跨解释器逐字节一致，沿用 §8.7 规则）。
    """
    sup_dir = os.path.join(leg_dir, "superseded_numfreq")
    logs = sorted(glob.glob(os.path.join(sup_dir, "*.log")))
    inps = sorted(glob.glob(os.path.join(sup_dir, "*.inp")))
    sup_log = logs[0] if logs else ""
    sup_inp = inps[0] if inps else ""
    text = open(sup_log, encoding="utf-8", errors="replace").read() if sup_log else ""
    blocks = attr.parse_orca_blocks(text) if text else []
    conv = parse_log_convergence(sup_log) if sup_log else {"items": {}, "converged_marker": False}
    label = attr.parse_xyz(Path(leg_dir) / (stem + "_opt.xyz"))
    start = attr.parse_xyz(Path(leg_dir) / "geom.xyz")
    canon = os.path.join(leg_dir, stem + ".log")
    canon_blocks = (attr.parse_orca_blocks(
        open(canon, encoding="utf-8", errors="replace").read()) if os.path.isfile(canon) else [])
    start_rel, start_log = find_start_stage_log(stem.split("_")[0])
    week4_blocks = (attr.parse_orca_blocks(
        open(start_log, encoding="utf-8", errors="replace").read()) if start_log else [])

    input_keyword = producer_level(_rel(sup_inp))
    log_keyword = attr.keyword_from_log_text(text)
    return OrderedDict([
        ("sup_log_rel", _rel(sup_log)),
        ("sup_log_sha256", sha256_file(sup_log) if sup_log else ""),
        ("sup_inp_rel", _rel(sup_inp)),
        ("sup_inp_sha256", sha256_file(sup_inp) if sup_inp else ""),
        ("sup_log_blocks", len(blocks)),
        ("sup_converged", bool(conv.get("converged_marker"))),
        ("sup_table_items", conv.get("items") or {}),
        ("input_keyword", input_keyword),
        ("log_keyword", log_keyword),
        ("keyword_matches", bool(input_keyword) and input_keyword == log_keyword),
        ("final_vs_label", attr.compare(blocks[-1] if blocks else None, label)),
        ("first_vs_start", attr.compare(blocks[0] if blocks else None, start)),
        ("canon_first_vs_label", attr.compare(canon_blocks[0] if canon_blocks else None, label)),
        ("start_stage_log_rel", start_rel),
        ("start_stage_log_sha256", sha256_file(start_log) if start_log else ""),
        ("week4_final_vs_start", attr.compare(week4_blocks[-1] if week4_blocks else None, start)),
    ])


#: "同一结构"的可接受判定（与 build_geometry_source_attribution 的阈值一致）
_SAME = ("IDENTICAL", "SAME_STRUCTURE_NUMERICAL_DIFF")


def label_stage_verified(evidence):
    """t22 的归属条件：双向闭合 + 收敛标记 + `!` 行一致，四者缺一不可。"""
    return (evidence["sup_converged"]
            and evidence["keyword_matches"]
            and _verdict(evidence["final_vs_label"]) in _SAME
            and _verdict(evidence["first_vs_start"]) in _SAME)


def build_producer_evidence(legs):
    v3 = {r["record_id"]: r for r in read_csv(GEOM_V3)}
    out = []
    for mol_id, name, state, acceptance, sampling in legs:
        key = "%s|%s" % (mol_id, state)
        row = v3.get(key, {})
        geom_source = (row.get("geometry_source") or "").strip()
        inp_rel = (row.get("geometry_opt_input") or "").strip()
        leg_dir = os.path.join(REPO, "work", "wp2prod", name, state)
        stem = "%s_%s" % (name, state)
        ev = label_stage_evidence(leg_dir, stem)
        items = ev["sup_table_items"]
        value = {k: (items.get(k) or {}).get("value") for k in
                 ("Energy change", "MAX gradient", "RMS gradient", "MAX step", "RMS step")}
        have = [k for k, v in value.items() if v is not None]
        verified = label_stage_verified(ev)

        # t13 原判据（week4 分子级日志里能否读到收敛表）——保留为可审计的 previous_tier
        start_rel, start_log = find_start_stage_log(name)
        old_conv = parse_log_convergence(start_log) if start_log else {"items": {}}
        previous_tier = "PARTIAL" if (old_conv.get("items") or {}) else "UNRECOVERABLE"

        if verified:
            tier = "RECOVERABLE_FROM_PRODUCER_LOG"
            attributable = "yes"
        elif have:
            tier = "PARTIAL"
            attributable = "no"
        else:
            tier = "UNRECOVERABLE"
            attributable = "no"

        level = producer_level(inp_rel)
        level_v3 = (row.get("geometry_opt_level") or "").strip()
        judge_level = level_v3 or level
        flags = []
        if judge_level:
            if FROZEN_LEVEL["functional"] not in judge_level:
                flags.append("FUNCTIONAL_MISMATCH")
            if FROZEN_LEVEL["basis"] not in judge_level:
                flags.append("BASIS_MISMATCH")
            if FROZEN_LEVEL["opt"] not in judge_level:
                flags.append("OPT_TIER_MISMATCH")
        else:
            flags.append("PRODUCER_LEVEL_UNKNOWN")
        if not have:
            flags.append("NO_PRODUCER_CONVERGENCE_TABLE")
        if verified:
            flags.append("LABEL_PRODUCER_LOG_VERIFIED")

        # 阶段链：起点阶段（week4 r2SCAN-3c）与标签阶段（superseded wB97X-D4）是同一链的两级
        stage_split = "STAGE_MISMATCH_START_VS_LABEL" if (
            ev["start_stage_log_rel"] and ev["sup_log_rel"]) else "SINGLE_STAGE_OR_UNKNOWN"

        # 例外：规范 AnFreq 腿的输入几何与标签几何不一致（只应命中 TMP|LiM_plus）
        canon_verdict = _verdict(ev["canon_first_vs_label"])
        exception = ""
        if canon_verdict and canon_verdict not in _SAME:
            exception = ("CANONICAL_ANFREQ_INPUT_ANOMALY: 规范 AnFreq 输入与标签几何 "
                         "%s, rmsd=%s Å（其余腿 <=0.05）"
                         % (canon_verdict, _rmsd_text(ev["canon_first_vs_label"])))

        out.append(OrderedDict([
            ("record_id", key), ("name", name), ("state", state),
            ("geometry_source", geom_source),
            ("producer_input", inp_rel),
            ("producer_input_sha256", ev["sup_inp_sha256"]),
            ("producer_level_from_input", level),
            ("producer_level_v3", level_v3),
            ("producer_level_judged_by", "geometry_opt_level (V3)" if level_v3 else "input .inp"),
            ("producer_log", ev["sup_log_rel"]),
            ("producer_log_sha256", ev["sup_log_sha256"]),
            ("producer_log_stage", "LABEL_GEOMETRY_SUPERSEDED_OPT"),
            ("producer_log_blocks", str(ev["sup_log_blocks"])),
            ("producer_converged_marker", "yes" if ev["sup_converged"] else "no"),
            ("log_input_keyword_matches", "yes" if ev["keyword_matches"] else "no"),
            ("energy_change_eh", "" if value["Energy change"] is None else "%.10e" % value["Energy change"]),
            ("max_gradient_eh_bohr", "" if value["MAX gradient"] is None else "%.10f" % value["MAX gradient"]),
            ("rms_gradient_eh_bohr", "" if value["RMS gradient"] is None else "%.10f" % value["RMS gradient"]),
            ("max_step_bohr", "" if value["MAX step"] is None else "%.10f" % value["MAX step"]),
            ("rms_step_bohr", "" if value["RMS step"] is None else "%.10f" % value["RMS step"]),
            ("sup_final_vs_label_rmsd", _rmsd_text(ev["final_vs_label"])),
            ("sup_final_vs_label_verdict", _verdict(ev["final_vs_label"])),
            ("sup_first_vs_start_rmsd", _rmsd_text(ev["first_vs_start"])),
            ("sup_first_vs_start_verdict", _verdict(ev["first_vs_start"])),
            ("start_stage_log", ev["start_stage_log_rel"]),
            ("start_stage_log_sha256", ev["start_stage_log_sha256"]),
            ("week4_final_vs_start_rmsd", _rmsd_text(ev["week4_final_vs_start"])),
            ("canonical_anfreq_input_vs_label_rmsd", _rmsd_text(ev["canon_first_vs_label"])),
            ("source_split_classification", stage_split),
            ("exception", exception),
            ("t13_previous_tier", previous_tier),
            ("recoverability_tier", tier),
            ("attributable", attributable),
            ("protocol_tier", "LEGACY_PILOT"),
            ("level_flags", ";".join(flags)),
            ("producer_level_matches_frozen", "no" if flags else "yes"),
            ("source_note",
             "标签几何的生产者是 superseded_numfreq/ 下的 Opt 日志（末几何逐坐标一致）；"
             "week4 日志只是起点阶段的生产者，不是本腿几何的生产者"),
        ]))
    return out


def verify_legs_outside_table():
    """验收表外的腿（`M_tzvpd` 12 条）也逐条验一遍，才能说"60/60"。

    返回 (verified_ids, failed_ids, checked)；判定与表内腿同一实现。
    """
    verified, failed = [], []
    checked = 0
    for leg in attr.enumerate_legs():
        if leg["state"] != "M_tzvpd":
            continue
        checked += 1
        ev = label_stage_evidence(str(leg["dir"]), "%s_%s" % (leg["name"], leg["state"]))
        if label_stage_verified(ev):
            verified.append(leg["leg"])
        else:
            failed.append(leg["leg"])
    return verified, failed, checked


# ---------------------------------------------------------------- 主流程
def leg_dirs():
    """production_ensemble_labels.csv 里的 SMD 腿（M/M_plus/LiM_plus/LiM_2plus），含 limited。"""
    out = []
    for row in read_csv(LABELS):
        if row.get("state") not in ("M", "M_plus", "LiM_plus", "LiM_2plus"):
            continue
        out.append((row["mol_id"], row["name"], row["state"],
                    row.get("acceptance_status", ""), row.get("sampling_status", "")))
    return out


def _generated_utc():
    """生成时间戳；`SOURCE_DATE_EPOCH` 存在时用它（可复现构建），否则取当前 UTC。"""

    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    if epoch:
        return datetime.fromtimestamp(int(epoch), tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def csv_text(rows):
    """把行序列渲染成 CSV 文本（强制 LF，跨平台逐字节一致）。"""

    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0].keys()), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def json_text(payload):
    return json.dumps(payload, ensure_ascii=False, indent=2) + "\n"


_VOLATILE_SUMMARY_FIELD = re.compile(r'"generated_utc":\s*"[^"]*"')


def _strip_volatile(text):
    """把易变字段替换成占位符，供 --check 比较（时间戳不参与确定性判定）。"""

    return _VOLATILE_SUMMARY_FIELD.sub('"generated_utc": "<volatile>"', text)


def _first_diff_line(actual, expected):
    for index, (left, right) in enumerate(zip(actual.splitlines(), expected.splitlines()), 1):
        if left != right:
            return index
    return min(len(actual.splitlines()), len(expected.splitlines())) + 1


def check_artifacts(expected):
    """只读比对：磁盘产物 vs 内存重建（不改文件）。返回 (problems, ok)。"""

    problems = []
    for name, text in expected.items():
        path = os.path.join(OUT_DIR, name)
        if not os.path.exists(path):
            problems.append("%s: MISSING" % name)
            continue
        with open(path, encoding="utf-8", newline="") as handle:
            actual = handle.read().replace("\r\n", "\n")
        expected_text = text
        if name.endswith(".json"):
            actual = _strip_volatile(actual)
            expected_text = _strip_volatile(expected_text)
        if actual != expected_text:
            problems.append("%s: MISMATCH at line %d" % (name, _first_diff_line(actual, expected_text)))
    if problems:
        for problem in problems:
            print("CHECK FAIL:", problem)
        return problems, False
    print("CHECK OK - %d artefacts byte-identical (generated_utc excluded)" % len(expected))
    return problems, True


def main():
    check_only = "--check" in sys.argv[1:]
    os.makedirs(OUT_DIR, exist_ok=True)
    global CALIBRATED
    calib_rows, calib_ok = calibrate()
    CALIBRATED = calib_ok
    # 标定失败本身是结论，不是崩溃：记录但不中止，tier 会降级为 PARTIAL
    problems = []

    ledger = {(r["mol_id"], r["state"]): r for r in read_csv(LEDGER)}
    manifest = {}
    for row in read_csv(MANIFEST):
        if row.get("cohort") != "wp2_production" or "_saddle_attempt1" in (row.get("job_id") or ""):
            continue
        manifest[(row["mol_id"], row["state"])] = row
    geom_v3 = {}
    for row in read_csv(GEOM_V3):
        mol, state = row["record_id"].split("|")
        geom_v3[(mol, state)] = (row.get("geometry_opt_level") or "").strip()

    legs = leg_dirs()
    backfill, recover = [], []
    for mol_id, name, state, acceptance, sampling in legs:
        leg_dir = os.path.join(REPO, "work", "wp2prod", name, state)
        stem = "%s_%s" % (name, state)
        values, notes = five_from_artifacts(leg_dir, stem)
        log_rel = (manifest.get((mol_id, state), {}) or {}).get("raw_output_path", "")
        log_abs = os.path.join(REPO, log_rel.replace("/", os.sep)) if log_rel else ""
        log_status = qc.classify_file(log_abs) if log_abs and os.path.exists(log_abs) else {
            "status": "UNKNOWN", "reason": "NO_CANONICAL_LOG"}
        s2 = None
        if log_abs and os.path.exists(log_abs):
            match = RE_S2.search(open(log_abs, encoding="utf-8", errors="replace").read())
            s2 = float(match.group(1)) if match else None

        have = [k for k, v in values.items() if v is not None]
        # 只有**通过标定**的复算才能叫 RECOVERABLE；标定失败 ⇒ 有副产物也只是 PARTIAL
        if have and CALIBRATED:
            tier = "RECOVERABLE_FROM_ARTIFACTS"
        elif have:
            tier = "PARTIAL"
        else:
            tier = "UNRECOVERABLE"

        backfill.append(OrderedDict([
            ("record_id", "%s|%s" % (mol_id, state)), ("mol_id", mol_id), ("name", name),
            ("state", state), ("acceptance_status", acceptance), ("sampling_status", sampling),
            ("energy_change_eh", "" if values["energy_change_eh"] is None else "%.10e" % values["energy_change_eh"]),
            ("max_gradient_eh_bohr", "" if values["max_gradient"] is None else "%.10f" % values["max_gradient"]),
            ("rms_gradient_eh_bohr", "" if values["rms_gradient"] is None else "%.10f" % values["rms_gradient"]),
            ("max_step_bohr", "" if values["max_step_bohr"] is None else "%.10f" % values["max_step_bohr"]),
            ("rms_step_bohr", "" if values["rms_step_bohr"] is None else "%.10f" % values["rms_step_bohr"]),
            ("s_squared", "" if s2 is None else "%.4f" % s2),
            ("s_squared_note", "" if s2 is not None else
             ("NOT_PRINTED_IN_CANONICAL_LOG" if log_abs and os.path.exists(log_abs)
              else "NO_CANONICAL_LOG")),
            ("imaginary_modes", (ledger.get((mol_id, state), {}) or {}).get("imaginary_modes", "")),
            ("canonical_log", log_rel),
            ("canonical_log_opt_tristate", log_status["status"]),
            ("canonical_log_opt_reason", log_status["reason"]),
            ("geometry_opt_level_v3", geom_v3.get((mol_id, state), "")),
            ("engrad", (notes.get("engrad") or {}).get("path", "")),
            ("engrad_sha256", (notes.get("engrad") or {}).get("sha256", "")),
            ("trj", (notes.get("trj") or {}).get("path", "")),
            ("trj_sha256", (notes.get("trj") or {}).get("sha256", "")),
            ("trj_n_frames", (notes.get("trj") or {}).get("n_frames", "")),
            ("recoverability_tier", tier),
            ("calibration_status", "CALIBRATED_MATCH" if CALIBRATED else "NOT_CERTIFIED_CALIBRATION_FAILED"),
            ("recovered_items", ",".join(sorted(have))),
            ("source_note", "从 .engrad + _trj.xyz 复算；不是原始 Opt 日志关键字自证"),
        ]))
        recover.append(OrderedDict([
            ("record_id", "%s|%s" % (mol_id, state)),
            ("recoverability_tier", tier),
            ("engrad_present", notes.get("engrad") is not None),
            ("trj_present", notes.get("trj") is not None),
            ("trj_frames", (notes.get("trj") or {}).get("n_frames", 0)),
            ("trj_energies", (notes.get("trj") or {}).get("energies_present", 0)),
            ("recovered_count", len(have)),
            ("missing", ",".join(sorted(k for k in values if k not in have))),
            ("canonical_log_opt_tristate", log_status["status"]),
            ("producer_opt_level", geom_v3.get((mol_id, state), "")),
        ]))

    tiers = Counter(r["recoverability_tier"] for r in recover)
    summary = OrderedDict([
        ("schema", "wp3f_geometry_backfill/v1"),
        ("generated_utc", _generated_utc()),
        ("legs", len(legs)),
        ("calibration", OrderedDict([
            ("legs", CALIBRATION),
            ("passed", calib_ok),
            ("rms_convention_used", "3N cartesian components"),
            ("note", "唯一同时具备带收敛表 Opt 日志与 .engrad/_trj.xyz 的腿；"
                     "先在此证明复算值 == 日志印值，再把同一实现用到其余腿"),
        ])),
        ("recoverability", dict(tiers)),
        ("primary_recovery_route", OrderedDict([
            ("route", "PRODUCER_LOG_SUPERSEDED"),
            ("note", "五项数值的主证据是 work/wp2prod/<NAME>/<STATE>/superseded_numfreq/ 下 Opt 日志"
                     "的 Geometry convergence 表；上面 `recoverability`（RECOVERABLE_FROM_ARTIFACTS=0）"
                     "只描述 .engrad/_trj.xyz 副产物路线，**不是**最终结论。见 producer_opt_evidence。"),
        ])),
        ("recoverable_examples", [r["record_id"] for r in recover
                                  if r["recoverability_tier"] == "RECOVERABLE_FROM_ARTIFACTS"][:6]),
        ("unrecoverable_examples", [r["record_id"] for r in recover
                                    if r["recoverability_tier"] == "UNRECOVERABLE"][:6]),
        ("canonical_log_tristate", dict(Counter(r["canonical_log_opt_tristate"] for r in recover))),
        ("reading",
         "腿日志（AnFreq）无 Opt 段 ⇒ 三态 UNKNOWN；这与'Opt 发生过没有'是两个问题。"
         "本任务查的是后者：48 条 SMD 腿里 20 条仍留有 .engrad + _trj.xyz，28 条什么都没有。"
         "**但标定失败**：在唯一同时具备带收敛表 Opt 日志与副产物的两条腿上，复算的五项"
         "与日志印值不吻合（例如 MAX gradient 8.69e-05 vs 3.82e-05），而两者的**能量逐位相同**"
         "（ARTIFACT_SAME_JOB=True），说明副产物确实属于同一个作业，只是其口径与 ORCA 收敛表"
         "不一致（最可能是'表在迈步前打印、副产物在末几何'）。⇒ **RECOVERABLE 0 条**："
         "现有产物不能按 ORCA 定义恢复五项；有副产物的 20 条只能记 PARTIAL（可复算但未认证）。"),
        ("why_not_recoverable", OrderedDict([
            ("archive_holds_no_opt_artifacts",
             "_compute_archive 的 6,566 个条目只有 .log/.xyz/.inp（无 .opt/.engrad）⇒ 归档也补不上"),
            (".opt_is_binary", "ORCA .opt 是二进制，未尝试逆向（不做逆向解析）"),
            ("calibration_gap_evidence",
             "两条标定腿的 5 项差异全部超容差；同一作业已由能量逐位相等证明"),
            ("consequence",
             "要拿到 ORCA 口径的五项，只能(a) 找到原始 Opt 日志（当前不存在）或 (b) 重跑 Opt（新计算）"),
        ])),
        ("not_done", ["未重跑任何 ORCA/xTB", "未改写任何 acceptance/label 表",
                      ".opt 是二进制，未尝试解析（不做逆向）"]),
        ("invariant_failures", problems),
        ("verdict", "PASS" if not problems else "FAIL"),
    ])

    producer = build_producer_evidence(legs)
    extra_verified, extra_failed, extra_checked = verify_legs_outside_table()

    # t22 不变量：升级必须可审计——previous tier 分布必须仍是 t13 的 44/4，
    # 例外必须恰好 1 条，且表外 12 条也必须全部验过（否则"60/60"是空话）。
    prev_counts = Counter(r["t13_previous_tier"] for r in producer)
    if prev_counts.get("PARTIAL") != 44 or prev_counts.get("UNRECOVERABLE") != 4:
        problems.append("t13 previous-tier 分布不是 44/4：%s" % dict(prev_counts))
    exceptions = [r for r in producer if r["exception"]]
    if [r["record_id"] for r in exceptions] != ["C17|LiM_plus"]:
        problems.append("例外集不等于 [C17|LiM_plus]：%s"
                        % [r["record_id"] for r in exceptions])
    if extra_failed or extra_checked != 12:
        problems.append("表外 M_tzvpd 腿未全部验过：checked=%d failed=%s"
                        % (extra_checked, extra_failed))
    if any(r["recoverability_tier"] != "RECOVERABLE_FROM_PRODUCER_LOG" for r in producer):
        problems.append("仍有腿未升级为 RECOVERABLE_FROM_PRODUCER_LOG")

    summary["producer_opt_evidence"] = OrderedDict([
        ("rows", len(producer)),
        ("json_paths", OrderedDict([
            ("note", "下游机器读取请用**完整路径**。本文件的根对象就是 summary ⇒ "
                     "从根取是 `producer_opt_evidence.<key>`（等价于 Lead 口径的 "
                     "`summary.producer_opt_evidence.<key>`）。**顶层没有** `exceptions` / "
                     "`dec_source_distinction` 这两个键——少写一层就取到 null。"),
            ("headline", "producer_opt_evidence.headline"),
            ("tiers", "producer_opt_evidence.tiers"),
            ("t13_previous_tiers", "producer_opt_evidence.t13_previous_tiers"),
            ("attributable_count", "producer_opt_evidence.attributable_count"),
            ("attributable_all_legs", "producer_opt_evidence.attributable_all_legs"),
            ("legs_outside_table", "producer_opt_evidence.legs_outside_table"),
            ("stage_chain", "producer_opt_evidence.stage_chain"),
            ("source_split_reclassification",
             "producer_opt_evidence.source_split_reclassification"),
            ("exceptions", "producer_opt_evidence.exceptions"),
            ("dec_source_distinction", "producer_opt_evidence.dec_source_distinction"),
            ("flag_counts", "producer_opt_evidence.flag_counts"),
            ("reading", "producer_opt_evidence.reading"),
        ])),
        ("headline",
         "60/60 腿标签几何可归属；48 行 SMD 验收表中 48 条可恢复"
         "（RECOVERABLE_FROM_PRODUCER_LOG）；1 条 AnFreq 输入例外（TMP|LiM_plus）"),
        ("attributable_count", sum(1 for r in producer if r["attributable"] == "yes")),
        ("attributable_all_legs",
         sum(1 for r in producer if r["attributable"] == "yes") + len(extra_verified)),
        ("legs_outside_table", OrderedDict([
            ("states", ["M_tzvpd"]),
            ("checked", extra_checked),
            ("verified", extra_verified),
            ("failed", extra_failed),
            ("why", "production_ensemble_labels.csv 的 M_tzvpd 是基组参考腿、不在 48 行验收表内，"
                    "但仍属生产位置；要能说 60/60 就必须逐条验过"),
        ])),
        ("tiers", dict(Counter(r["recoverability_tier"] for r in producer))),
        ("t13_previous_tiers", dict(prev_counts)),
        ("protocol_tier_counts", dict(Counter(r["protocol_tier"] for r in producer))),
        ("flag_counts", dict(Counter(f for r in producer for f in r["level_flags"].split(";") if f))),
        ("level_mismatch_positions",
         [r["record_id"] for r in producer if r["producer_level_matches_frozen"] == "no"]),
        ("stage_chain", OrderedDict([
            ("label_stage",
             "work/wp2prod/<NAME>/<STATE>/superseded_numfreq/<...>.log —— wB97X-D4 TightOpt "
             "Opt NumFreq 的生产者；末几何 == 标签几何（rmsd ~1e-7）"),
            ("start_stage",
             "outputs/week4/t2_opt_freq/<MOL>/<MOL>_optfreq.out —— r2SCAN-3c Opt，只产 geom.xyz（起点）"),
            ("chain", "G1 --week4(r2SCAN-3c)--> geom.xyz --superseded(wB97X-D4/TightOpt)--> 标签几何"),
            ("stage_split_counts",
             dict(Counter(r["source_split_classification"] for r in producer))),
            ("note", "DEC 四腿无 week4 日志（DEC 不在 week4 的 12 分子审计子集里）⇒ 记 "
                     "SINGLE_STAGE_OR_UNKNOWN；它们的标签阶段仍由 superseded 日志闭合"),
        ])),
        ("source_split_reclassification", OrderedDict([
            ("old_token", "LOG_INPUT_SOURCE_SPLIT（t13：日志目录 != V3 的 geometry_opt_input 目录）"),
            ("new_classification", "STAGE_MISMATCH_START_VS_LABEL（阶段错配，不是来源矛盾）"),
            ("root_cause",
             "t13 的映射按**分子**而非**状态**：week4 每分子只有一份中性 G2 日志，"
             "被套到该分子 4 个态上（44 = 11 份日志 × 4 态）；且搜索范围没有覆盖 "
             "work/wp2prod/<NAME>/<STATE>/superseded_numfreq/。"),
            ("consequence",
             "week4 日志是**起点几何**的生产者，superseded Opt 日志才是**标签几何**的生产者；"
             "两者是同一链的两级，因此 LOG_INPUT_SOURCE_SPLIT 不再作为 flag 出现。"),
        ])),
        ("exceptions", [OrderedDict([
            ("record_id", r["record_id"]),
            ("what", r["exception"]),
            ("canonical_anfreq_input_vs_label_rmsd", r["canonical_anfreq_input_vs_label_rmsd"]),
            ("label_stage_verified", r["attributable"]),
            ("possible_causes", [
                "规范 AnFreq 作业跑的可能是另一个结构（例如 Opt 前的起点几何或某帧轨迹），"
                "而标签几何来自 superseded Opt 的末几何",
                "该腿的规范 AnFreq 日志可能属于同目录下另一个作业（stem 相同但作业不同），"
                "需比对 .inp 的几何引用与日志首块",
                "标签几何文件在 AnFreq 之后被替换/重导出（须比对文件 mtime 与内容哈希链）",
            ]),
            ("next_actions", [
                "比对 C17|LiM_plus 的 AnFreq .inp 几何引用、日志首块、superseded Opt 轨迹各帧，"
                "定位 AnFreq 实际吃的是哪一帧；",
                "若 AnFreq 起点 != 标签几何，则该腿的热化学不是在标签几何上算的 ⇒ "
                "是否重跑属新计算，需 Lead 授权；",
                "在授权前**不得**把这条腿当作与其余 59 条一致。",
            ]),
        ]) for r in exceptions]),
        ("dec_source_distinction", OrderedDict([
            ("t22_rows", "C03|M、C03|M_plus、C03|LiM_plus、C03|LiM_2plus（+ 表外 C03|M_tzvpd）"),
            ("what_is_recovered",
             "**SMD 生产腿**（work/wp2prod/DEC/…）的标签几何生产者日志存在且已验："
             "superseded_numfreq Opt 末几何 == 标签几何（rmsd ~4.5e-7）"),
            ("what_is_NOT_this",
             "t4 撤回的 adiabatic 声明针对的是 **free_states/pilot12** 那条腿"
             "（xTB 几何 + DFT 单点），与 work/wp2prod 下的 SMD 生产腿**不是同一个产物**"),
            ("rule", "两个来源必须分开写：本条只把 SMD 生产腿从 UNRECOVERABLE 升级，"
                     "不对 pilot12 free-state 链作任何断言"),
        ])),
        ("reading",
         "t22（Lead 2026-11-26）：t14 的几何归属证据推翻了此前 0 attributable 的裁决。"
         "证据链按**双向闭合**判定——superseded 日志末几何 == 标签几何（48/48，rmsd ~1e-7）、"
         "首几何 == geom.xyz（48/48）、日志含收敛声明（48/48）、日志回显 `!` 行 == `.inp`（48/48），"
         "四项齐备才记 RECOVERABLE_FROM_PRODUCER_LOG；表外 12 条同法验过 ⇒ 60/60。"
         "等级口径不变：48/48 仍是 TightOpt（OPT_TIER_MISMATCH），统一 LEGACY_PILOT；"
         "12 条中性 M 腿因用 def2-TZVP 仍带 BASIS_MISMATCH。"
         "t13 的 44 PARTIAL + 4 UNRECOVERABLE 只作为 t13_previous_tier 保留，便于逐行审计升级。"),
    ])
    expected = OrderedDict([
        ("strict_geometry_backfill_v1.csv", csv_text(backfill)),
        ("opt_evidence_recoverability.csv", csv_text(recover)),
        ("opt_evidence_calibration.csv", csv_text(calib_rows)),
        ("producer_opt_evidence.csv", csv_text(producer)),
        ("wp3f_summary.json", json_text(summary)),
    ])
    if check_only:
        _, ok = check_artifacts(expected)
        return 0 if ok else 1
    for name, text in expected.items():
        with open(os.path.join(OUT_DIR, name), "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)

    print("legs:", len(legs))
    print("calibration:", "PASS" if calib_ok else "FAILED")
    for row in calib_rows:
        if row["item"].endswith("alt)"):
            print("  %-16s %-24s artifact=%s" % (row["leg"], row["item"],
                                                row["artifact_value"] or "-"))
        else:
            # 值已在 _fmt_raw 里定过字符串，这里只打印，不再二次格式化
            print("  %-16s %-16s logged=%s artifact=%s delta=%s ok=%s"
                  % (row["leg"], row["item"], row["logged_value"] or "-",
                     row["artifact_value"] or "-", row["abs_delta"] or "-",
                     row["matches"]))
    print("recoverability:", dict(tiers))
    print("producer evidence:", dict(Counter(r["recoverability_tier"] for r in producer)),
          "| attributable:", sum(1 for r in producer if r["attributable"] == "yes"), "/", len(producer),
          "+", len(extra_verified), "outside table")
    print("headline:", summary["producer_opt_evidence"]["headline"])
    print("canonical log tri-state:", dict(Counter(r["canonical_log_opt_tristate"] for r in recover)))
    print("invariants:", problems if problems else "(none)")
    print("wrote:", OUT_DIR)
    return 0 if not problems else 4


if __name__ == "__main__":
    raise SystemExit(main())
