#!/usr/bin/env python3
"""构建 catalog/：计算的「通讯录」。

真实文件一律不动；只生成索引与导航视图。

设计（用户 2026-12-10 审定）：
* 复杂编号（job_id / package / manifest row / sha）继续当身份证；
* catalog 当通讯录：calc_key 稳定逻辑名 + alias 人类短名 + raw_ref/ledger_ref 指向真身；
* views/** 是可重建的视图，随便删；
* 无目标的 alias 不允许存在（tests/test_catalog.py 守卫）。

输出：
  catalog/index.csv   catalog/index.json   catalog/aliases.csv
  catalog/views/by_molecule/*.md  by_state/*.md  by_method/*.md
  catalog/views/by_status/*.md    by_batch/*.md
"""
from __future__ import annotations

import csv
import json
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "production"))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
ENS = REPO / "outputs" / "physics_completion" / "ensembles"
REC = REPO / "outputs" / "physics_completion" / "recovery"
PROV = REPO / "outputs" / "physics_completion" / "provenance"
CAT = REPO / "catalog"

STRUCT = ENS / "production_ensemble_structures.csv"
LABELS = ENS / "production_ensemble_labels.csv"
JOBMAN = PROV / "job_archive_manifest.csv"
COVERAGE = REC / "coverage_reviews.csv"

#: 阶段统一代号：E=世代(era)，WPA/WPB=两代 WP，week=时间轴。
#: 解决"week1..week43 与 wp1..wp6 同级但编号撞车"的歧义：
#: 旧的 WP1..WP7 与新的 WP0..WP6 是**两代**，裸写 "WP3" 有歧义，统一用 WPA3 / WPB3。
STAGES = [
    ("E1", "week1-week23",     "",            "",            "计划 v1：代理量→决策稳定性（早期 stage）"),
    ("E2", "week24-week27",    "",            "",            "主协变对齐 + 论文 v6 前段"),
    ("E2", "week28-week34",    "A",           "WPA1-WPA7",   "评审实施方案（旧 WP 体系）"),
    ("E2", "week35",           "",            "",            "论文 v6 收尾"),
    ("E3", "week37-week43",    "B",           "WPB0-WPB6",   "physics_completion_v1（当前 WP 体系）"),
    ("E4", "week44",           "",            "",            "结题提交包（仅 part2 镜像）"),
]

STATE_SHORT = {"M": "m", "M_plus": "mplus", "LiM_plus": "liplus", "LiM_2plus": "li2p"}

METHOD_CODES = [
    (r"wb97x.?d4.*verytight", "M2"),   # 严格 tier
    (r"wb97x.?d4", "M1"),              # 标准生产 DFT
    (r"xtb|gfn2", "X1"),               # GFN2 初筛
]

def method_code(method: str, opt_tier: str) -> str:
    blob = ((method or "") + " " + (opt_tier or "")).lower()
    for pat, code in METHOD_CODES:
        if re.search(pat, blob):
            return code
    return "MX"




BATCH_PATTERNS = [
    # 最具体在前
    (r"hpc_strict48_v2_ec_reopt", "strict48ec"),
    (r"hpc_strict48_v2_dmc_repro", "strict48dmc"),
    (r"hpc_strict48_v2", "strict48"),
    (r"strict_recovery_v1_reopt", "recv1reopt"),
    (r"strict_recovery_v1_b2", "recv1b2"),
    (r"strict_recovery_v1", "recv1"),
    (r"torsion_probe_v1_batch2_fragmentfix", "tors2fix"),
    (r"torsion_probe_v1_reopt", "torsv1reopt"),
    (r"torsion_probe_v1", "torsv1"),
    (r"torsion_probe_v2", "torsv2"),
    (r"dol_ec_recovery_v1_reopt", "dolecreopt"),
    (r"dol_ec_recovery_v1", "dolecv1"),
    (r"ec_recovery_v2", "ecv2"),
    (r"anfreq_cohort", "anfreq"),
    # r1 家族（reopt/continuation 必须先于裸 r1）
    (r"r1_reopt(\d+)", "r1reopt{g1}"),
    (r"r1_continuation(\d+)", "r1cont{g1}"),
    (r"r1_(\d+-\d+)", "r1_{g1}"),
    (r"r2_audit_li_emc", "r2aliemc"),
    (r"r2_audit_li", "r2ali"),
    (r"r2_audit", "r2audit"),
    (r"r2_reopt(\d+)", "r2reopt{g1}"),
    (r"production_ensemble_r1", "r1"),
    (r"wp2prod", "wp2prod"),
    (r"ec_strict_convergence", "ecstrict"),
    (r"dmc_lim2plus", "dmcvt"),
    (r"r2_reopt", "r2reopt"),
]


def rows(p: Path) -> list[dict]:
    if not p.is_file():
        return []
    with p.open(encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh))


def method_key(method: str, opt_tier: str) -> str:
    m = (method or "").lower()
    if "wb97x-d4" in m or "wb97xd4" in m:
        base = "dft_wb97xd4_def2tzvpd_smd_mecn"
        if "verytight" in (opt_tier or "").lower() or "verytight" in m:
            return base + "_verytight"
        return base
    if "xtb" in m or "gfn2" in m:
        return "gfn2xtb_screen"
    slug = re.sub(r"[^a-z0-9]+", "_", m).strip("_")
    return slug or "unknown_method"


BATCH_CODES = [
    (r"strict48_v2_ec_reopt", "S48-EC"),
    (r"strict48_v2_dmc_repro", "S48-DMC"),
    (r"strict48_v2", "S48"),
    (r"strict_recovery_v1_reopt", "REC1-R"),
    (r"strict_recovery_v1_b2", "REC1-B2"),
    (r"strict_recovery_v1", "REC1-0"),
    (r"torsion_probe_v1_batch2_fragmentfix", "TORS-2F"),
    (r"torsion_probe_v1_reopt", "TORS-1R"),
    (r"torsion_probe_v1", "TORS-1"),
    (r"torsion_probe_v2", "TORS-2"),
    (r"dol_ec_recovery_v1_reopt", "DLEC-R"),
    (r"dol_ec_recovery_v1", "DLEC-0"),
    (r"ec_recovery_v2", "EC2"),
    (r"ec_strict_convergence", "EC2-S"),
    (r"anfreq_cohort", "PREP-1"),
    (r"wp2prod", "PROD"),
    (r"dmc_lim2plus", "DMCVT"),
    (r"r1_reopt(\d+)", "R1-R{g1}"),
    (r"r1_continuation(\d+)", "R1-C{g1}"),
    (r"r1_(\d+-\d+)", "R1-{g1}"),
    (r"r2_audit_li_emc", "R2-ALEMC"),
    (r"r2_audit_li", "R2-AL"),
    (r"r2_audit", "R2-A"),
    (r"r2_reopt(\d+)", "R2-R{g1}"),
    (r"production_ensemble_r1", "R1-0"),
    (r"r2_reopt", "R2-R"),
]

def batch_code(*paths: str) -> str:
    for p in paths:
        if not p:
            continue
        for pat, code in BATCH_CODES:
            m = re.search(pat, p)
            if m:
                out = code
                for g in range(1, (m.lastindex or 0) + 1):
                    out = out.replace("{g%d}" % g, m.group(g) or "")
                return out
    return "UNK"


def batch_short(*paths: str) -> str:
    for p in paths:
        if not p:
            continue
        for pat, short in BATCH_PATTERNS:
            m = re.search(pat, p)
            if m:
                out = short
                for g in range(1, (m.lastindex or 0) + 1):
                    out = out.replace("{g%d}" % g, m.group(g) or "")
                return out
    return "unknown"


def build_records() -> list[dict]:
    struct = rows(STRUCT)
    labels = {(r["name"], r["state"]): r for r in rows(LABELS)}
    # job_id lookup: match by (name, state) + best-effort on raw path containment
    jobman = rows(JOBMAN)
    job_by_state = defaultdict(list)
    for j in jobman:
        job_by_state[(j.get("name"), j.get("state"))].append(j)

    recs = []
    seen = set()
    for r in struct:
        name = r.get("name", "")
        state = r.get("slot", "")
        if not name or not state:
            continue
        mk = method_key(r.get("method", ""), r.get("opt_tier", ""))
        mc = method_code(r.get("method", ""), r.get("opt_tier", ""))
        bs = batch_short(r.get("log_path", ""), r.get("task_relpath", ""), r.get("note", ""))
        bc = batch_code(r.get("log_path", ""), r.get("task_relpath", ""), r.get("note", ""))
        role = r.get("member_role", "") or "extra"
        seed = r.get("seed", "") or "primary"
        attempt = r.get("attempt", "") or "0"
        # 统一代号：{分子}-{态}-{方法码}-{批次码}
        base = f"{name}-{state}-{mc}-{bc}"
        calc_key = base
        if calc_key in seen:
            calc_key = f"{base}#{seed}.{attempt}"
        seen.add(calc_key)
        alias = f"{name.lower()}-{STATE_SHORT.get(state, state.lower())}-{mc.lower()}-{bc.lower()}"
        if alias in {x.get("alias") for x in recs}:
            alias = f"{alias}-{attempt}"

        st = labels.get((name, state), {})
        job_id = ""
        for j in job_by_state.get((name, state), []):
            jp = j.get("raw_output_path", "")
            if (r.get("log_path") and jp and Path(j.get("input_path", "")).name and
                    r.get("log_path", "").split("/")[0:3] == jp.split("/")[0:3]):
                job_id = j.get("job_id", "")
                break
        recs.append({
            "calc_key": calc_key,
            "alias": alias,
            "molecule": name,
            "state": state,
            "method_key": mk,
            "method_code": mc,
            "batch_or_package": bs,
            "batch_code": bc,
            "job_id": job_id,
            "role": role,
            "status": r.get("status", ""),
            "failure_class": r.get("failure_class", ""),
            "acceptance": st.get("acceptance_status", ""),
            "reliability": ("A" if r.get("status") in ("computed", "ready")
                            and (r.get("imaginary_modes") or "0") == "0"
                            else ("B" if r.get("status") in ("computed", "ready") else "C")),
            "raw_ref": r.get("log_path", "") or r.get("task_relpath", ""),
            "derived_ref": "outputs/physics_completion/ensembles/production_ensemble_structures.csv",
            "ledger_ref": f"{name}/{state}",
        })
    return recs


def write_views(recs: list[dict]) -> None:
    for sub in ("by_molecule", "by_state", "by_method", "by_status", "by_batch"):
        (CAT / "views" / sub).mkdir(parents=True, exist_ok=True)

    def group(key):
        g = defaultdict(list)
        for r in recs:
            g[r[key]].append(r)
        return g

    # by_molecule：每个分子一页，列态/结论/状态/入口
    for mol, rs in group("molecule").items():
        L = [f"# {mol}\n", "| 态 | 角色 | 状态 | 验收 | 可靠性 | 入口 |", "|---|---|---|---|---|---|"]
        for r in sorted(rs, key=lambda x: (x["state"], x["alias"])):
            ref = r["raw_ref"] or r["derived_ref"]
            L.append(f"| {r['state']} | {r['role']} | {r['status']}"
                     f"{('/'+r['failure_class']) if r['failure_class'] else ''} | "
                     f"{r['acceptance']} | {r['reliability']} | `{ref}` |")
        L.append("\n## 快速入口")
        L.append(f"- 派生账本：`{recs[0]['derived_ref']}`")
        L.append("- 索引全表：`catalog/index.csv`")
        (CAT / "views" / "by_molecule" / f"{mol}.md").write_text(
            "\n".join(L) + "\n", encoding="utf-8", newline="\n")

    def simple_view(key, sub, title):
        for val, rs in group(key).items():
            L = [f"# {title}: {val}\n", "| 分子 | 态 | 角色 | 状态 | 别名 |", "|---|---|---|---|---|"]
            for r in sorted(rs, key=lambda x: (x["molecule"], x["state"])):
                L.append(f"| {r['molecule']} | {r['state']} | {r['role']} | "
                         f"{r['status']} | `{r['alias']}` |")
            safe = re.sub(r"[^A-Za-z0-9_.-]", "_", str(val)) or "unknown"
            (CAT / "views" / sub / f"{safe}.md").write_text(
                "\n".join(L) + "\n", encoding="utf-8", newline="\n")

    simple_view("state", "by_state", "态")
    simple_view("method_key", "by_method", "方法")
    simple_view("batch_or_package", "by_batch", "批次")

    # by_status：按 状态/验收 组合
    st = defaultdict(list)
    for r in recs:
        st[(r["status"] or "unknown", r["acceptance"] or "unknown")].append(r)
    for (status, acc), rs in st.items():
        L = [f"# 状态: {status} / 验收: {acc}\n", "| 分子 | 态 | 别名 | 可靠性 |", "|---|---|---|---|"]
        for r in sorted(rs, key=lambda x: (x["molecule"], x["state"])):
            L.append(f"| {r['molecule']} | {r['state']} | `{r['alias']}` | {r['reliability']} |")
        safe = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{status}__{acc}")
        (CAT / "views" / "by_status" / f"{safe}.md").write_text(
            "\n".join(L) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    recs = build_records()
    if not recs:
        print("REFUSING: no records built (structure ledger missing?)")
        return 2
    CAT.mkdir(parents=True, exist_ok=True)
    cols = ["calc_key", "alias", "molecule", "state", "method_code", "method_key",
            "batch_code", "batch_or_package", "job_id", "role", "status",
            "failure_class", "acceptance", "reliability", "raw_ref", "derived_ref",
            "ledger_ref"]
    with (CAT / "index.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in recs:
            w.writerow({k: r.get(k, "") for k in cols})
    (CAT / "index.json").write_text(json.dumps(
        {"schema": "catalog_v1", "generated_utc": datetime.now(timezone.utc).isoformat(),
         "count": len(recs), "records": recs}, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    with (CAT / "aliases.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["alias", "calc_key", "molecule", "state",
                    "method_code", "batch_code", "batch_or_package"])
        for r in recs:
            w.writerow([r["alias"], r["calc_key"], r["molecule"], r["state"],
                        r["method_code"], r["batch_code"], r["batch_or_package"]])
    # 代号图例（unified code legend）
    import collections as _c
    with (CAT / 'batches.csv').open('w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, lineterminator=chr(10))
        w.writerow(['batch_code', 'batch_or_package', 'n_units', 'note'])
        cnt = _c.Counter((r['batch_code'], r['batch_or_package']) for r in recs)
        for (code, raw), n in sorted(cnt.items()):
            w.writerow([code, raw, n, ''])
    with (CAT / 'methods.csv').open('w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, lineterminator=chr(10))
        w.writerow(['method_code', 'method_key', 'n_units'])
        for (code, key), n in sorted(_c.Counter(
                (r['method_code'], r['method_key']) for r in recs).items()):
            w.writerow([code, key, n])
    with (CAT / 'stages.csv').open('w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, lineterminator=chr(10))
        w.writerow(['era_code', 'week_range', 'wp_generation', 'wp_codes', 'description'])
        for row in STAGES:
            w.writerow(list(row))
    write_views(recs)
    print(f"catalog: {len(recs)} 计算单元, "
          f"{len(list((CAT/'views'/'by_molecule').glob('*.md')))} 个分子页")
    return 0


if __name__ == "__main__":
    sys.exit(main())
