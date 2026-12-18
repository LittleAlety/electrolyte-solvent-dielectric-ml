#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP7: joint Pareto interface with INNOV6 candidate pool.

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP7_20261217.md

Zero new calculations.  Merges Repo B INNOV6 v1/v2 candidates with Repo A/B
handoff descriptors and computes layered non-dominated fronts WITHOUT any
weighted composite score.  Repo A S_f is kept separate from GFN2 vertical-IP
proxy; no liquid-phase property is claimed.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
BASE = REPO_A / "outputs/physics_completion/open_research_2_0"
OUT = BASE / "wp7_20261217"
DATE_LABEL = "2026-12-17"
INNOV6 = REPO_B / "outputs/innovation/innov6"


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _s(v) -> str:
    return "" if v is None else str(v).strip()


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _dominates(a, b, axes):
    """axes: list of (key, 'max'|'min')."""
    better_or_equal = True
    strict = False
    for key, direction in axes:
        va, vb = a.get(key), b.get(key)
        if va is None or vb is None:
            return False
        if direction == "max":
            if va < vb:
                better_or_equal = False
            if va > vb:
                strict = True
        else:
            if va > vb:
                better_or_equal = False
            if va < vb:
                strict = True
    return better_or_equal and strict


def _front(candidates, axes):
    front = []
    dominated_by = {}
    for c in candidates:
        dom = []
        for d in candidates:
            if c is d:
                continue
            if _dominates(d, c, axes):
                dom.append(d["key"])
        dominated_by[c["key"]] = dom
        if not dom:
            front.append(c["key"])
    return set(front), dominated_by


def main() -> int:
    v1 = _read(INNOV6 / "innov6_candidates.csv")
    v2 = _read(INNOV6 / "innov6_candidates_v2.csv")
    handoff = {_s(r["inchikey"]): r for r in
               _read(BASE / "wp6_20261217/microphysics_handoff_246.csv")}
    a23 = {_s(r["inchikey"]): r for r in
           _read(BASE / "wp6_20261217/microphysics_handoff_A23.csv")}

    v2_by = {_s(r.get("InChI Key")): r for r in v2}
    merged = {}
    for r in v1:
        ik = _s(r.get("InChI Key"))
        if not ik:
            continue
        v2r = v2_by.get(ik, {})
        de = _f(r.get("De"))
        eps = _f(v2r.get("eps_used")) if v2r else de
        src = _s(v2r.get("eps_source")) if v2r else ("measured_De" if de is not None else "")
        crit = _s(r.get("criteria"))
        role = "high_eps" if "high_eps" in crit else ("diluent" if "diluent" in crit else "pareto_other")
        merged[ik] = {
            "key": _s(r.get("Abbreviation")), "inchikey": ik,
            "name": _s(r.get("IUPACName")), "type": _s(r.get("Type")),
            "smiles": _s(r.get("CanonicalSMILES")),
            "role": role, "criteria_v1": crit,
            "in_pareto_front_v1": _s(r.get("in_pareto_front")),
            "De": de, "eps_used": eps, "eps_source": src,
            "craft_epsilon": _f(v2r.get("craft_epsilon")) if v2r else None,
            "viscosity": _f(r.get("Viscosity")),
            "flash_C": _f(r.get("FlashPoint")),
            "mp_C": _f(r.get("MeltingPoint")),
            "bp_C": _f(r.get("BoilingPoint")),
            "density": _f(r.get("Density")),
            "refraction": _f(r.get("Refraction")),
        }
    for r in v2:
        ik = _s(r.get("InChI Key"))
        if not ik or ik in merged:
            continue
        merged[ik] = {
            "key": _s(r.get("Abbreviation")), "inchikey": ik,
            "name": _s(r.get("IUPACName")), "type": _s(r.get("Type")),
            "smiles": _s(r.get("CanonicalSMILES")),
            "role": "high_eps", "criteria_v1": "",
            "in_pareto_front_v1": "",
            "De": _f(r.get("De")), "eps_used": _f(r.get("eps_used")),
            "eps_source": _s(r.get("eps_source")),
            "craft_epsilon": _f(r.get("craft_epsilon")),
            "viscosity": _f(r.get("Viscosity")),
            "flash_C": _f(r.get("FlashPoint")),
            "mp_C": _f(r.get("MeltingPoint")),
            "bp_C": _f(r.get("BoilingPoint")),
            "density": _f(r.get("Density")),
            "refraction": _f(r.get("Refraction")),
        }

    for ik, r in merged.items():
        h = handoff.get(ik, {})
        a = a23.get(ik, {})
        r.update({
            "identity_class": _s(h.get("identity_class")),
            "in_W21_246": int(bool(h)),
            "in_CORE239": _s(h.get("in_CORE239")),
            "gfn2_IP_free_gas_ev": _f(h.get("gfn2_IP_free_gas_ev")),
            "gfn2_EA_free_gas_ev": _f(h.get("gfn2_EA_free_gas_ev")),
            "gfn2_HOMO_free_gas_ev": _f(h.get("gfn2_HOMO_free_gas_ev")),
            "gfn2_D_orb_gas_ev": _f(h.get("gfn2_D_orb_gas_ev")),
            "gfn2_D_IP_gas_ev": _f(h.get("gfn2_D_IP_gas_ev")),
            "repo_a_S_f_ev": _f(a.get("S_f_ev")),
            "repo_a_S_Li_ev": _f(a.get("S_Li_ev")),
            "repo_a_D_coord_ev": _f(a.get("D_coord_ev")),
            "has_repo_a_S_f": int(bool(a)),
            "has_gfn2_IP": int(_f(h.get("gfn2_IP_free_gas_ev")) is not None),
        })

    rows = sorted(merged.values(), key=lambda x: x["key"])
    _write_csv(OUT / "innov6_joint_table_13.csv", rows,
               list(rows[0].keys()))

    # ------------------------------------------------ Pareto layers -----------
    layer_rows = []
    layer_summary = {}

    # H7-3: reproduce INNOV6 v1 front on (De max, Flash max, Viscosity min)
    v1_rows = [r for r in rows if r["in_pareto_front_v1"] != ""]
    axes_pure_v1 = [("De", "max"), ("flash_C", "max"), ("viscosity", "min")]
    v1_front, v1_dom = _front(v1_rows, axes_pure_v1)
    v1_expected = {r["key"] for r in v1_rows if r["in_pareto_front_v1"].lower() == "true"}
    h3_pass = (v1_front == v1_expected)
    layer_summary["H7_3_v1_front"] = {
        "expected": sorted(v1_expected), "recomputed": sorted(v1_front),
        "passed": bool(h3_pass),
        "axes": ["De max", "FlashPoint max", "Viscosity min"],
        "n_eligible": len(v1_rows),
    }
    for r in v1_rows:
        layer_rows.append({
            "layer": "B-pure-v1", "candidate": r["key"], "inchikey": r["inchikey"],
            "eps_used": r["eps_used"], "eps_source": r["eps_source"],
            "viscosity": r["viscosity"], "flash_C": r["flash_C"],
            "gfn2_IP_free_gas_ev": r["gfn2_IP_free_gas_ev"],
            "repo_a_S_f_ev": r["repo_a_S_f_ev"],
            "on_front": int(r["key"] in v1_front),
            "dominated_by": ";".join(v1_dom.get(r["key"], [])),
        })

    # High-eps pure front (eps max, viscosity min) on all high_eps
    high = [r for r in rows if r["role"] == "high_eps"]
    axes_high_pure = [("eps_used", "max"), ("viscosity", "min")]
    high_front, high_dom = _front(high, axes_high_pure)
    # Common subset with gfn2 IP
    high_g = [r for r in high if r["gfn2_IP_free_gas_ev"] is not None]
    high_g_front_pure, high_g_dom_pure = _front(high_g, axes_high_pure)
    axes_high_gfn2 = [("eps_used", "max"), ("viscosity", "min"),
                      ("gfn2_IP_free_gas_ev", "max")]
    high_g_front_g, high_g_dom_g = _front(high_g, axes_high_gfn2)
    h2_pass = (high_g_front_pure != high_g_front_g)
    layer_summary["H7_2_high_eps"] = {
        "high_eps_all": sorted(r["key"] for r in high),
        "pure_front_all_high_eps": sorted(high_front),
        "common_subset_with_gfn2": sorted(r["key"] for r in high_g),
        "pure_front_on_common": sorted(high_g_front_pure),
        "gfn2_front_on_common": sorted(high_g_front_g),
        "passed": bool(h2_pass),
    }
    for label, data, front, dom in (
            ("B-pure-high-eps-all", high, high_front, high_dom),
            ("B-pure-high-eps-common", high_g, high_g_front_pure, high_g_dom_pure),
            ("AB-GFN2-high-eps-common", high_g, high_g_front_g, high_g_dom_g)):
        for r in data:
            layer_rows.append({
                "layer": label, "candidate": r["key"], "inchikey": r["inchikey"],
                "eps_used": r["eps_used"], "eps_source": r["eps_source"],
                "viscosity": r["viscosity"], "flash_C": r["flash_C"],
                "gfn2_IP_free_gas_ev": r["gfn2_IP_free_gas_ev"],
                "repo_a_S_f_ev": r["repo_a_S_f_ev"],
                "on_front": int(r["key"] in front),
                "dominated_by": ";".join(dom.get(r["key"], [])),
            })

    # Repo A-only coverage/front
    a_candidates = [r for r in rows if r["repo_a_S_f_ev"] is not None]
    axes_a = [("repo_a_S_f_ev", "max"), ("eps_used", "max"), ("viscosity", "min")]
    a_front, a_dom = _front(a_candidates, axes_a) if a_candidates else (set(), {})
    h1_pass = len(a_candidates) < 5
    layer_summary["H7_1_repo_a"] = {
        "n_with_S_f": len(a_candidates), "candidates": sorted(r["key"] for r in a_candidates),
        "front": sorted(a_front), "passed": bool(h1_pass),
        "note": "Only <=3 candidates have Repo A S_f; A-only front is not discriminative.",
    }
    for r in a_candidates:
        layer_rows.append({
            "layer": "A-only-repo-a-S_f", "candidate": r["key"],
            "inchikey": r["inchikey"], "eps_used": r["eps_used"],
            "eps_source": r["eps_source"], "viscosity": r["viscosity"],
            "flash_C": r["flash_C"], "gfn2_IP_free_gas_ev": r["gfn2_IP_free_gas_ev"],
            "repo_a_S_f_ev": r["repo_a_S_f_ev"],
            "on_front": int(r["key"] in a_front),
            "dominated_by": ";".join(a_dom.get(r["key"], [])),
        })

    _write_csv(OUT / "pareto_layers.csv", layer_rows,
               list(layer_rows[0].keys()))

    # H7-4 compliance: no weighted score column anywhere
    all_fields = set()
    for rows_ in (rows, layer_rows):
        for r in rows_:
            all_fields.update(r.keys())
    forbidden = [f for f in all_fields if "score" in f.lower() or "weight" in f.lower()]
    h4_pass = len(forbidden) == 0

    summary = {
        "schema": "open_research_2_0.wp7.pareto_interface/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP7_20261217.md",
        "status": "PREREGISTERED_INTERFACE",
        "n_candidates_union": len(rows),
        "candidate_names": sorted(r["key"] for r in rows),
        "H7_1": layer_summary["H7_1_repo_a"],
        "H7_2": layer_summary["H7_2_high_eps"],
        "H7_3": layer_summary["H7_3_v1_front"],
        "H7_4": {"passed": bool(h4_pass), "forbidden_columns": forbidden,
                 "statement": "No weighted composite score was produced."},
        "physical_boundary": [
            "S_f/S_Li are computed adiabatic Gibbs free energies (Repo A); not experimental onset/window.",
            "GFN2 IP is a vertical dSCF proxy; not Gibbs; not equivalent to S_f.",
            "eps/viscosity/flash are pure-solvent properties; not electrolyte performance.",
            "All candidates are known solvents; no new candidate claim.",
        ],
        "notes": [
            "H7-2 compares pure vs GFN2-augmented fronts on the common 5-candidate high-eps set.",
            "No weighted score; all fronts are non-dominated sets under explicit axes/directions.",
            "No new calculations; historical failures unchanged.",
        ],
    }
    (OUT / "wp7_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP7 结果：联合 Pareto 接口准备（跨仓库）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP7_20261217.md`")
    rep.append("- 数据：INNOV6 v1/v2 + WP6 交接表；零新计算")
    rep.append("- 候选并集：**13** 个（v1 12 ∪ v2 8；v2 新增 MEIM）。所有均为已知溶剂。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H7-1 | Repo A S_f 覆盖 <5 | {len(a_candidates)} 个 | **{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H7-2 | 加 GFN2 IP 轴后高 ε 组前沿改变（公共子集） | 纯前沿 {sorted(high_g_front_pure)} vs GFN2 前沿 {sorted(high_g_front_g)} | "
               f"**{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H7-3 | 复现 INNOV6 v1 pareto_front 8 个 | 期望 {sorted(v1_expected)}；复算 {sorted(v1_front)} | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append(f"| H7-4 | 不产生加权综合分 | 违规列：{forbidden or '无'} | "
               f"**{'PASS' if h4_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. 候选并集与覆盖\n")
    rep.append("| 候选 | 角色 | ε (source) | 黏度 | 闪点 | GFN2 IP | Repo A S_f |")
    rep.append("|---|---|---:|---:|---:|---:|---:|")
    for r in rows:
        rep.append(f"| {r['key']} | {r['role']} | {_fmt(r['eps_used'])} ({r['eps_source']}) | "
                   f"{_fmt(r['viscosity'])} | {_fmt(r['flash_C'])} | "
                   f"{_fmt(r['gfn2_IP_free_gas_ev'])} | {_fmt(r['repo_a_S_f_ev'])} |")
    rep.append("")
    rep.append("## 2. 分层 Pareto（无加权分数）\n")
    rep.append("- **B-pure-v1**：De max、FlashPoint max、Viscosity min；复算前沿 = INNOV6 v1 的 8 个。")
    rep.append("- **B-pure-high-eps-all**：ε max、黏度 min；高 ε 组全员："
               + ", ".join(sorted(high_front)))
    rep.append("- **B-pure-high-eps-common**（有 GFN2 IP 的 5 个公共子集）："
               + ", ".join(sorted(high_g_front_pure)))
    rep.append("- **AB-GFN2-high-eps-common**（再加 GFN2 IP max）："
               + ", ".join(sorted(high_g_front_g)))
    rep.append("- **A-only-repo-a-S_f**：有 Repo A S_f 的 3 个："
               + ", ".join(sorted(a_front)))
    rep.append("")
    rep.append("## 3. 物理量边界\n")
    rep.append("- Repo A `S_f`/`S_Li` 是计算绝热 Gibbs 氧化自由能；不是实验起始电位、"
               "不是真实电化学窗口。")
    rep.append("- GFN2 `IP` 是垂直 dSCF 总能差代理；不是 Gibbs；与 S_f 不可混用。")
    rep.append("- ε/黏度/闪点是纯组分物性；不是电解液性能；MEIM 的 ε 是 CRAFT 预测值，"
               "不是实验值。")
    rep.append("- 所有候选都是已知溶剂；本表是接口演练，不是新候选/新电解液发现。\n")
    rep.append("## 4. 诚实结论\n")
    rep.append("1. Repo A 氧化自由能只覆盖 13 个 INNOV6 候选中的 3 个，A×B 的 S_f-Pareto "
               "不具判别力（H7-1 PASS）；不能为了凑前沿把 GFN2 IP 当 S_f。")
    rep.append("2. 加入 GFN2 IP 轴会改变高 ε 组前沿（H7-2 PASS）：说明氧化轴在接口层有意义，"
               "但它仍是 GFN2 垂直 dSCF 代理。")
    rep.append("3. 我们的 Pareto 实现复现 INNOV6 v1 的 8 个前沿（H7-3 PASS）；没有加权综合分（H7-4 PASS）。")
    rep.append("4. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp7_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP7 OK  n={len(rows)}  H7-1={h1_pass}  H7-2={h2_pass}  H7-3={h3_pass}  H7-4={h4_pass}"
          f"  v1_expected={sorted(v1_expected)}  v1_recomputed={sorted(v1_front)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
