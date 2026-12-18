#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP7: explicit local environment and method audit (zero new compute).

Audits Repo A explicit C2 LiMR artifacts, the existing S2/S4 method-axis
comparison, the Repo B C1->C2 second-shell layer, and the step0 DME competition
screen.  Does not promote explicit C2 S_LiR to certified; DEC C2 remains MISSING.

Outputs:
  outputs/physics_completion/open_research_2_1/wp7_20261217/
    wp7_explicit_summary.csv
    wp7_method_audit.csv
    wp7_method_pairs.csv
    wp7_c2_layer_summary.csv
    wp7_step0.csv
    wp7_nonadditivity_assessment.csv
    wp7_summary.json
    wp7_report.md
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs/physics_completion/open_research_2_1/wp7_20261217"
BASE_20 = REPO / "outputs/physics_completion/open_research_2_0"
DATE_LABEL = "2026-12-17"


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    s_lir = _read(REPO / "outputs/physics_completion/explicit_solvation/liMR_ensemble/s_lir_ens_table.csv")
    s_lir_mol = _read(BASE_20 / "wp3d_20261217/repo_a_c2_s_lir.csv")
    method_pair = _read(REPO / "outputs/physics_completion/explicit_solvation/tier1_package/method_axis_pair_summary_20261201.csv")
    method_h_pair = _read(REPO / "outputs/physics_completion/explicit_solvation/tier1_package/method_axis/h_method_pair_table.csv")
    c2_summary = _read(BASE_20 / "wp3d_20261217/repo_b_c1_c2_medium_summary.csv")
    step0 = _read(BASE_20 / "wp3d_20261217/step0_coordination_competition.csv")

    # explicit C2 summary
    exp_rows = []
    for r in s_lir:
        exp_rows.append({
            "molecule": r["molecule"], "status": r["status"],
            "S_LiR_ens_ev": _f(r.get("S_LiR_ens_ev")),
            "G_ens_plus_eh": _f(r.get("G_ens_plus_eh")),
            "G_ens_2plus_eh": _f(r.get("G_ens_2plus_eh")),
            "S_Li_implicit_ev": next((_f(x.get("S_Li_implicit_ev")) for x in s_lir_mol if x["molecule"] == r["molecule"]), None),
            "delta_explicit_minus_implicit_ev": next((_f(x.get("delta_explicit_minus_implicit_ev")) for x in s_lir_mol if x["molecule"] == r["molecule"]), None),
            "n_plus_members": next((x.get("n_plus_members") for x in s_lir_mol if x["molecule"] == r["molecule"]), ""),
            "n_2plus_members": next((x.get("n_2plus_members") for x in s_lir_mol if x["molecule"] == r["molecule"]), ""),
        })
    _write_csv(OUT / "wp7_explicit_summary.csv", exp_rows,
               list(exp_rows[0].keys()))

    # method audit per molecule (S2/S4 frozen-geometry D)
    method_rows = []
    for r in method_pair:
        method_rows.append({
            "molecule": r["molecule"],
            "D_S2_ev": _f(r.get("D_s2_ev")),
            "D_S4_ev": _f(r.get("D_s4_ev")),
            "D_S4_minus_S2_ev": _f(r.get("D_s4_minus_s2_ev")),
            "h_method_ev": _f(r.get("h_method_ev")),
            "sign_flip": r.get("sign_flip", ""),
            "definition": r.get("definition", ""),
        })
    _write_csv(OUT / "wp7_method_audit.csv", method_rows,
               list(method_rows[0].keys()))

    mp_rows = []
    for r in method_h_pair:
        mp_rows.append({
            "leg_pair": r["leg_pair"],
            "D_S2": _f(r.get("D_S2")), "D_S4": _f(r.get("D_S4")),
            "h_method": _f(r.get("h_method")),
            "sign_flip": int((_f(r.get("D_S2")) or 0) * (_f(r.get("D_S4")) or 0) < 0),
            "basis": r.get("basis", ""), "definition": r.get("definition", ""),
        })
    _write_csv(OUT / "wp7_method_pairs.csv", mp_rows,
               list(mp_rows[0].keys()))

    # C1 -> C2 summary (GFN2)
    c2_rows = []
    for r in c2_summary:
        c2_rows.append({
            "medium": r["medium"], "n": r["n"],
            "median_abs_delta_ip_ev": _f(r.get("median_abs_delta_ip_ev")),
            "median_abs_delta_ea_ev": _f(r.get("median_abs_delta_ea_ev")),
            "mean_delta_ip_ev": _f(r.get("mean_delta_ip_ev")),
            "mean_delta_ea_ev": _f(r.get("mean_delta_ea_ev")),
            "spearman_ip_c1_c2": _f(r.get("spearman_ip_c1_c2")),
            "spearman_ea_c1_c2": _f(r.get("spearman_ea_c1_c2")),
            "top10_ip_jaccard": _f(r.get("top10_ip_jaccard")),
            "top10_ea_jaccard": _f(r.get("top10_ea_jaccard")),
            "ip_sign_flips": r.get("ip_sign_flips"),
            "ea_sign_flips": r.get("ea_sign_flips"),
        })
    _write_csv(OUT / "wp7_c2_layer_summary.csv", c2_rows,
               list(c2_rows[0].keys()))

    step_rows = []
    for r in step0:
        step_rows.append({
            "n_molecules": r.get("n_molecules"),
            "n_dme_displaces_M": r.get("n_dme_displaces_M"),
            "n_legs": r.get("n_legs"),
            "n_legs_xtb_ok": r.get("n_legs_xtb_ok"),
            "leg_verdict_counts": r.get("leg_verdict_counts"),
        })
    _write_csv(OUT / "wp7_step0.csv", step_rows,
               list(step_rows[0].keys()))

    # nonadditivity identifiability assessment
    nonadd = [
        {"assessment": "explicit_C2_vs_implicit_S_Li", "identifiable": "no",
         "why": "C2 has one extra DME (composition differs) and different thermodynamic cycle; ΔS is not a pure implicit-vs-explicit solvent free energy.",
         "needed_control": "same-composition reference with implicit solvent + explicit first-shell correction; method audit."},
        {"assessment": "C1->C2 second-shell increment", "identifiable": "no (single increment only)",
         "why": "C2 is 2:1 antipodal; not a decomposition into separate A/B terms; no Δ_AB-Δ_A-Δ_B with consistent reference.",
         "needed_control": "one- vs two-solvent controlled series with common reference and identical method."},
        {"assessment": "coordination-number threshold", "identifiable": "no",
         "why": "only C1 and C2 levels; no 1/2/3 coordination scan.",
         "needed_control": "coordination-number scan at fixed molecule/method."},
        {"assessment": "nonadditive coupling", "identifiable": "no",
         "why": "no separate A, B, AB explicit clusters/energies under one reference.",
         "needed_control": "Δ_AB - Δ_A - Δ_B with consistent reference and thermal/ensemble treatment."},
        {"assessment": "continuous-medium vs explicit coupling", "identifiable": "partial",
         "why": "S_Li implicit vs S_LiR explicit is available for DME/DOL/SL (3 molecules), but composition differs and method audit is incomplete.",
         "needed_control": "same composition / same protocol; DEC missing plus state."},
        {"assessment": "pair order inversion", "identifiable": "yes (observed)",
         "why": "DME|DOL robust flip in Repo A; DME not displacing M in step0 (0/12); C1->C2 changes ranking.",
         "needed_control": "replicate on independent molecules and method audit."},
    ]
    _write_csv(OUT / "wp7_nonadditivity_assessment.csv", nonadd,
               list(nonadd[0].keys()))

    # summary
    computed = [r for r in exp_rows if r["status"] == "COMPUTED"]
    missing = [r for r in exp_rows if r["status"] != "COMPUTED"]
    summary = {
        "schema": "open_research_2_1.wp7.explicit_environment/v1",
        "date": DATE_LABEL,
        "explicit_c2": {
            "n_total": len(exp_rows), "n_computed": len(computed),
            "n_missing": len(missing), "missing": [r["molecule"] for r in missing],
            "rows": exp_rows,
            "status": "PROVISIONAL; DEC MISSING_STATE; composition differs; method audit incomplete",
        },
        "method_audit": {
            "per_molecule": method_rows,
            "pair_level": mp_rows,
            "finding": ("S2(wB97X-D4) vs S4(PBE0-D4) frozen-geometry changes D by "
                        "0.36-1.49 eV; h_method 0.18-0.74 eV; DEC|SL pair flips sign "
                        "in the C2 method-axis table (0.957 -> -0.169), DME|DOL does not."),
            "interpretation": "C2 S_LiR cannot be certified as method-robust; PROVISIONAL retained.",
        },
        "repo_b_c2": c2_rows,
        "step0": step_rows,
        "nonadditivity": nonadd,
        "conclusion": ("Explicit local environment changes response and can invert pair order "
                       "(DME|DOL robust flip; DME does not displace M in step0). But C2 S_LiR is "
                       "PROVISIONAL: DEC missing LiMR+, extra DME composition, S2/S4 method shifts "
                       "up to ~1.5 eV, pair order DEC|SL flips under method. Nonadditivity/coordination "
                       "threshold are not identifiable from current data; C1->C2 is only a single "
                       "second-shell increment. No new calculations; historical negative results retained."),
        "notes": [
            "C2 is not a pure solvent free energy; no cluster Boltzmann averaging across compositions.",
            "S2/S4 are frozen-geometry SP values; not ensemble-adjudicated method labels.",
            "GFN2 C1/C2 is a vertical dSCF layer; not ORCA/Gibbs.",
        ],
    }
    (OUT / "wp7_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # report
    def fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"
    rep = []
    rep.append("# WP7 结果：显式局域环境与多体响应审计（零新计算）\n")
    rep.append(f"- 日期：{DATE_LABEL}；数据：Repo A explicit_solvation / tier1 method-axis + Repo B C1/C2；零新计算")
    rep.append("- 历史 C2 `S_LiR` 仍为 **PROVISIONAL**；DEC `MISSING_STATE`；不把 C2 推广为液相规律。\n")
    rep.append("## 0. 显式第一壳层 C2\n")
    rep.append("| 分子 | S_Li implicit | S_LiR explicit | Δ | status | n(+)/n(2+) |")
    rep.append("|---|---:|---:|---:|---|---|")
    for r in exp_rows:
        rep.append(f"| {r['molecule']} | {fmt(r['S_Li_implicit_ev'])} | {fmt(r['S_LiR_ens_ev'])} | "
                   f"{fmt(r['delta_explicit_minus_implicit_ev'])} | {r['status']} | "
                   f"{r['n_plus_members']}/{r['n_2plus_members']} |")
    rep.append("")
    rep.append("- DME/DOL/SL 的 Δ 为 −0.214/+0.178/−0.708 eV；DEC 无 LiMR+，不能插补。")
    rep.append("- `S_LiR` 比 `S_Li` 多一个 DME，组成不同；这不是“连续介质 vs 显式”的纯溶剂化自由能。\n")
    rep.append("## 1. 历史 method audit（S2 vs S4，冻结几何 SP）\n")
    rep.append("| 分子 | D_S2 | D_S4 | Δ(S4−S2) | h_method | sign flip |")
    rep.append("|---|---:|---:|---:|---:|---|")
    for r in method_rows:
        rep.append(f"| {r['molecule']} | {fmt(r['D_S2_ev'])} | {fmt(r['D_S4_ev'])} | "
                   f"{fmt(r['D_S4_minus_S2_ev'])} | {fmt(r['h_method_ev'])} | {r['sign_flip']} |")
    rep.append("")
    rep.append("- S2=wB97X-D4/def2-TZVPD，S4=PBE0-D4/def2-TZVPD；方法变化使 D 变化 0.36–1.49 eV，"
               "h_method 0.18–0.74 eV。")
    rep.append("- 配对层面：DEC|SL 的 C2 方法轴 D 由 +0.957 变为 −0.169（符号翻转）；"
               "DME|DOL 保持同号（−0.166→−0.178）。")
    rep.append("- 含义：C2 的排序/响应不是 method-robust；不能称 certified；历史 PROVISIONAL 必须保留。\n")
    rep.append("## 2. Repo B C1→C2 第二显式溶剂（GFN2/ALPB 垂直 dSCF）\n")
    rep.append("| medium | n | median |ΔIP| | median |ΔEA| | ρ_IP | ρ_EA | Top-10 J_IP | Top-10 J_EA |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for r in c2_rows:
        rep.append(f"| {r['medium']} | {r['n']} | {fmt(r['median_abs_delta_ip_ev'])} | "
                   f"{fmt(r['median_abs_delta_ea_ev'])} | {fmt(r['spearman_ip_c1_c2'])} | "
                   f"{fmt(r['spearman_ea_c1_c2'])} | {fmt(r['top10_ip_jaccard'])} | "
                   f"{fmt(r['top10_ea_jaccard'])} |")
    rep.append("")
    rep.append("- C1→C2 改变垂直 IP/EA 与排序（gas 中位 |ΔIP|=1.369、|ΔEA|=0.893 eV；Top-10 J=0.667/0.667）；"
               "但这是 GFN2/ALPB 的 2:1 antipodal 第二壳层，不是 ORCA/Gibbs。\n")
    rep.append("## 3. 配位竞争 / 非加和性\n")
    rep.append("- step0：12 分子 × 3 leg = 36/36 xtb ok；DME 挤掉 M 的次数 **0/12**；"
               "leg verdict 全 `M_BOUND_R_BOUND`。")
    rep.append("- 当前数据不足以识别 `Δ_nonadditive = Δ_AB − Δ_A − Δ_B`：没有同参考态、同协议的"
               "单独 A/B 与 AB 显式簇；C1→C2 只是一个第二壳层增量；配位数只有 1/2 两级，无阈值扫描。")
    rep.append("- 需要的最小区分性设计：固定分子/方法，做 1/2/3 配位或 A/B/AB 显式簇，统一热力学循环、"
               "系综与组成；否则不能把多体极化/非加和作为结论。\n")
    rep.append("## 4. 诚实结论\n")
    rep.append("1. 显式第一壳层 DME/DOL/SL 改变 `S_Li`，DME|DOL 稳健翻转；但 C2 组成多一个 DME，"
               "且方法轴 S2/S4 显示 0.36–1.49 eV 方法变化、DEC|SL 符号翻转 → **PROVISIONAL**。")
    rep.append("2. DEC `S_LiR` 缺 LiMR+，不能补数/插补；需要新计算（优化 LiMR+）才能完成 C2。")
    rep.append("3. 第二显式溶剂在 GFN2 层也显著改变 IP/EA/排序，但它是不同的方法/定义层，不能与 ORCA C2 混算。")
    rep.append("4. 局域环境效应是否可加/是否存在配位数阈值：当前数据不可识别；需专门对照。")
    rep.append("5. 未启动新计算；历史负结果与 PROVISIONAL/MISSING 状态全部保留。\n")
    (OUT / "wp7_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP7 OK  explicit={len(exp_rows)} computed={len(computed)} missing={[r['molecule'] for r in missing]} "
          f"method_h={[r['h_method_ev'] for r in method_rows]}  step0_displace={step_rows[0]['n_dme_displaces_M'] if step_rows else None}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
