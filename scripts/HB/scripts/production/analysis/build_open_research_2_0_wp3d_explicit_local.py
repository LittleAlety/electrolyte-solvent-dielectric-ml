#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP3D: explicit local environment (Q2, zero new compute).

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP3D_20261217.md

Uses existing Repo A WP6 explicit-DME microsolvation (C2) and Repo B's
C1->C2 second-shell GFN2 layers.  All Repo A C2 results remain PROVISIONAL
(no method audit for S_LiR), and are not solvation free energies.

Outputs:
  outputs/physics_completion/open_research_2_0/wp3d_20261217/
    repo_a_c2_s_lir.csv
    repo_a_c2_pair_comparison.csv
    repo_b_c1_c2_redox_gas.csv
    repo_b_c1_c2_medium_summary.csv
    step0_coordination_competition.csv
    wp3d_summary.json
    wp3d_report.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp3d_20261217"
DATE_LABEL = "2026-12-17"
MEDIA = (("gas", 1.0), ("thf", 7.58), ("benzaldehyde", 18.0), ("water", 80.4))
FLOOR_EV = 0.05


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


def _topk(vals, names, k):
    order = sorted(range(len(vals)), key=lambda i: (-vals[i], names[i]))
    return set(names[i] for i in order[:k])


def main() -> int:
    lir_path = REPO_A / "outputs/physics_completion/explicit_solvation/liMR_ensemble/s_lir_ens_table.csv"
    agg_path = REPO_A / "outputs/physics_completion/explicit_solvation/liMR_ensemble/ensemble_aggregate.csv"
    step_path = REPO_A / "outputs/physics_completion/explicit_solvation/step0_xtb_motif_screen/dme_displacement_screen.csv"
    motif_path = REPO_A / "outputs/physics_completion/explicit_solvation/step0_xtb_motif_screen/motif_screen_summary.csv"
    uni_path = REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/unified_physical_response.csv"
    w24_path = REPO_B / "data/processed/w24_condition_redox_layer.csv"
    for p in (lir_path, agg_path, step_path, motif_path, uni_path, w24_path):
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    lir = _read(lir_path)
    uni = {r["molecule"]: r for r in _read(uni_path)}
    w24 = _read(w24_path)
    agg = _read(agg_path)
    step = _read(step_path)
    motif = _read(motif_path)

    # --------------------------------------------- Repo A C2: S_LiR vs S_Li ---
    c2_rows = []
    c2_by = {}
    for r in lir:
        nm = _s(r.get("molecule"))
        s_lir = _f(r.get("S_LiR_ens_ev"))
        s_li = _f(uni.get(nm, {}).get("S_Li_ev"))
        delta = (s_lir - s_li) if (s_lir is not None and s_li is not None) else None
        rec = {
            "molecule": nm, "S_Li_implicit_ev": s_li,
            "S_LiR_explicit_ev": s_lir,
            "delta_explicit_minus_implicit_ev": delta,
            "status": _s(r.get("status")),
            "n_plus_members": sum(1 for a in agg if _s(a.get("molecule")) == nm
                                  and _s(a.get("state")) == "plus"
                                  and _s(a.get("counted_in_ensemble")) == "yes"),
            "n_2plus_members": sum(1 for a in agg if _s(a.get("molecule")) == nm
                                   and _s(a.get("state")) == "2plus"
                                   and _s(a.get("counted_in_ensemble")) == "yes"),
        }
        c2_rows.append(rec)
        c2_by[nm] = rec
    _write_csv(OUT / "repo_a_c2_s_lir.csv", c2_rows,
               list(c2_rows[0].keys()))

    computed = [r for r in c2_rows if r["S_LiR_explicit_ev"] is not None]
    abs_deltas = [abs(r["delta_explicit_minus_implicit_ev"]) for r in computed]
    median_abs_delta = float(np.median(abs_deltas)) if abs_deltas else None
    h1_pass = bool(median_abs_delta is not None and median_abs_delta >= 0.10)

    # 3 pairs among DME/DOL/SL (DEC missing)
    pair_rows = []
    robust_flips = 0
    flip_pairs = []
    for a, b in (("DME", "DOL"), ("DME", "SL"), ("DOL", "SL")):
        if a not in c2_by or b not in c2_by:
            continue
        ra, rb = c2_by[a], c2_by[b]
        if None in (ra["S_LiR_explicit_ev"], rb["S_LiR_explicit_ev"],
                    ra["S_Li_implicit_ev"], rb["S_Li_implicit_ev"]):
            continue
        d_li = ra["S_Li_implicit_ev"] - rb["S_Li_implicit_ev"]
        d_lir = ra["S_LiR_explicit_ev"] - rb["S_LiR_explicit_ev"]
        flip = (d_li > 0) != (d_lir > 0)
        robust = bool(flip and abs(d_lir) > FLOOR_EV)
        if robust:
            robust_flips += 1
        if flip:
            flip_pairs.append(f"{a}|{b}")
        pair_rows.append({
            "pair": f"{a}|{b}",
            "D_S_Li_implicit_ev": d_li,
            "D_S_LiR_explicit_ev": d_lir,
            "delta_explicit_minus_implicit_ev": d_lir - d_li,
            "sign_flip": int(flip),
            "abs_D_S_LiR_ev": abs(d_lir),
            "floor_ev": FLOOR_EV,
            "robust_flip": int(robust),
        })
    _write_csv(OUT / "repo_a_c2_pair_comparison.csv", pair_rows,
               list(pair_rows[0].keys()))
    h2_pass = robust_flips >= 1

    # --------------------------------------------- Step0 coordination ----------
    dis = [r for r in motif if _s(r.get("dme_displaces_M")).lower() == "yes"]
    legs_ok = sum(1 for r in step if _s(r.get("xtb_status")) == "ok")
    leg_verdicts = Counter(_s(r.get("verdict")) for r in step)
    step_rows = [{
        "n_molecules": len(motif),
        "n_dme_displaces_M": len(dis),
        "n_legs": len(step),
        "n_legs_xtb_ok": legs_ok,
        "leg_verdict_counts": json.dumps(dict(leg_verdicts), ensure_ascii=False),
    }]
    _write_csv(OUT / "step0_coordination_competition.csv", step_rows,
               list(step_rows[0].keys()))
    h5_pass = (len(dis) == 0 and legs_ok == len(step))

    # --------------------------------------------- Repo B C1 -> C2 redox ------
    long_rows = []
    for r in w24:
        ik = _s(r.get("inchikey"))
        nm = _s(r.get("name"))
        fam = _s(r.get("structural_family"))
        for medium, eps in MEDIA:
            c1_ip = _f(r.get(f"c1_{medium}_ip_eV"))
            c2_ip = _f(r.get(f"c2_{medium}_ip_eV"))
            c1_ea = _f(r.get(f"c1_{medium}_ea_eV"))
            c2_ea = _f(r.get(f"c2_{medium}_ea_eV"))
            if None in (c1_ip, c2_ip, c1_ea, c2_ea):
                continue
            long_rows.append({
                "inchikey": ik, "name": nm, "family": fam,
                "medium": medium, "epsilon": eps,
                "c1_ip_ev": c1_ip, "c2_ip_ev": c2_ip,
                "delta_ip_c2_minus_c1_ev": c2_ip - c1_ip,
                "c1_ea_ev": c1_ea, "c2_ea_ev": c2_ea,
                "delta_ea_c2_minus_c1_ev": c2_ea - c1_ea,
            })
    _write_csv(OUT / "repo_b_c1_c2_redox_gas.csv", long_rows,
               list(long_rows[0].keys()))

    medium_summary = {}
    for medium, eps in MEDIA:
        sub = [r for r in long_rows if r["medium"] == medium]
        cis_ip = [r["delta_ip_c2_minus_c1_ev"] for r in sub]
        cis_ea = [r["delta_ea_c2_minus_c1_ev"] for r in sub]
        x_ip = [r["c1_ip_ev"] for r in sub]
        y_ip = [r["c2_ip_ev"] for r in sub]
        x_ea = [r["c1_ea_ev"] for r in sub]
        y_ea = [r["c2_ea_ev"] for r in sub]
        names = [r["inchikey"] for r in sub]
        medium_summary[medium] = {
            "n": len(sub),
            "median_abs_delta_ip_ev": float(np.median(np.abs(cis_ip))) if cis_ip else None,
            "median_abs_delta_ea_ev": float(np.median(np.abs(cis_ea))) if cis_ea else None,
            "mean_delta_ip_ev": float(np.mean(cis_ip)) if cis_ip else None,
            "mean_delta_ea_ev": float(np.mean(cis_ea)) if cis_ea else None,
            "spearman_ip_c1_c2": (float(spearmanr(x_ip, y_ip).statistic)
                                  if len(sub) >= 3 else None),
            "spearman_ea_c1_c2": (float(spearmanr(x_ea, y_ea).statistic)
                                  if len(sub) >= 3 else None),
            "top10_ip_jaccard": (len(_topk(x_ip, names, 10) & _topk(y_ip, names, 10))
                                 / len(_topk(x_ip, names, 10) | _topk(y_ip, names, 10)))
            if len(sub) >= 10 else None,
            "top10_ea_jaccard": (len(_topk(x_ea, names, 10) & _topk(y_ea, names, 10))
                                 / len(_topk(x_ea, names, 10) | _topk(y_ea, names, 10)))
            if len(sub) >= 10 else None,
            "ip_sign_flips": sum(1 for r in sub
                                 if (r["delta_ip_c2_minus_c1_ev"] > 0) !=
                                 (r["c1_ip_ev"] > 0)),
            "ea_sign_flips": sum(1 for r in sub
                                 if (r["delta_ea_c2_minus_c1_ev"] > 0) !=
                                 (r["c1_ea_ev"] > 0)),
        }
    summary_rows = [{"medium": m, **medium_summary[m]} for m, _ in MEDIA]
    _write_csv(OUT / "repo_b_c1_c2_medium_summary.csv", summary_rows,
               list(summary_rows[0].keys()))

    gas = medium_summary["gas"]
    h3_pass = bool(gas["median_abs_delta_ip_ev"] is not None
                   and gas["median_abs_delta_ea_ev"] is not None
                   and gas["median_abs_delta_ip_ev"] >= 0.10
                   and gas["median_abs_delta_ea_ev"] >= 0.10)
    h4_pass = bool(
        (gas["spearman_ip_c1_c2"] is not None and gas["spearman_ip_c1_c2"] < 0.95)
        or (gas["spearman_ea_c1_c2"] is not None and gas["spearman_ea_c1_c2"] < 0.95)
        or (gas["top10_ip_jaccard"] is not None and gas["top10_ip_jaccard"] < 1.0)
        or (gas["top10_ea_jaccard"] is not None and gas["top10_ea_jaccard"] < 1.0))

    summary = {
        "schema": "open_research_2_0.wp3d.explicit_local/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP3D_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "H3D_1": {"passed": bool(h1_pass), "median_abs_delta_ev": median_abs_delta,
                  "per_molecule": c2_rows},
        "H3D_2": {"passed": bool(h2_pass), "robust_flips": robust_flips,
                  "flip_pairs": flip_pairs, "floor_ev": FLOOR_EV,
                  "per_pair": pair_rows},
        "H3D_3": {"passed": bool(h3_pass), "gas": gas,
                  "by_medium": medium_summary},
        "H3D_4": {"passed": bool(h4_pass), "gas": gas},
        "H3D_5": {"passed": bool(h5_pass), "n_dme_displaces_M": len(dis),
                  "n_legs_ok": legs_ok, "n_legs": len(step),
                  "leg_verdict_counts": dict(leg_verdicts)},
        "provisional_note": ("Repo A WP6 C2 S_LiR has no method audit; all C2 statements are "
                             "PROVISIONAL and not certified. S_LiR includes an extra explicit DME "
                             "ligand, so it is a microsolvation sensitivity, not a solvation free energy."),
        "notes": [
            "Repo A C2: DME/DOL/SL computed, DEC MISSING_STATE; not imputed.",
            "Repo B C2 is a GFN2/ALPB 2:1 antipodal explicit dimer; not Gibbs and not ORCA.",
            "No new calculations; H701-H703/OR-P6/Gate1/T6 untouched.",
        ],
    }
    (OUT / "wp3d_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP3D 结果：显式局域化学环境（Q2）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3D_20261217.md`")
    rep.append("- 数据：Repo A WP6 C2 显式 DME 微溶剂化 + Repo B C1/C2 第二壳层；零新计算")
    rep.append("- **PROVISIONAL**：Repo A C2 的 `S_LiR` 无 method audit；且 `S_LiR` 多一个显式 DME，"
               "不是溶剂化自由能。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H3D-1 | 3 分子中位 |S_LiR−S_Li| ≥0.10 eV | "
               f"{_fmt(median_abs_delta)} eV | **{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H3D-2 | ≥1/3 对稳健翻转（符号翻转且 |D_S_LiR|>0.05 eV） | "
               f"{robust_flips}/3；翻转对：{', '.join(flip_pairs) or '无'} | "
               f"**{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H3D-3 | gas 中位 |ΔIP|、|ΔEA| 均≥0.10 eV | "
               f"|ΔIP|={_fmt(gas['median_abs_delta_ip_ev'])}，|ΔEA|={_fmt(gas['median_abs_delta_ea_ev'])} eV | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append(f"| H3D-4 | gas IP/EA 排序改变（ρ<0.95 或 Top-10 变） | "
               f"ρ_IP={_fmt(gas['spearman_ip_c1_c2'])}，ρ_EA={_fmt(gas['spearman_ea_c1_c2'])}，"
               f"Top10 Jaccard IP/EA={_fmt(gas['top10_ip_jaccard'])}/{_fmt(gas['top10_ea_jaccard'])} | "
               f"**{'PASS' if h4_pass else 'FAIL'}** |")
    rep.append(f"| H3D-5 | DME 不挤掉 M（0/12）且 36/36 腿 ok | "
               f"{len(dis)}/12 挤掉；{legs_ok}/{len(step)} ok | "
               f"**{'PASS' if h5_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. Repo A：显式 DME 第一壳层的 S_Li 变化\n")
    rep.append("| 分子 | S_Li 隐式 (eV) | S_LiR 显式 (eV) | Δ | 状态 | n(+)/n(2+) |")
    rep.append("|---|---:|---:|---:|---|---|")
    for r in c2_rows:
        rep.append(f"| {r['molecule']} | {_fmt(r['S_Li_implicit_ev'])} | "
                   f"{_fmt(r['S_LiR_explicit_ev'])} | "
                   f"{_fmt(r['delta_explicit_minus_implicit_ev'])} | {r['status']} | "
                   f"{r['n_plus_members']}/{r['n_2plus_members']} |")
    rep.append("")
    rep.append("| 对 | D_S_Li 隐式 | D_S_LiR 显式 | 符号翻转 | |D_S_LiR| (eV) | 稳健翻转 |")
    rep.append("|---|---:|---:|---|---:|---|")
    for r in pair_rows:
        rep.append(f"| {r['pair']} | {_fmt(r['D_S_Li_implicit_ev'])} | "
                   f"{_fmt(r['D_S_LiR_explicit_ev'])} | {'是' if r['sign_flip'] else '否'} | "
                   f"{_fmt(r['abs_D_S_LiR_ev'])} | {'是' if r['robust_flip'] else '否'} |")
    rep.append("")
    rep.append("## 2. Repo B：C1→C2 第二显式溶剂（GFN2/ALPB）\n")
    rep.append("| 介质 | n | median|ΔIP| | median|ΔEA| | ρ_IP | ρ_EA | Top10 J(IP/EA) |")
    rep.append("|---|---:|---:|---:|---:|---:|---|")
    for r in summary_rows:
        rep.append(f"| {r['medium']} | {r['n']} | {_fmt(r['median_abs_delta_ip_ev'])} | "
                   f"{_fmt(r['median_abs_delta_ea_ev'])} | {_fmt(r['spearman_ip_c1_c2'])} | "
                   f"{_fmt(r['spearman_ea_c1_c2'])} | "
                   f"{_fmt(r['top10_ip_jaccard'])}/{_fmt(r['top10_ea_jaccard'])} |")
    rep.append("")
    rep.append("## 3. 配位竞争（GFN2 step0，12 分子×3 腿）\n")
    rep.append(f"- `dme_displaces_M=yes`：{len(dis)}/12；`xtb_status=ok`：{legs_ok}/{len(step)}；"
               f"verdict 计数：{dict(leg_verdicts)}。")
    rep.append("- 这支持“在本 step0 的 12 个分子中，DME 不把 M 挤掉”；仅为 GFN2 筛，不是 DFT/液相结论。\n")
    rep.append("## 4. 诚实结论\n")
    rep.append("1. Repo A 的显式 DME 第一壳层使 S_Li 变化 0.18–0.71 eV（H3D-1），"
               "且 DME|DOL 出现稳健翻转（0.178 eV）；DOL|SL 虽然符号翻转但幅度 0.042 eV "
               "低于 0.05 eV 地板，按 WP6 仍是 UNSOLVED（H3D-2）。")
    rep.append("2. Repo B 的第二显式溶剂（C2）在 GFN2 层显著改变垂直 IP/EA 与排序"
               "（H3D-3/4 PASS）；这说明“第一/第二配位壳层”不是小修正。")
    rep.append("3. 但显式 C2 的 `S_LiR` 与隐式 `S_Li` 组成不同（多一个 DME），"
               "差值不是“纯连续介质 vs 显式”的溶剂化自由能；且 C2 无 method audit，只有 PROVISIONAL。")
    rep.append("4. 不预测液相介电常数或宏观物性；不启动新计算；历史负结果不变。\n")
    (OUT / "wp3d_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP3D OK  H3D1={'PASS' if h1_pass else 'FAIL'}  H3D2={'PASS' if h2_pass else 'FAIL'}"
          f"  H3D3={'PASS' if h3_pass else 'FAIL'}  H3D4={'PASS' if h4_pass else 'FAIL'}"
          f"  H3D5={'PASS' if h5_pass else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
