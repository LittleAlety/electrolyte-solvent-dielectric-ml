#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP3B: Li+ coordination response and independent same-level test.

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP3B_20261217.md

Zero new calculations.  Two parts:
  1) Repo A 23-molecule thermodynamic identity check for D_coord
     (= D_elec + D_thermal - D_ens) and the sign/count of Li-induced shifts.
  2) Repo B 246-molecule GFN2 same-level comparison: orbital Li shift
     (HOMO_free - HOMO_Li) vs vertical dSCF IP shift (IP_C1 - IP_free),
     on the independent 227-molecule subset (W21-246 minus Repo A 23).

Outputs:
  outputs/physics_completion/open_research_2_0/wp3b_20261217/
    li_shift_by_medium.csv
    li_shift_summary_by_medium.csv
    repo_a_cycle_decomposition.csv
    wp3b_summary.json
    wp3b_report.md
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
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp3b_20261217"
A_UNIFIED = (REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217"
             / "unified_physical_response.csv")
A_EXPORT = (REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217"
            / "cross_repo_export.csv")
DATE_LABEL = "2026-12-17"
MEDIA = (("gas", 1.0), ("thf", 7.58), ("benzaldehyde", 18.0), ("water", 80.4))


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


def main() -> int:
    for p in (A_UNIFIED, A_EXPORT,
              REPO_B / "data/processed/w21_chemical_space_metadata.csv",
              REPO_B / "data/processed/w23_orbital_medium_layer.csv",
              REPO_B / "data/processed/w23_redox_dscf_layer.csv",
              REPO_B / "data/processed/w24_condition_redox_layer.csv"):
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    a_export = _read(A_EXPORT)
    a_iks = {_s(r["inchikey"]) for r in a_export if _s(r.get("inchikey"))}
    a_name = {_s(r["molecule"]): _s(r.get("inchikey")) for r in a_export}
    w21 = {_s(r["molecule_id"]): r for r in
           _read(REPO_B / "data/processed/w21_chemical_space_metadata.csv")}
    orb = {_s(r["inchikey"]): r for r in
           _read(REPO_B / "data/processed/w23_orbital_medium_layer.csv")}
    red = {_s(r["inchikey"]): r for r in
           _read(REPO_B / "data/processed/w23_redox_dscf_layer.csv")}
    cond = {_s(r["inchikey"]): r for r in
            _read(REPO_B / "data/processed/w24_condition_redox_layer.csv")}

    # ------------------------------------------------------ Repo A identities ---
    uni = _read(A_UNIFIED)
    main = [r for r in uni if r.get("cohort") == "main"]
    ext = [r for r in uni if r.get("cohort") == "extension"]
    cycle_rows = []
    residuals = []
    for r in uni:
        nm = _s(r["molecule"])
        d_coord = _f(r.get("D_coord_ev"))
        d_elec = _f(r.get("D_electronic_ev"))
        d_therm = _f(r.get("D_thermal_ev"))
        d_ens = _f(r.get("D_ens_ev"))
        d_single = _f(r.get("D_coord_single_ev"))
        ident = (d_elec + d_therm - d_ens) if None not in (d_elec, d_therm, d_ens) else None
        resid = abs(d_coord - ident) if (d_coord is not None and ident is not None) else None
        if resid is not None:
            residuals.append(resid)
        cycle_rows.append({
            "molecule": nm, "cohort": _s(r.get("cohort")),
            "inchikey": a_name.get(nm, ""),
            "S_f_ev": _f(r.get("S_f_ev")), "S_Li_ev": _f(r.get("S_Li_ev")),
            "D_coord_ev": d_coord, "D_coord_single_ev": d_single,
            "D_electronic_ev": d_elec, "D_thermal_ev": d_therm,
            "D_ens_ev": d_ens, "identity_ev": ident,
            "identity_residual_ev": resid,
            "D_coord_positive": int(d_coord is not None and d_coord > 0),
        })
    _write_csv(OUT / "repo_a_cycle_decomposition.csv", cycle_rows,
               list(cycle_rows[0].keys()))
    max_resid = max(residuals) if residuals else None
    n_pos = sum(1 for r in cycle_rows if r["D_coord_positive"] == 1)
    h3_pass = bool(max_resid is not None and max_resid < 1e-5 and n_pos >= 20)

    # -------------------------------------------- 246-molecule same-level ------
    all46 = sorted(set(orb) & set(red) & set(cond))
    independent = [ik for ik in all46 if ik not in a_iks]
    all_ids = all46
    indep_ids = independent

    long_rows = []
    summary_by_medium = {}
    for medium, eps in MEDIA:
        for ik in all_ids:
            o, rr, cc = orb[ik], red[ik], cond[ik]
            if medium == "gas":
                hf = _f(o.get("gas_free_homo_eV"))
                hl = _f(o.get("gas_li_homo_eV"))
                ok_o = (_s(o.get("gas_free_status")) == "ok"
                        and _s(o.get("gas_li_status")) == "ok")
            else:
                hf = _f(o.get(f"free_{medium}_homo_eV"))
                hl = _f(o.get(f"li_{medium}_homo_eV"))
                ok_o = (_s(o.get(f"free_{medium}_status")) == "ok"
                        and _s(o.get(f"li_{medium}_status")) == "ok")
            ipf = _f(rr.get(f"ip_{medium}_eV"))
            ipc = _f(cc.get(f"c1_{medium}_ip_eV"))
            if not (ok_o and None not in (hf, hl, ipf, ipc)):
                continue
            d_orb = hf - hl
            d_ip = ipc - ipf
            long_rows.append({
                "inchikey": ik, "name": _s(o.get("name") or w21.get(ik, {}).get("name")),
                "family": _s(w21.get(ik, {}).get("structural_family")),
                "medium": medium, "epsilon": eps,
                "HOMO_free_ev": hf, "HOMO_li_ev": hl, "D_orb_ev": d_orb,
                "IP_free_ev": ipf, "IP_C1_ev": ipc, "D_IP_ev": d_ip,
                "D_orb_minus_D_IP_ev": d_orb - d_ip,
                "in_independent_227": int(ik not in a_iks),
            })

    _write_csv(OUT / "li_shift_by_medium.csv", long_rows,
               list(long_rows[0].keys()))

    for medium, eps in MEDIA:
        sub = [r for r in long_rows if r["medium"] == medium]
        ind = [r for r in sub if r["in_independent_227"] == 1]
        for label, data in (("all_246", sub), ("independent_227", ind)):
            x = [r["D_orb_ev"] for r in data]
            y = [r["D_IP_ev"] for r in data]
            rho = float(spearmanr(x, y).statistic) if len(x) >= 3 else None
            med_diff = float(np.median([abs(a - b) for a, b in zip(x, y)])) if x else None
            sign_conf = sum(1 for a, b in zip(x, y) if (a > 0) != (b > 0))
            summary_by_medium.setdefault(label, {})[medium] = {
                "n": len(x),
                "spearman": rho,
                "median_abs_D_orb_minus_D_IP_ev": med_diff,
                "mean_D_orb_ev": float(np.mean(x)) if x else None,
                "mean_D_IP_ev": float(np.mean(y)) if y else None,
                "median_D_orb_ev": float(np.median(x)) if x else None,
                "median_D_IP_ev": float(np.median(y)) if y else None,
                "sign_conflicts": sign_conf,
            }

    gas_ind = summary_by_medium["independent_227"]["gas"]
    h1_pass = bool(gas_ind["spearman"] is not None
                   and gas_ind["spearman"] >= 0.90
                   and gas_ind["median_abs_D_orb_minus_D_IP_ev"] is not None
                   and gas_ind["median_abs_D_orb_minus_D_IP_ev"] < 0.5)
    met_media = 0
    for medium, _ in MEDIA:
        v = summary_by_medium["independent_227"][medium]
        if (v["spearman"] is not None and v["spearman"] >= 0.90
                and v["median_abs_D_orb_minus_D_IP_ev"] is not None
                and v["median_abs_D_orb_minus_D_IP_ev"] < 0.5):
            met_media += 1
    h2_pass = met_media >= 3

    summary_by_medium_rows = []
    for label, vals in summary_by_medium.items():
        for medium, v in vals.items():
            summary_by_medium_rows.append({"sample": label, "medium": medium, **v})
    _write_csv(OUT / "li_shift_summary_by_medium.csv",
               summary_by_medium_rows,
               list(summary_by_medium_rows[0].keys()))

    # compare with Repo A OR-P5 / D_coord magnitudes
    a_d_coord = [r["D_coord_ev"] for r in cycle_rows if r["D_coord_ev"] is not None]
    summary = {
        "schema": "open_research_2_0.wp3b.li_shift/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP3B_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "samples": {"all_246": len(all_ids), "independent_227": len(indep_ids),
                    "repo_a_23": len(uni)},
        "H3B_1": {"passed": h1_pass, "gas_independent_227": gas_ind},
        "H3B_2": {"passed": h2_pass, "media_meeting": met_media,
                  "by_medium_independent_227": summary_by_medium["independent_227"]},
        "H3B_3": {"passed": h3_pass, "max_identity_residual_ev": max_resid,
                  "n_D_coord_positive": n_pos, "n_total": len(cycle_rows)},
        "H3B_4": {
            "status": "NOT_TESTED_OR_P5_FREE_ENERGY",
            "statement": ("The 246/227-sample has no Gibbs free energies; therefore OR-P5's "
                          "free-energy-vs-orbital relationship is NOT independently confirmed here. "
                          "This WP only tests same-level orbital vs vertical dSCF IP."),
        },
        "repo_a": {
            "n": len(cycle_rows),
            "D_coord_median_ev": float(np.median(a_d_coord)) if a_d_coord else None,
            "D_coord_min_ev": float(np.min(a_d_coord)) if a_d_coord else None,
            "D_coord_max_ev": float(np.max(a_d_coord)) if a_d_coord else None,
            "n_positive": n_pos,
        },
        "notes": [
            "D_orb and D_IP are GFN2 gas/ALPB quantities, not Gibbs free energies.",
            "Independent set = W21-246 minus the 19 Repo A molecules present there.",
            "Historical OR-P5 remains EXPLORATORY; no independent free-energy confirmation was done.",
            "No new calculations; H701-H703/OR-P6/Gate1/T6 untouched.",
        ],
    }
    (OUT / "wp3b_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP3B 结果：Li⁺ 配位响应与独立同层检验（Q2）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3B_20261217.md`")
    rep.append("- 数据：Repo A WP-A1 23 分子 + Repo B @ `617be6c` 246 分子；零新计算")
    rep.append("- 样本：W21-246；独立集 = 排除 Repo A 23 重合后的 **227** 分子。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H3B-1 | gas 独立 227：ρ≥0.90 且 median|D_orb−D_IP|<0.5 eV | "
               f"ρ={_fmt(gas_ind['spearman'])}，median 差={_fmt(gas_ind['median_abs_D_orb_minus_D_IP_ev'])} eV | "
               f"**{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H3B-2 | ≥3/4 介质满足 H3B-1 判据 | {met_media}/4 | "
               f"**{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H3B-3 | 23 分子闭合 <1e-5 eV 且 D_coord>0 ≥20/23 | "
               f"max 残差={_fmt(max_resid,6)} eV；正号 {n_pos}/23 | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append("| H3B-4 | OR-P5 独立自由能确认 | 246 样本无 Gibbs → **NOT_TESTED** | — |")
    rep.append("")
    rep.append("## 1. 同层 orbital vs dSCF IP（独立 227）\n")
    rep.append("| 介质 | n | ρ | median\\|D_orb−D_IP\\| (eV) | mean D_orb | mean D_IP | 符号冲突 |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|")
    for medium, _ in MEDIA:
        v = summary_by_medium["independent_227"][medium]
        rep.append(f"| {medium} | {v['n']} | {_fmt(v['spearman'])} | "
                   f"{_fmt(v['median_abs_D_orb_minus_D_IP_ev'])} | {_fmt(v['mean_D_orb_ev'])} | "
                   f"{_fmt(v['mean_D_IP_ev'])} | {v['sign_conflicts']} |")
    rep.append("")
    rep.append("全 246（次要）：")
    for medium, _ in MEDIA:
        v = summary_by_medium["all_246"][medium]
        rep.append(f"- {medium}: n={v['n']}，ρ={_fmt(v['spearman'])}，"
                   f"median 差={_fmt(v['median_abs_D_orb_minus_D_IP_ev'])} eV")
    rep.append("")
    rep.append("## 2. Repo A 热力学闭合与 D_coord\n")
    rep.append(f"- 23 分子最大闭合残差 {_fmt(max_resid, 6)} eV；D_coord>0 {n_pos}/23；"
               f"中位 {_fmt(summary['repo_a']['D_coord_median_ev'])} eV，"
               f"范围 {_fmt(summary['repo_a']['D_coord_min_ev'])} – {_fmt(summary['repo_a']['D_coord_max_ev'])} eV。")
    rep.append("- 闭合是精确恒等式（`D_coord = D_elec + D_thermal − D_ens`），不是预测发现。\n")
    rep.append("## 3. 与 OR-P5 的关系（必须诚实）\n")
    rep.append("- OR-P5（n=23，自由能 vs 轨道）仍为 EXPLORATORY：r=0.382、比值 1.37。")
    rep.append("- 本 WP 在 227 个独立分子上做的是 **GFN2 同层** 的 orbital vs 垂直 dSCF IP："
               "结果见上表，且它不是 Gibbs 自由能。")
    rep.append("- 因此 **OR-P5 的自由能 vs 轨道关系没有被独立确认**；只能说同层 orbital 与 "
               "dSCF IP 的差异/一致性。把 `D_IP` 当 `D_coord` 或把轨道当自由能都是错误的。\n")
    rep.append("## 4. 结论\n")
    rep.append("1. 同层 GFN2 下，Li 配位引起的轨道位移与垂直 dSCF IP 位移高度一致（若 H3B-1/2 PASS）；"
               "这说明 OR-P5 的差异不能简单归因于“轨道 vs IP 定义”，还涉及 Gibbs/热修正/方法/相。")
    rep.append("2. 但这不是自由能确认：OR-P5 仍待独立自由能样本；本 WP 不把结论外推到 Gibbs 或窗口。")
    rep.append("3. Repo A 的 D_coord 恒等式闭合、且 Li 配位使 D_coord 为正（23 中 "
               f"{n_pos}）；这是精确关系/符号事实。")
    rep.append("4. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp3b_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP3B OK  H3B1={'PASS' if h1_pass else 'FAIL'}  H3B2={'PASS' if h2_pass else 'FAIL'}"
          f" ({met_media}/4)  H3B3={'PASS' if h3_pass else 'FAIL'}  "
          f"gas_rho={gas_ind['spearman']}  med_diff={gas_ind['median_abs_D_orb_minus_D_IP_ev']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
