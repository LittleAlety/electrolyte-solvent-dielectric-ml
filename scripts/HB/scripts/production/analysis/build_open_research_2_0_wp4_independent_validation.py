#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP4: independent external validation (Q1/Q2 transfer).

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP4_20261217.md

Zero new calculations.  Uses Repo B's external redox datasets at anchor 617be6c:
  - Batt-P30K (wB97X-V/def2-TZVPPD/SMD 18.5): HOMO and IP
  - RX-392: IP vs oxidation_free_energy; EA vs reduction_free_energy
after removing overlaps with Repo A23 / W21-246 / CORE239 and restricting to
neutral single-component RDKit-valid molecules.

Outputs:
  outputs/physics_completion/open_research_2_0/wp4_20261217/
    wp4_validation_filter_summary.csv
    wp4_batt_homo_ip.csv
    wp4_rx_ip_ox.csv
    wp4_rx_ea_red.csv
    wp4_power_analysis.csv
    wp4_summary.json
    wp4_report.md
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
from rdkit import Chem, RDLogger
from scipy.stats import norm, spearmanr

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

RDLogger.DisableLog("rdApp.*")

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp4_20261217"
DATE_LABEL = "2026-12-17"
B = 2000
SEED = 20261217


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


def _ci(vals):
    a = np.asarray([v for v in vals if v is not None and math.isfinite(v)], dtype=float)
    if len(a) == 0:
        return {"lo": None, "hi": None, "median": None}
    return {"lo": float(np.percentile(a, 2.5)),
            "hi": float(np.percentile(a, 97.5)),
            "median": float(np.median(a))}


def _spearman_ci(x, y, rng, n_boot=B):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rho = float(spearmanr(x, y).statistic)
    vals = []
    n = len(x)
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        xs, ys = x[idx], y[idx]
        if len(set(xs.tolist())) < 2 or len(set(ys.tolist())) < 2:
            continue
        r = spearmanr(xs, ys).statistic
        if r is not None and math.isfinite(r):
            vals.append(float(r))
    return rho, _ci(vals)


def _median_by_ik(rows, fields):
    group = {}
    for r in rows:
        ik = _s(r.get("inchikey"))
        if not ik:
            continue
        group.setdefault(ik, []).append(r)
    out = []
    for ik, rs in group.items():
        rec = {"inchikey": ik}
        for f in fields:
            vals = [_f(r.get(f)) for r in rs]
            vals = [v for v in vals if v is not None]
            rec[f] = float(np.median(vals)) if vals else None
        smi = next((_s(r.get("smiles")) for r in rs if _s(r.get("smiles"))), "")
        rec["smiles"] = smi
        rec["name"] = next((_s(r.get("name")) for r in rs if _s(r.get("name"))), "")
        out.append(rec)
    return out


def _neutral_filter(recs):
    kept, reasons = [], Counter()
    for r in recs:
        smi = r["smiles"]
        if not smi:
            reasons["no_smiles"] += 1
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            reasons["invalid_smiles"] += 1
            continue
        if "." in smi:
            reasons["salt_or_ion_pair"] += 1
            continue
        if Chem.GetFormalCharge(mol) != 0:
            reasons["charged"] += 1
            continue
        kept.append(r)
    return kept, reasons


def main() -> int:
    redox_path = REPO_B / "data/processed/redox_merged.csv"
    if not redox_path.exists():
        raise SystemExit("missing input: %s" % redox_path)
    rows = _read(redox_path)

    # exclusion universe
    a23 = {_s(r["inchikey"]) for r in
           _read(REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv")}
    w21 = {_s(r["molecule_id"]) for r in
           _read(REPO_B / "data/processed/w21_chemical_space_metadata.csv")}
    core = set(json.loads((REPO_B / "outputs/design01/core239_inchikeys.json").read_text(encoding="utf-8")))
    exclude = a23 | w21 | core

    rng = np.random.default_rng(SEED)
    filter_rows = []

    def prepare(source, fields, target_fields):
        src = [r for r in rows if _s(r.get("source")) == source]
        recs = _median_by_ik(src, fields)
        # require target fields non-null
        recs = [r for r in recs if all(r[f] is not None for f in target_fields)]
        n_before = len(recs)
        not_excluded = [r for r in recs if r["inchikey"] not in exclude]
        n_after_excl = len(not_excluded)
        kept, reasons = _neutral_filter(not_excluded)
        filter_rows.append({
            "source": source, "n_before_exclusion": n_before,
            "n_excluded_by_overlap": n_before - n_after_excl,
            "n_after_overlap_exclusion": n_after_excl,
            "n_kept_neutral_single": len(kept),
            "filter_reasons": json.dumps(dict(reasons), ensure_ascii=False),
        })
        return kept

    # ---------------------------------------------------------- H4-1 Batt ----
    batt_fields = ["HOMO", "IP"]
    batt = prepare("Batt-P30K", batt_fields, ["HOMO", "IP"])
    # per-molecule output
    batt_rows = []
    for r in batt:
        batt_rows.append({
            "inchikey": r["inchikey"], "name": r["name"], "smiles": r["smiles"],
            "HOMO_ev": r["HOMO"], "IP_ev": r["IP"],
            "neg_HOMO_ev": -r["HOMO"],
        })
    _write_csv(OUT / "wp4_batt_homo_ip.csv", batt_rows,
               list(batt_rows[0].keys()))
    x = [-r["HOMO"] for r in batt]
    y = [r["IP"] for r in batt]
    rho1, ci1 = _spearman_ci(x, y, rng)
    h1_pass = rho1 >= 0.80

    # ---------------------------------------------------------- H4-2 RX -------
    rx_ip = prepare("RX-392", ["IP", "oxidation_free_energy"],
                    ["IP", "oxidation_free_energy"])
    rx_ip_rows = [{"inchikey": r["inchikey"], "name": r["name"], "smiles": r["smiles"],
                   "IP_ev": r["IP"],
                   "oxidation_free_energy_ev": r["oxidation_free_energy"]}
                  for r in rx_ip]
    _write_csv(OUT / "wp4_rx_ip_ox.csv", rx_ip_rows,
               list(rx_ip_rows[0].keys()))
    x2 = [r["IP"] for r in rx_ip]
    y2 = [r["oxidation_free_energy"] for r in rx_ip]
    rho2, ci2 = _spearman_ci(x2, y2, rng)
    h2_pass = abs(rho2) >= 0.80

    # ---------------------------------------------------------- H4-3 RX EA ----
    rx_ea = prepare("RX-392", ["EA", "reduction_free_energy"],
                    ["EA", "reduction_free_energy"])
    rx_ea_rows = [{"inchikey": r["inchikey"], "name": r["name"], "smiles": r["smiles"],
                   "EA_ev": r["EA"],
                   "reduction_free_energy_ev": r["reduction_free_energy"]}
                  for r in rx_ea]
    _write_csv(OUT / "wp4_rx_ea_red.csv", rx_ea_rows,
               list(rx_ea_rows[0].keys()))
    x3 = [r["EA"] for r in rx_ea]
    y3 = [r["reduction_free_energy"] for r in rx_ea]
    rho3, ci3 = _spearman_ci(x3, y3, rng)
    h3_pass = abs(rho3) >= 0.80

    # RX-392 is prepared twice (IP/ox and EA/red); keep one filter row per source
    seen_src = set()
    unique_filter_rows = []
    for r in filter_rows:
        if r["source"] in seen_src:
            continue
        seen_src.add(r["source"])
        unique_filter_rows.append(r)
    filter_rows = unique_filter_rows
    _write_csv(OUT / "wp4_validation_filter_summary.csv", filter_rows,
               list(filter_rows[0].keys()))

    # ------------------------------------------------------- power analysis ---
    r0 = 0.382
    zr = math.atanh(r0)
    z_alpha = norm.ppf(0.975)
    z_power = norm.ppf(0.80)
    n_required = ((z_alpha + z_power) / zr) ** 2 + 3
    power_rows = []
    for n in (12, 24, 36, 52, 60, 80):
        zstat = zr * math.sqrt(max(n - 3, 0))
        power = norm.cdf(zstat - z_alpha) + norm.cdf(-zstat - z_alpha)
        power_rows.append({"n": n, "power_to_detect_r_0.382": float(power)})
    _write_csv(OUT / "wp4_power_analysis.csv", power_rows,
               list(power_rows[0].keys()))

    # ---------------------------------------- candidate pool for future Li test
    wp3b_pool = (REPO_A / "outputs/physics_completion/open_research_2_0"
                 / "wp3b_20261217/li_shift_by_medium.csv")
    candidate_pool = []
    pool_families = Counter()
    if wp3b_pool.exists():
        for r in _read(wp3b_pool):
            if r.get("medium") != "gas" or r.get("in_independent_227") != "1":
                continue
            candidate_pool.append({
                "inchikey": r.get("inchikey"), "name": r.get("name"),
                "family": r.get("family"),
                "D_orb_ev": r.get("D_orb_ev"), "D_IP_ev": r.get("D_IP_ev"),
                "D_orb_minus_D_IP_ev": r.get("D_orb_minus_D_IP_ev"),
            })
            pool_families[_s(r.get("family"))] += 1
        if candidate_pool:
            _write_csv(OUT / "wp4_li_candidate_pool.csv", candidate_pool,
                       list(candidate_pool[0].keys()))

    # ------------------------------------------------------------- summary ----
    summary = {
        "schema": "open_research_2_0.wp4.independent_validation/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP4_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "excluded_universe": {"n_A23": len(a23), "n_W21": len(w21),
                              "n_CORE239": len(core),
                              "n_union": len(exclude)},
        "filters": filter_rows,
        "H4_1": {"passed": bool(h1_pass), "n": len(batt),
                 "spearman_negHOMO_IP": rho1, "spearman_ci": ci1,
                 "threshold": 0.80},
        "H4_2": {"passed": bool(h2_pass), "n": len(rx_ip),
                 "spearman_IP_oxfree": rho2, "spearman_ci": ci2,
                 "threshold_abs": 0.80},
        "H4_3": {"passed": bool(h3_pass), "n": len(rx_ea),
                 "spearman_EA_redfree": rho3, "spearman_ci": ci3,
                 "threshold_abs": 0.80},
        "H4_4": {
            "status": "NOT_TESTED_ORP5_LI_FREE_ENERGY",
            "statement": ("These external datasets test orbital->IP and IP->free-energy "
                          "rank chains, not the Li-coordination Gibbs free energy vs orbital "
                          "relation. OR-P5 remains EXPLORATORY."),
        },
        "power_analysis": {
            "r_assumed": r0, "alpha_two_sided": 0.05, "target_power": 0.80,
            "n_required_approx": float(n_required),
            "note": ("A 12-24 molecule new Li-state sample is underpowered to detect r~0.38; "
                     "a larger sample (~52+) or a larger effect target is required."),
        },
        "candidate_pool_for_future_li_test": {
            "n": len(candidate_pool),
            "families": dict(pool_families),
            "note": ("Independent W21-227 pool with existing low-level Li orbital/IP data. "
                     "No confirmatory selection was frozen because 12-24 is underpowered; "
                     "a future >=52-molecule prereg is recommended for r~0.38."),
        },
        "notes": [
            "Neutral single-component filter uses RDKit on the stored SMILES.",
            "Overlap exclusion is at InChIKey level with A23/W21-246/CORE239.",
            "Batt-P30K/RX-392 are wB97X-V/def2-TZVPPD/SMD(18.5), not Repo A protocol.",
            "No new calculations; historical failures unchanged.",
        ],
    }
    (OUT / "wp4_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP4 结果：跨分子独立验证（Q1/Q2 迁移）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP4_20261217.md`")
    rep.append("- 数据：Repo B `redox_merged` 的 Batt-P30K 与 RX-392（只读）；零新计算")
    rep.append(f"- 排除集（InChIKey）：A23 {len(a23)} ∪ W21 {len(w21)} ∪ CORE239 {len(core)} = "
               f"{len(exclude)}；并过滤中性单分子（RDKit）。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H4-1 | 独立 Batt-P30K：ρ(−HOMO,IP)≥0.80 | n={len(batt)}，ρ={_fmt(rho1)} "
               f"[{_fmt(ci1['lo'])},{_fmt(ci1['hi'])}] | **{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H4-2 | 独立 RX-392：|ρ(IP,ox_free)|≥0.80 | n={len(rx_ip)}，ρ={_fmt(rho2)} "
               f"[{_fmt(ci2['lo'])},{_fmt(ci2['hi'])}] | **{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H4-3 | 独立 RX-392：|ρ(EA,red_free)|≥0.80 | n={len(rx_ea)}，ρ={_fmt(rho3)} "
               f"[{_fmt(ci3['lo'])},{_fmt(ci3['hi'])}] | **{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append("| H4-4 | OR-P5 独立 Li 自由能确认 | 外部数据无 Li 态 Gibbs → **NOT_TESTED** | — |")
    rep.append("")
    rep.append("## 1. 过滤与样本\n")
    rep.append("| source | 排除前 | 与 A/W21/CORE 重合 | 排除后 | 中性单分子保留 | 过滤原因 |")
    rep.append("|---|---:|---:|---:|---:|---|")
    for r in filter_rows:
        rep.append(f"| {r['source']} | {r['n_before_exclusion']} | {r['n_excluded_by_overlap']} | "
                   f"{r['n_after_overlap_exclusion']} | {r['n_kept_neutral_single']} | "
                   f"{r['filter_reasons']} |")
    rep.append("")
    rep.append("## 2. 外部独立数据上的排序链\n")
    rep.append(f"- Batt-P30K：−HOMO vs IP，ρ={_fmt(rho1)}（n={len(batt)}）。")
    rep.append(f"- RX-392：IP vs oxidation_free_energy，ρ={_fmt(rho2)}（n={len(rx_ip)}）。")
    rep.append(f"- RX-392：EA vs reduction_free_energy，ρ={_fmt(rho3)}（n={len(rx_ea)}）。")
    rep.append("> 这是外部 wB97X-V/def2-TZVPPD/SMD(18.5) 数据；不是 Repo A 协议，也不是 Li 配位。\n")
    rep.append("## 3. 与 OR-P5 的关系（必须诚实）\n")
    rep.append("- H4-1/H4-2/H4-3 只检验“轨道→IP”和“IP→氧化自由能”的排序链，"
               "以及还原侧的 EA→还原自由能；**没有** Li 配位的 Gibbs 自由能。")
    rep.append("- 因此即使它们 PASS，也**不能**把 OR-P5（Li 配位自由能 vs 轨道，n=23，r=0.382）"
               "升级为确认；OR-P5 仍是 EXPLORATORY。")
    rep.append("- 外部大样本若显示轨道→IP 与 IP→自由能排序强，则 OR-P5 的低相关更可能是"
               "Li 配位/小样本/协议差异，而不是“轨道排序普遍无用”；反之则说明轨道排序"
               "本身在外部数据上也不稳定。\n")
    rep.append("## 4. 新样本设计：功效分析（仅设计，不执行）\n")
    rep.append(f"- 若目标效应 |r|=0.382，双侧 α=0.05、80% 功效约需 n≈**{n_required:.1f}** 个分子。")
    rep.append("- 12–24 个新分子的功效（见 `wp4_power_analysis.csv`）：")
    for r in power_rows:
        rep.append(f"  - n={r['n']}: power={_fmt(r['power_to_detect_r_0.382'],3)}")
    rep.append("- 结论：12–24 个新分子不足以在 r=0.382 下达到 80% 功效；若要独立确认 OR-P5，"
               "需要约 52+ 个分子，或把目标改为更大的效应/更明确的区间判据。"
               "这是“科学问题/功效决定规模”的直接含义，不是为凑数而扩大。")
    rep.append(f"- 可用的独立候选池（W21-227 中现有低层 Li 数据齐全者）：n={len(candidate_pool)}；"
               f"家族计数：{dict(pool_families)}。")
    rep.append("- **未冻结 12–24 的确认性样本**：在功效不足的情况下冻结小样本会违背预注册纪律；"
               "该池留给未来 ≥52 分子或更大效应目标的预注册。\n")
    rep.append("## 5. 诚实结论\n")
    rep.append("1. 外部 Batt-P30K（~2.9 万中性单分子）中 −HOMO 与 IP 的排序关系见 H4-1；"
               "RX-392（~381 独立中性）中 IP/EA 与氧化/还原自由能的排序关系见 H4-2/H4-3。")
    rep.append("2. 这些结果不外推到 Li 配位；OR-P5 仍需独立 Li 态自由能样本（NOT_TESTED）。")
    rep.append("3. 若 H4-1/H4-2/H4-3 PASS：轨道→IP→自由能的排序链在外部数据上成立；"
               "OR-P5 的异常更应归因于 Li 配位/小样本/不同协议，而不能泛化为“轨道排序无用”。")
    rep.append("4. 功效分析表明 12–24 个新分子不足以确认 r≈0.38 的 OR-P5；需要 ~52+ 或更大效应。")
    rep.append("5. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp4_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP4 OK  H4-1 rho={rho1} (n={len(batt)})  H4-2 rho={rho2} (n={len(rx_ip)})  "
          f"H4-3 rho={rho3} (n={len(rx_ea)})  n_required={n_required:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
