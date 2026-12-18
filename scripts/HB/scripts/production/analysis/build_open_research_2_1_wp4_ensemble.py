#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP4: reference-conformer vs true ensemble statistical contribution.

Rebuilds the G_primary -> G_min -> G_ensemble decomposition from the committed
production ensemble artefacts (Repo A), independently of the historical report.

Definitions (kcal/mol, then eV):
  C_reference = G_min - G_primary
  C_statistical = G_ensemble - G_min
  C_total = G_ensemble - G_primary = C_reference + C_statistical
For the four-state thermodynamic cycle, D_coord contributions are formed from
the same state-level C terms.  Historical D_ens = D_coord_primary - D_ensemble
= -C_total_D (Repo convention).

Outputs:
  outputs/physics_completion/open_research_2_1/wp4_20261217/
    wp4_state_decomposition.csv
    wp4_molecule_decomposition.csv
    wp4_conformer_weights.csv
    wp4_min_comparison.csv
    wp4_ranking_recheck.csv
    wp4_pair_flips.csv
    wp4_summary.json
    wp4_report.md
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs/physics_completion/open_research_2_1/wp4_20261217"
ENS = REPO / "outputs/physics_completion/ensembles"
BASE_20 = REPO / "outputs/physics_completion/open_research_2_0"
DATE_LABEL = "2026-12-17"
EH_TO_EV = 27.211386245988
KCAL_TO_EV = 1.0 / 23.06054783061903
EH_TO_KCAL = EH_TO_EV / KCAL_TO_EV
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")
R_KCAL = 0.00198720425864083


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v, default=None):
    try:
        x = float(v)
        return x if math.isfinite(x) else default
    except (TypeError, ValueError):
        return default


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    structures = _read(ENS / "production_ensemble_structures.csv")
    labels = _read(ENS / "production_ensemble_labels.csv")
    weights = _read(ENS / "production_ensemble_weights.csv")
    unified = {r["molecule"]: r for r in _read(
        REPO / "outputs/physics_completion/open_research/wp_a1_20261217/unified_physical_response.csv")}

    # maps
    struct = {r["member_key"]: r for r in structures}
    primary = {}
    for r in structures:
        if r.get("member_role") == "primary" and r.get("g_single_eh"):
            primary[(r["name"], r["slot"])] = {
                "member_key": r["member_key"],
                "G_primary_kcal": _f(r["g_single_eh"]) * EH_TO_KCAL,
                "electronic_eh": _f(r["electronic_eh"]),
            }
    lab = {(r["name"], r["state"]): r for r in labels}
    w_by = {}
    for r in weights:
        w_by.setdefault((r["name"], r["slot"]), []).append(r)

    state_rows = []
    weights_rows = []
    min_rows = []
    for (nm, st), labrow in sorted(lab.items()):
        p = primary.get((nm, st))
        if p is None:
            raise SystemExit("missing primary for %s/%s" % (nm, st))
        ws = w_by.get((nm, st), [])
        gs = [(_f(w["g_single_kcal"]), w) for w in ws]
        gs = [(g, w) for g, w in gs if g is not None]
        ws_sum = sum(_f(w["boltzmann_weight"], 0.0) for w in ws)
        w2 = sum((_f(w["boltzmann_weight"], 0.0) / ws_sum) ** 2 for w in ws) if ws_sum > 0 else None
        n_eff = (1.0 / w2) if (w2 and w2 > 0) else None
        pn = [(max(_f(w["boltzmann_weight"], 0.0) / ws_sum, 1e-300)) for w in ws] if ws_sum > 0 else []
        entropy = (-R_KCAL * sum(x * math.log(x) for x in pn)) if pn else None
        # min conformers by free energy and electronic energy among selected members
        min_free = min(gs, key=lambda t: t[0])[1] if gs else None
        elec = []
        for _, w in gs:
            s = struct.get(w["member_key"])
            if s and _f(s.get("electronic_eh")) is not None:
                elec.append((_f(s["electronic_eh"]), w))
        min_e = min(elec, key=lambda t: t[0])[1] if elec else None
        min_rows.append({
            "molecule": nm, "state": st,
            "primary_member": p["member_key"],
            "min_free_member": min_free["member_key"] if min_free else "",
            "min_electronic_member": min_e["member_key"] if min_e else "",
            "primary_is_min_free": int(bool(min_free and min_free["member_key"] == p["member_key"])),
            "min_electronic_is_min_free": int(bool(min_free and min_e and min_e["member_key"] == min_free["member_key"])),
            "min_free_method": "g_single(kcal)",
            "min_electronic_method": "electronic_eh(Hartree)",
        })
        # conformer weights
        for w in ws:
            s = struct.get(w["member_key"], {})
            weights_rows.append({
                "molecule": nm, "state": st, "member_key": w["member_key"],
                "attempt": w.get("attempt", ""), "g_single_kcal": _f(w["g_single_kcal"]),
                "boltzmann_weight": _f(w["boltzmann_weight"]),
                "normalized_weight": (_f(w["boltzmann_weight"], 0.0) / ws_sum) if ws_sum > 0 else None,
                "electronic_eh": _f(s.get("electronic_eh")),
                "g_single_eh": _f(w.get("g_single_eh")),
                "is_primary": int(w["member_key"] == p["member_key"]),
                "is_min_free": int(bool(min_free and w["member_key"] == min_free["member_key"])),
                "is_min_electronic": int(bool(min_e and w["member_key"] == min_e["member_key"])),
            })

        g_pri = p["G_primary_kcal"]
        g_min = _f(labrow.get("g_min_kcal"))
        g_ens = _f(labrow.get("g_ensemble_kcal"))
        c_ref = (g_min - g_pri) if (g_min is not None and g_pri is not None) else None
        c_stat = (g_ens - g_min) if (g_ens is not None and g_min is not None) else None
        c_total = (g_ens - g_pri) if (g_ens is not None and g_pri is not None) else None
        state_rows.append({
            "molecule": nm, "mol_id": labrow.get("mol_id", ""), "state": st,
            "n_members": int(_f(labrow.get("n_members"), 0) or 0),
            "n_unique": int(_f(labrow.get("n_unique"), 0) or 0),
            "n_eff": n_eff, "conformer_entropy_cal_mol_K": entropy,
            "G_primary_kcal": g_pri, "G_min_kcal": g_min, "G_ensemble_kcal": g_ens,
            "C_reference_kcal": c_ref, "C_statistical_kcal": c_stat, "C_total_kcal": c_total,
            "C_reference_ev": c_ref * KCAL_TO_EV if c_ref is not None else None,
            "C_statistical_ev": c_stat * KCAL_TO_EV if c_stat is not None else None,
            "C_total_ev": c_total * KCAL_TO_EV if c_total is not None else None,
            "offset_primary_minus_min_kcal": (-c_ref) if c_ref is not None else None,
            "lowering_min_minus_ensemble_kcal": (-c_stat) if c_stat is not None else None,
            "primary_is_min": int(abs(c_ref) < 1e-7) if c_ref is not None else None,
            "coverage_status": labrow.get("coverage_status", ""),
            "pool_limited": labrow.get("pool_limited", ""),
            "limitation_reason": labrow.get("limitation_reason", ""),
        })

    _write_csv(OUT / "wp4_state_decomposition.csv", state_rows,
               list(state_rows[0].keys()))
    _write_csv(OUT / "wp4_conformer_weights.csv", weights_rows,
               list(weights_rows[0].keys()))
    _write_csv(OUT / "wp4_min_comparison.csv", min_rows,
               list(min_rows[0].keys()))

    by_ms = {(r["molecule"], r["state"]): r for r in state_rows}
    names = sorted({r["molecule"] for r in state_rows})
    mol_rows = []
    for nm in names:
        r = unified[nm]
        def c(state, key):
            return by_ms[(nm, state)][key]
        # D_coord from each G level
        d_pri = ((c("LiM_2plus", "G_primary_kcal") - c("LiM_plus", "G_primary_kcal"))
                 - (c("M_plus", "G_primary_kcal") - c("M", "G_primary_kcal"))) * KCAL_TO_EV
        d_min = ((c("LiM_2plus", "G_min_kcal") - c("LiM_plus", "G_min_kcal"))
                 - (c("M_plus", "G_min_kcal") - c("M", "G_min_kcal"))) * KCAL_TO_EV
        d_ens = ((c("LiM_2plus", "G_ensemble_kcal") - c("LiM_plus", "G_ensemble_kcal"))
                 - (c("M_plus", "G_ensemble_kcal") - c("M", "G_ensemble_kcal"))) * KCAL_TO_EV
        c_ref_d = ((c("LiM_2plus", "C_reference_ev") - c("LiM_plus", "C_reference_ev"))
                   - (c("M_plus", "C_reference_ev") - c("M", "C_reference_ev")))
        c_stat_d = ((c("LiM_2plus", "C_statistical_ev") - c("LiM_plus", "C_statistical_ev"))
                    - (c("M_plus", "C_statistical_ev") - c("M", "C_statistical_ev")))
        c_total_d = ((c("LiM_2plus", "C_total_ev") - c("LiM_plus", "C_total_ev"))
                     - (c("M_plus", "C_total_ev") - c("M", "C_total_ev")))
        hist_single = _f(r.get("D_coord_single_ev"))
        hist_ens = _f(r.get("D_coord_ev"))
        hist_D_ens = _f(r.get("D_ens_ev"))
        hist_D_elec = _f(r.get("D_electronic_ev"))
        mol_rows.append({
            "molecule": nm, "family": r.get("family", ""), "cohort": r.get("cohort", ""),
            "D_coord_primary_ev": d_pri, "D_coord_min_ev": d_min, "D_coord_ensemble_ev": d_ens,
            "C_reference_D_ev": c_ref_d, "C_statistical_D_ev": c_stat_d,
            "C_total_D_ev": c_total_d,
            "historical_D_coord_single_ev": hist_single,
            "historical_D_coord_ensemble_ev": hist_ens,
            "historical_D_ens_ev": hist_D_ens,
            "residual_primary_vs_historical_single_ev": (d_pri - hist_single) if hist_single is not None else None,
            "residual_ensemble_vs_historical_ev": (d_ens - hist_ens) if hist_ens is not None else None,
            "residual_C_total_vs_historical_minus_Dens_ev": (c_total_d + hist_D_ens) if hist_D_ens is not None else None,
            "D_elec_ev": hist_D_elec,
        })
    _write_csv(OUT / "wp4_molecule_decomposition.csv", mol_rows,
               list(mol_rows[0].keys()))

    # ranking recheck: primary / min / ensemble
    rankings = []
    for key, label in (("D_coord_primary_ev", "primary"),
                       ("D_coord_min_ev", "min"),
                       ("D_coord_ensemble_ev", "ensemble")):
        vals = {r["molecule"]: r[key] for r in mol_rows}
        order = sorted(vals, key=lambda k: vals[k], reverse=True)
        for rank, nm in enumerate(order, 1):
            rankings.append((label, nm, rank, vals[nm]))
    top6 = {}
    rank_key = {"primary": "D_coord_primary_ev", "min": "D_coord_min_ev",
                "ensemble": "D_coord_ensemble_ev"}
    for label in ("primary", "min", "ensemble"):
        vals = {r["molecule"]: r[rank_key[label]] for r in mol_rows}
        top6[label] = set(sorted(vals, key=lambda k: vals[k], reverse=True)[:6])
    jacc = {}
    for a, b in (("primary", "ensemble"), ("min", "ensemble"), ("primary", "min")):
        jacc[f"{a}_vs_{b}"] = len(top6[a] & top6[b]) / len(top6[a] | top6[b])
    rank_rows = []
    for nm in names:
        pr = next(t[2] for t in rankings if t[0] == "primary" and t[1] == nm)
        mn = next(t[2] for t in rankings if t[0] == "min" and t[1] == nm)
        en = next(t[2] for t in rankings if t[0] == "ensemble" and t[1] == nm)
        rank_rows.append({"molecule": nm, "rank_primary": pr, "rank_min": mn, "rank_ensemble": en,
                          "in_top6_primary": int(nm in top6["primary"]),
                          "in_top6_min": int(nm in top6["min"]),
                          "in_top6_ensemble": int(nm in top6["ensemble"])})
    _write_csv(OUT / "wp4_ranking_recheck.csv", rank_rows, list(rank_rows[0].keys()))

    # pair flips primary -> ensemble and min -> ensemble
    pair_rows = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            da = next(r for r in mol_rows if r["molecule"] == a)
            db = next(r for r in mol_rows if r["molecule"] == b)
            def order(s, k):
                va, vb = s[k], s[k]
                return va, vb
            pa = {k: (da[k] > db[k]) - (da[k] < db[k]) for k in
                  ("D_coord_primary_ev", "D_coord_min_ev", "D_coord_ensemble_ev")}
            for from_k, to_k, label in (
                    ("D_coord_primary_ev", "D_coord_ensemble_ev", "primary_to_ensemble"),
                    ("D_coord_min_ev", "D_coord_ensemble_ev", "min_to_ensemble")):
                sign_from = pa[from_k]
                sign_to = pa[to_k]
                pair_rows.append({"pair": f"{a}|{b}", "transition": label,
                                  "flip": int(sign_from != sign_to),
                                  "delta_primary_ev": da["D_coord_primary_ev"] - db["D_coord_primary_ev"],
                                  "delta_min_ev": da["D_coord_min_ev"] - db["D_coord_min_ev"],
                                  "delta_ensemble_ev": da["D_coord_ensemble_ev"] - db["D_coord_ensemble_ev"]})
    _write_csv(OUT / "wp4_pair_flips.csv", pair_rows, list(pair_rows[0].keys()))
    flip_counts = Counter((r["transition"], r["flip"]) for r in pair_rows)

    # TMP-specific
    tmp_states = [r for r in state_rows if r["molecule"] == "TMP"]
    tmp_mol = next(r for r in mol_rows if r["molecule"] == "TMP")
    tmp = {
        "states": {r["state"]: {k: r[k] for k in
                                ("G_primary_kcal", "G_min_kcal", "G_ensemble_kcal",
                                 "C_reference_kcal", "C_statistical_kcal", "C_total_kcal",
                                 "n_eff", "conformer_entropy_cal_mol_K", "coverage_status")}
                  for r in tmp_states},
        "molecule": {k: tmp_mol[k] for k in
                     ("D_coord_primary_ev", "D_coord_min_ev", "D_coord_ensemble_ev",
                      "C_reference_D_ev", "C_statistical_D_ev", "C_total_D_ev",
                      "historical_D_ens_ev")},
    }

    # summary diagnostics
    c_ref_abs = [abs(r["C_reference_D_ev"]) for r in mol_rows]
    c_stat_abs = [abs(r["C_statistical_D_ev"]) for r in mol_rows]
    ref_dominates = sum(1 for r in mol_rows if abs(r["C_reference_D_ev"]) > abs(r["C_statistical_D_ev"]))
    stat_dominates = sum(1 for r in mol_rows if abs(r["C_statistical_D_ev"]) > abs(r["C_reference_D_ev"]))
    historical_over = []
    for r in mol_rows:
        # historical D_ens magnitude vs statistical contribution magnitude
        historical_over.append(abs(r["historical_D_ens_ev"]) - abs(r["C_statistical_D_ev"]))
    max_primary_res = max(abs(r["residual_primary_vs_historical_single_ev"]) for r in mol_rows)
    max_ens_res = max(abs(r["residual_ensemble_vs_historical_ev"]) for r in mol_rows)
    max_sign_res = max(abs(r["residual_C_total_vs_historical_minus_Dens_ev"]) for r in mol_rows)
    n_state = len(state_rows)
    c_stat_small = sum(1 for r in state_rows if abs(r["C_statistical_ev"] or 0) < 0.01)
    n_effs = [r["n_eff"] for r in state_rows if r["n_eff"] is not None]
    min_compare = Counter((r["primary_is_min_free"], r["min_electronic_is_min_free"]) for r in min_rows)

    summary = {
        "schema": "open_research_2_1.wp4.ensemble_decomposition/v1",
        "date": DATE_LABEL,
        "n_molecules": len(names), "n_states": n_state,
        "definitions": {
            "C_reference": "G_min - G_primary",
            "C_statistical": "G_ensemble - G_min",
            "C_total": "G_ensemble - G_primary",
            "D_coord": "(G_LiM2+ - G_LiM+) - (G_M+ - G_M)",
            "historical_D_ens": "D_coord_primary - D_coord_ensemble = -C_total_D",
        },
        "validation": {
            "max_primary_vs_historical_single_ev": max_primary_res,
            "max_ensemble_vs_historical_ev": max_ens_res,
            "max_C_total_plus_historical_D_ens_ev": max_sign_res,
        },
        "reference_vs_statistical": {
            "n_reference_dominates": ref_dominates,
            "n_statistical_dominates": stat_dominates,
            "n_ties": len(mol_rows) - ref_dominates - stat_dominates,
            "median_abs_C_reference_D_ev": float(np.median(c_ref_abs)),
            "median_abs_C_statistical_D_ev": float(np.median(c_stat_abs)),
            "max_abs_C_reference_D_ev": float(max(c_ref_abs)),
            "max_abs_C_statistical_D_ev": float(max(c_stat_abs)),
            "n_historical_D_ens_magnitude_exceeds_statistical": int(sum(1 for x in historical_over if x > 1e-6)),
            "max_historical_D_ens_minus_statistical_abs_ev": float(max(historical_over)),
        },
        "state_level": {
            "n_eff_min": min(n_effs), "n_eff_max": max(n_effs),
            "n_eff_median": float(np.median(n_effs)),
            "n_states_with_abs_C_statistical_lt_0.01_ev": c_stat_small,
            "coverage_status_counts": dict(Counter(r["coverage_status"] for r in state_rows)),
            "pool_limited_counts": dict(Counter(r["pool_limited"] for r in state_rows)),
            "primary_is_min_free_counts": dict(Counter(str(r["primary_is_min_free"]) for r in min_rows)),
            "min_electronic_is_min_free_counts": dict(Counter(str(r["min_electronic_is_min_free"]) for r in min_rows)),
        },
        "ranking": {
            "top6": {k: sorted(v) for k, v in top6.items()},
            "top6_jaccard": jacc,
            "flip_primary_to_ensemble": flip_counts.get(("primary_to_ensemble", 1), 0),
            "flip_min_to_ensemble": flip_counts.get(("min_to_ensemble", 1), 0),
            "n_pairs": len(pair_rows) // 2,
        },
        "TMP": tmp,
        "notes": [
            "Primary = production primary structure; min = lowest g_single among selected members; ensemble = Boltzmann aggregate.",
            "C_total = C_reference + C_statistical; D contributions use the same four-state signs.",
            "Historical D_ens is the negative of C_total_D; it can be dominated by reference selection.",
            "Conformer search coverage is incomplete for many states (pool_limited); results are conditional on the registered pool.",
        ],
    }
    (OUT / "wp4_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # report
    def fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP4 结果：参考构象偏差与真实系综统计贡献\n")
    rep.append(f"- 日期：{DATE_LABEL}；数据：Repo A 严格系综产物（12 分子 × 4 态）")
    rep.append("- 定义：`C_reference=G_min−G_primary`，`C_statistical=G_ensemble−G_min`，"
               "`C_total=C_reference+C_statistical`；历史 `D_ens = D_primary − D_ensemble = −C_total_D`。\n")
    rep.append("## 0. 结论\n")
    rep.append(f"- 12/12 分子的主构象 G 与历史 single 口径一致（最大残差 {max_primary_res:.2e} eV）；"
               f"ensemble 与历史 D_coord 最大残差 {max_ens_res:.2e} eV；"
               f"`−C_total_D` 与历史 D_ens 最大残差 {max_sign_res:.2e} eV。")
    rep.append(f"- 参考构象选择主导（|C_ref_D|>|C_stat_D|）**{ref_dominates}/12** 分子；"
               f"真实统计主导（|C_stat_D|>|C_ref_D|）**{stat_dominates}/12**；"
               f"历史 |D_ens| 大于 |C_stat_D| 的分子 **{summary['reference_vs_statistical']['n_historical_D_ens_magnitude_exceeds_statistical']}/12**。")
    rep.append(f"- 状态级：n_eff 中位 {summary['state_level']['n_eff_median']:.3f}（范围 "
               f"{min(n_effs):.2f}–{max(n_effs):.2f}）；{c_stat_small}/{n_state} 个状态的 |C_statistical|<0.01 eV；"
               "多数分子只有 1–2 个有效构象，真实统计贡献有限。")
    rep.append(f"- TMP：`D_primary={tmp_mol['D_coord_primary_ev']:.3f}`、`D_min={tmp_mol['D_coord_min_ev']:.3f}`、"
               f"`D_ensemble={tmp_mol['D_coord_ensemble_ev']:.3f}` eV；"
               f"`C_ref_D={tmp_mol['C_reference_D_ev']:.3f}`、`C_stat_D={tmp_mol['C_statistical_D_ev']:.3f}`、"
               f"`C_total_D={tmp_mol['C_total_D_ev']:.3f}` eV。")
    rep.append(f"- TMP LiM+：G_primary−G_min = **{tmp['states']['LiM_plus']['G_primary_kcal'] - tmp['states']['LiM_plus']['G_min_kcal']:.3f} kcal**，"
               f"G_min−G_ensemble = **{tmp['states']['LiM_plus']['G_min_kcal'] - tmp['states']['LiM_plus']['G_ensemble_kcal']:.3f} kcal**；"
               "历史 TMP/SL 翻转主要来自参考构象选择而非真实统计。\n")
    rep.append("## 1. 逐状态分解（关键行）\n")
    rep.append("| 分子 | 态 | n_eff | G_primary | G_min | G_ensemble | C_ref | C_stat | C_total |")
    rep.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for nm in names:
        for st in STATES:
            r = by_ms[(nm, st)]
            rep.append(f"| {nm} | {st} | {fmt(r['n_eff'],2)} | {fmt(r['G_primary_kcal'])} | "
                       f"{fmt(r['G_min_kcal'])} | {fmt(r['G_ensemble_kcal'])} | "
                       f"{fmt(r['C_reference_kcal'])} | {fmt(r['C_statistical_kcal'])} | {fmt(r['C_total_kcal'])} |")
    rep.append("")
    rep.append("## 2. 分子级 D_coord 分解\n")
    rep.append("| 分子 | D_primary | D_min | D_ensemble | C_ref_D | C_stat_D | C_total_D | hist D_ens |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for r in mol_rows:
        rep.append(f"| {r['molecule']} | {fmt(r['D_coord_primary_ev'])} | {fmt(r['D_coord_min_ev'])} | "
                   f"{fmt(r['D_coord_ensemble_ev'])} | {fmt(r['C_reference_D_ev'])} | "
                   f"{fmt(r['C_statistical_D_ev'])} | {fmt(r['C_total_D_ev'])} | "
                   f"{fmt(r['historical_D_ens_ev'])} |")
    rep.append("")
    rep.append("## 3. 历史排序复核\n")
    rep.append(f"- Top-6 集合：primary={sorted(top6['primary'])}；ensemble={sorted(top6['ensemble'])}；"
               f"Jaccard={jacc['primary_vs_ensemble']:.3f}。")
    rep.append(f"- 66 对中 primary→ensemble 翻转 **{flip_counts.get(('primary_to_ensemble',1),0)}** 对；"
               f"min→ensemble 翻转 **{flip_counts.get(('min_to_ensemble',1),0)}** 对。")
    rep.append("- 这说明历史“系综修正”在部分分子上把参考构象偏移计入了统计效应；"
               "排序结论在 TMP/SL 等边界分子上应改写为“参考构象选择贡献为主”。\n")
    rep.append("## 4. 构象搜索完整性与适用域\n")
    rep.append(f"- coverage 状态：{summary['state_level']['coverage_status_counts']}；"
               f"pool_limited：{summary['state_level']['pool_limited_counts']}。")
    rep.append(f"- primary 是最低 free-energy 构象的状态比例：{summary['state_level']['primary_is_min_free_counts']}；"
               f"最低电子能构象=最低自由能构象的比例：{summary['state_level']['min_electronic_is_min_free_counts']}。")
    rep.append("- 多数状态存在 pool_limited（单 basin/无可注册额外构象/all_extras_deduplicated_to_primary），"
               "因此 C_statistical 是“已注册构象池内”的统计贡献，不等于完整构象空间；"
               "结论只在当前冻结轨迹与构象搜索协议下成立。")
    rep.append("- 参考构象偏移对 TMP 等异常分子的历史系综效应有实质贡献；"
               "不能把历史 D_ens 全部解释为真实统计系综效应。\n")
    (OUT / "wp4_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP4 OK  n={len(names)} states={n_state}  max_primary_res={max_primary_res:.2e} "
          f"max_ens_res={max_ens_res:.2e}  sign_res={max_sign_res:.2e}  ref_dom={ref_dominates}/12 "
          f"stat_dom={stat_dominates}/12  flips={flip_counts}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
