#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP2B: ranking-stability boundary (Q1, zero new calculations).

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP2B_20261217.md

Reads the WP2A CORE239 level table (GFN2 vs ORCA at the same optimised geometry)
and Repo B's B704 multi-conformer analysis (39 molecules).  Molecule-level
bootstrap (B=2000, seed 20261217) is used throughout: molecule pairs are NOT
treated as independent samples.

Outputs:
  outputs/physics_completion/open_research_2_0/wp2b_20261217/
    method_ranking_stability.csv
    method_pair_gap_flip_rates.csv
    method_family_b1_stratified.csv
    conformer_ranking.csv
    conformer_ranking_stability.csv
    wp2b_summary.json
    wp2b_report.md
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
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp2b_20261217"
WP2A = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp2a_20261217"

DATE_LABEL = "2026-12-17"
B = 2000
SEED = 20261217
K_TOP = 10
GAP_BINS = ((0.0, 0.05), (0.05, 0.2), (0.2, 0.5), (0.5, float("inf")))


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


def _topk_names(vals, names, k):
    order = np.argsort(-np.asarray(vals, dtype=float), kind="mergesort")
    out = []
    seen = set()
    for i in order:
        nm = names[i]
        if nm in seen:
            continue
        seen.add(nm)
        out.append(nm)
        if len(out) == k:
            break
    return set(out)


def _ranking_bootstrap(x, y, names, rng, k=K_TOP, n_boot=B):
    n = len(x)
    rhos, jacs = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        xs = np.asarray([x[i] for i in idx], dtype=float)
        ys = np.asarray([y[i] for i in idx], dtype=float)
        if len(set(xs.tolist())) < 2 or len(set(ys.tolist())) < 2:
            continue
        r = spearmanr(xs, ys).statistic
        if r is not None and math.isfinite(r):
            rhos.append(float(r))
        # top-k use row names aligned with the bootstrap rows; unique names
        nm = [names[i] for i in idx]
        tx = _topk_names(xs, nm, k)
        ty = _topk_names(ys, nm, k)
        jacs.append(len(tx & ty) / len(tx | ty) if (tx | ty) else None)
    return _ci(rhos), _ci(jacs)


def _pair_matrices(x, y, family):
    """Return precomputed symmetric matrices for pair-bootstrap."""
    n = len(x)
    iu, ju = np.triu_indices(n, 1)
    dx = np.asarray(x)[iu] - np.asarray(x)[ju]
    dy = np.asarray(y)[iu] - np.asarray(y)[ju]
    flip = (dx * dy < 0)
    med = float(np.median(np.abs(y)))
    gap = np.abs(dy) / (med if med > 0 else 1.0)
    bin_idx = np.full(len(dx), -1, dtype=int)
    for bi, (lo, hi) in enumerate(GAP_BINS):
        bin_idx[(gap >= lo) & (gap < hi)] = bi

    def _sym(mask):
        M = np.zeros((n, n), dtype=np.float64)
        M[iu[mask], ju[mask]] = 1.0
        M[ju[mask], iu[mask]] = 1.0
        return M

    matrices = {
        "all_pairs": _sym(np.ones(len(dx), dtype=bool)),
        "all_flips": _sym(flip),
        "bin_pairs": [], "bin_flips": [],
    }
    for bi in range(len(GAP_BINS)):
        in_bin = (bin_idx == bi)
        matrices["bin_pairs"].append(_sym(in_bin))
        matrices["bin_flips"].append(_sym(in_bin & flip))
    # family split within B1 (the near-degenerate bin)
    same = (np.asarray(family)[iu] == np.asarray(family)[ju])
    b1 = (bin_idx == 0)
    matrices["b1_same_pairs"] = _sym(b1 & same)
    matrices["b1_same_flips"] = _sym(b1 & same & flip)
    matrices["b1_diff_pairs"] = _sym(b1 & ~same)
    matrices["b1_diff_flips"] = _sym(b1 & ~same & flip)
    # point estimates
    point = {}
    for bi in range(len(GAP_BINS)):
        npair = int(matrices["bin_pairs"][bi].sum() / 2)
        nflip = int(matrices["bin_flips"][bi].sum() / 2)
        point[f"bin{bi+1}"] = {
            "n_pairs": npair, "n_flips": nflip,
            "flip_rate": (nflip / npair) if npair else None,
        }
    for tag in ("b1_same", "b1_diff"):
        npair = int(matrices[tag + "_pairs"].sum() / 2)
        nflip = int(matrices[tag + "_flips"].sum() / 2)
        point[tag] = {"n_pairs": npair, "n_flips": nflip,
                      "flip_rate": (nflip / npair) if npair else None}
    overall_pairs = int(matrices["all_pairs"].sum() / 2)
    overall_flips = int(matrices["all_flips"].sum() / 2)
    point["overall"] = {"n_pairs": overall_pairs, "n_flips": overall_flips,
                        "flip_rate": (overall_flips / overall_pairs) if overall_pairs else None}
    return matrices, point


def _pair_bootstrap(matrices, n, rng, n_boot=B):
    keys = ["all", "bin1", "bin2", "bin3", "bin4", "b1_same", "b1_diff"]
    rates = {k: [] for k in keys}
    pair_counts = {k: [] for k in keys}
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        u = np.unique(idx)
        v = np.zeros(n, dtype=np.float64)
        v[u] = 1.0
        def cnt(M):
            return float(0.5 * v @ M @ v)
        # overall
        npair = cnt(matrices["all_pairs"])
        nfl = cnt(matrices["all_flips"])
        if npair > 0:
            rates["all"].append(nfl / npair)
            pair_counts["all"].append(npair)
        for bi in range(4):
            npair = cnt(matrices["bin_pairs"][bi])
            nfl = cnt(matrices["bin_flips"][bi])
            if npair > 0:
                rates[f"bin{bi+1}"].append(nfl / npair)
                pair_counts[f"bin{bi+1}"].append(npair)
        for tag in ("b1_same", "b1_diff"):
            npair = cnt(matrices[tag + "_pairs"])
            nfl = cnt(matrices[tag + "_flips"])
            if npair > 0:
                rates[tag].append(nfl / npair)
                pair_counts[tag].append(npair)
    return rates, pair_counts


def main() -> int:
    desc_path = WP2A / "descriptor_levels_239.csv"
    b704_path = REPO_B / "outputs/b700/B704_conformers/B704_conformer_analysis.csv"
    if not desc_path.exists():
        raise SystemExit("missing WP2A descriptors; run WP2A first: %s" % desc_path)
    if not b704_path.exists():
        raise SystemExit("missing B704 conformer analysis: %s" % b704_path)

    desc = _read(desc_path)
    b704 = _read(b704_path)

    quantities = {
        "homo": ("homo_gfn2_ev", "homo_orca_sp_ev"),
        "lumo": ("lumo_gfn2_ev", "lumo_orca_sp_ev"),
        "gap": ("gap_gfn2_ev", "gap_orca_sp_ev"),
        "dipole": ("dipole_gfn2_D", "dipole_orca_sp_D"),
        "polarizability": ("polar_gfn2_au", "polar_orca_sp_au"),
    }

    rng = np.random.default_rng(SEED)
    summary = {
        "schema": "open_research_2_0.wp2b.ranking_boundary/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP2B_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "bootstrap": {"unit": "molecule", "n_boot": B, "seed": SEED,
                      "note": "molecule pairs are not treated as independent"},
        "gap_bins": [list(b) for b in GAP_BINS],
        "n_core": len(desc),
        "n_b704": len(b704),
    }

    # -------------------------------------------------- method-pair analysis --
    method_rows = []
    method_flip_rows = []
    method_family_rows = []
    method_results = {}
    for q, (kx, ky) in quantities.items():
        pairs = [(r, _f(r[kx]), _f(r[ky])) for r in desc]
        pairs = [(r, a, b) for r, a, b in pairs if a is not None and b is not None]
        names = [_s(r["inchikey"]) for r, _, _ in pairs]
        family = [_s(r.get("family")) for r, _, _ in pairs]
        x = [a for _, a, _ in pairs]
        y = [b for _, _, b in pairs]

        rho_point = float(spearmanr(x, y).statistic)
        rho_ci, jac_ci = _ranking_bootstrap(x, y, names, rng)
        tx = _topk_names(x, names, K_TOP)
        ty = _topk_names(y, names, K_TOP)
        jac_point = len(tx & ty) / len(tx | ty)

        matrices, point = _pair_matrices(x, y, family)
        boot_rates, _ = _pair_bootstrap(matrices, len(x), rng)

        rho_boot_ci = rho_ci
        jac_boot_ci = jac_ci
        overall_ci = _ci(boot_rates["all"])
        row = {
            "quantity": q, "n_molecules": len(x),
            "spearman_point": rho_point,
            "spearman_lo": rho_boot_ci["lo"], "spearman_hi": rho_boot_ci["hi"],
            "top_k": K_TOP,
            "top_k_jaccard_point": jac_point,
            "top_k_jaccard_lo": jac_boot_ci["lo"],
            "top_k_jaccard_hi": jac_boot_ci["hi"],
            "pair_flip_rate_point": point["overall"]["flip_rate"],
            "pair_flip_rate_lo": overall_ci["lo"],
            "pair_flip_rate_hi": overall_ci["hi"],
            "n_pairs_total": point["overall"]["n_pairs"],
            "n_flips_total": point["overall"]["n_flips"],
        }
        method_rows.append(row)

        bin_rates = {}
        for bi in range(4):
            k = f"bin{bi+1}"
            ci = _ci(boot_rates[k])
            bin_rates[k] = {
                "lo": GAP_BINS[bi][0], "hi": GAP_BINS[bi][1],
                "n_pairs": point[k]["n_pairs"], "n_flips": point[k]["n_flips"],
                "flip_rate": point[k]["flip_rate"],
                "flip_rate_lo": ci["lo"], "flip_rate_hi": ci["hi"],
            }
            method_flip_rows.append({
                "quantity": q, "bin": k,
                "gap_lo": GAP_BINS[bi][0],
                "gap_hi": ("inf" if GAP_BINS[bi][1] == float("inf") else GAP_BINS[bi][1]),
                "n_pairs": point[k]["n_pairs"],
                "n_flips": point[k]["n_flips"],
                "flip_rate": point[k]["flip_rate"],
                "flip_rate_lo": ci["lo"], "flip_rate_hi": ci["hi"],
            })
        # monotone non-increasing + B1 > 2*B4
        fr = [bin_rates[f"bin{i}"]["flip_rate"] for i in range(1, 5)]
        monotone = all(fr[i] is not None and fr[i + 1] is not None
                       and fr[i] >= fr[i + 1] - 1e-12 for i in range(3))
        ratio_ok = (fr[0] is not None and fr[3] is not None
                    and fr[0] > 2.0 * fr[3])
        method_results[q] = {
            "bin_rates": bin_rates,
            "monotone_nonincreasing": bool(monotone),
            "b1_over_b4_ratio": (fr[0] / fr[3]) if (fr[0] is not None and fr[3]) else None,
            "b1_gt_2xb4": bool(ratio_ok),
            "criterion_met": bool(monotone and ratio_ok),
        }

        # family stratified (point for all bins; CI for B1 same/diff)
        for bi in range(4):
            for tag in ("same", "diff"):
                if bi == 0:
                    p = point["b1_" + tag]
                    if tag == "same":
                        ci = _ci(boot_rates["b1_same"])
                    else:
                        ci = _ci(boot_rates["b1_diff"])
                else:
                    # point only for non-B1 bins (exploratory; documented)
                    # recompute masks directly
                    n = len(x)
                    iu, ju = np.triu_indices(n, 1)
                    dx = np.asarray(x)[iu] - np.asarray(x)[ju]
                    dy = np.asarray(y)[iu] - np.asarray(y)[ju]
                    flip = (dx * dy < 0)
                    med = float(np.median(np.abs(y)))
                    gap = np.abs(dy) / (med if med > 0 else 1.0)
                    inb = (gap >= GAP_BINS[bi][0]) & (gap < GAP_BINS[bi][1])
                    same = (np.asarray(family)[iu] == np.asarray(family)[ju])
                    mask = inb & (same if tag == "same" else ~same)
                    npair = int(mask.sum())
                    nflip = int((mask & flip).sum())
                    p = {"n_pairs": npair, "n_flips": nflip,
                         "flip_rate": (nflip / npair) if npair else None}
                    ci = {"lo": None, "hi": None, "median": None}
                method_family_rows.append({
                    "quantity": q, "bin": f"bin{bi+1}",
                    "family_group": tag,
                    "n_pairs": p["n_pairs"], "n_flips": p["n_flips"],
                    "flip_rate": p["flip_rate"],
                    "flip_rate_lo": ci["lo"], "flip_rate_hi": ci["hi"],
                    "note": ("bootstrap CI in B1" if bi == 0 else "point only (exploratory)"),
                })
        method_results[q]["family_b1"] = {
            "same": {"rate": point["b1_same"]["flip_rate"],
                     "ci": _ci(boot_rates["b1_same"])},
            "diff": {"rate": point["b1_diff"]["flip_rate"],
                     "ci": _ci(boot_rates["b1_diff"])},
        }

    _write_csv(OUT / "method_ranking_stability.csv", method_rows,
               list(method_rows[0].keys()))
    _write_csv(OUT / "method_pair_gap_flip_rates.csv", method_flip_rows,
               list(method_flip_rows[0].keys()))
    _write_csv(OUT / "method_family_b1_stratified.csv", method_family_rows,
               list(method_family_rows[0].keys()))

    n_met = sum(1 for q in quantities if method_results[q]["criterion_met"])
    h1_pass = n_met >= 4
    summary["H2B_1"] = {
        "passed": h1_pass,
        "n_quantities_met": n_met,
        "criterion": ">=4/5 quantities: monotone non-increasing flip rate across gap bins and B1 > 2*B4",
        "per_quantity": method_results,
    }

    # ------------------------------------------------------ B704 conformers ---
    conf_rows = []
    for r in b704:
        conf_rows.append({
            "inchikey": _s(r.get("inchikey")), "name": _s(r.get("name")),
            "family": _s(r.get("family")),
            "n_conformers": _s(r.get("n_conformers")),
            "single_dipole_D": _f(r.get("single_dipole_D")),
            "boltzmann_dipole_D": _f(r.get("boltzmann_dipole_D")),
            "dipole_shift_D": (None if _f(r.get("boltzmann_dipole_D")) is None
                               or _f(r.get("single_dipole_D")) is None
                               else _f(r.get("boltzmann_dipole_D")) - _f(r.get("single_dipole_D"))),
            "single_polar_au": _f(r.get("single_polarizability_au")),
            "boltzmann_polar_au": _f(r.get("boltzmann_polarizability_au")),
            "polar_shift_au": (None if _f(r.get("boltzmann_polarizability_au")) is None
                               or _f(r.get("single_polarizability_au")) is None
                               else _f(r.get("boltzmann_polarizability_au"))
                               - _f(r.get("single_polarizability_au"))),
            "dipole_spread_D": _f(r.get("dipole_spread_D")),
            "energy_range_kcal_mol": _f(r.get("energy_range_kcal_mol")),
        })
    _write_csv(OUT / "conformer_ranking.csv", conf_rows,
               list(conf_rows[0].keys()))

    conf_results = {}
    for q, (kx, ky) in (("dipole", ("single_dipole_D", "boltzmann_dipole_D")),
                        ("polarizability", ("single_polar_au", "boltzmann_polar_au"))):
        pairs = [(r, _f(r[kx]), _f(r[ky])) for r in conf_rows]
        pairs = [(r, a, b) for r, a, b in pairs if a is not None and b is not None]
        names = [_s(r["inchikey"]) for r, _, _ in pairs]
        x = [a for _, a, _ in pairs]
        y = [b for _, _, b in pairs]
        rho_point = float(spearmanr(x, y).statistic)
        rho_ci, jac_ci = _ranking_bootstrap(x, y, names, rng)
        tx = _topk_names(x, names, K_TOP)
        ty = _topk_names(y, names, K_TOP)
        jac_point = len(tx & ty) / len(tx | ty)
        fam = [_s(r.get("family")) for r, _, _ in pairs]
        matrices, point = _pair_matrices(x, y, fam)
        boot_rates, _ = _pair_bootstrap(matrices, len(x), rng)
        overall_ci = _ci(boot_rates["all"])
        methodish = {
            "n_molecules": len(x),
            "spearman_point": rho_point,
            "spearman_lo": rho_ci["lo"], "spearman_hi": rho_ci["hi"],
            "top_k": K_TOP,
            "top_k_jaccard_point": jac_point,
            "top_k_jaccard_lo": jac_ci["lo"], "top_k_jaccard_hi": jac_ci["hi"],
            "top_k_changed": bool(tx != ty),
            "pair_flip_rate_point": point["overall"]["flip_rate"],
            "pair_flip_rate_lo": overall_ci["lo"],
            "pair_flip_rate_hi": overall_ci["hi"],
        }
        conf_results[q] = methodish

    h3_pass = any((conf_results[q]["spearman_point"] < 0.95
                   or conf_results[q]["top_k_changed"])
                  for q in conf_results)
    summary["H2B_3"] = {
        "passed": h3_pass,
        "criterion": "at least one of dipole/polarizability: Spearman<0.95 OR top-10 set differs",
        "per_quantity": conf_results,
    }
    conf_stab_rows = []
    for q, v in conf_results.items():
        conf_stab_rows.append({"quantity": q, **v})
    if conf_stab_rows:
        _write_csv(OUT / "conformer_ranking_stability.csv", conf_stab_rows,
                   list(conf_stab_rows[0].keys()))

    # H2B-4 descriptive: shift vs flexibility
    h4 = {}
    for q, shift_key in (("dipole", "dipole_shift_D"),
                         ("polarizability", "polar_shift_au")):
        arr = [(abs(r[shift_key]), r["energy_range_kcal_mol"], r["dipole_spread_D"])
               for r in conf_rows if r[shift_key] is not None]
        if len(arr) >= 3:
            sh = [a for a, _, _ in arr]
            er = [b for _, b, _ in arr]
            sp = [c for _, _, c in arr]
            h4[q] = {
                "n": len(arr),
                "spearman_shift_vs_energy_range": float(spearmanr(sh, er).statistic),
                "spearman_shift_vs_dipole_spread": float(spearmanr(sh, sp).statistic),
            }
    summary["H2B_4_exploratory"] = h4

    summary["notes"] = [
        "Method-pair analysis compares GFN2 (WP2A final-singlepoint at optimised geometry) "
        "with ORCA r2SCAN-3c (same geometry).",
        "Bootstrap resamples molecules, not pairs; pairs sharing molecules remain dependent.",
        "H2B-2 family stratification is exploratory; B1 has bootstrap CI, other bins point only.",
        "Conformer analysis uses B704 39 molecules with >=2 conformers; single vs Boltzmann.",
        "No new calculations; historical H701-H703/OR-P6/Gate1/T6 untouched.",
    ]
    (OUT / "wp2b_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP2B 结果：排序稳定性的适用边界（Q1）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP2B_20261217.md`")
    rep.append("- 数据：WP2A CORE239 层级表 + Repo B B704 构象分析；零新计算")
    rep.append(f"- 依赖性处理：分子级 bootstrap（B={B}，种子 {SEED}）；分子对不作为独立样本。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H2B-1 | ≥4/5 量：翻转率随能隙箱非增，且 B1>2×B4 | 达标 {n_met}/5 | "
               f"**{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H2B-3 | 偶极或极化率：单构象 vs Boltzmann 的 ρ<0.95 或 Top-10 不同 | "
               f"偶极 ρ={_fmt(conf_results['dipole']['spearman_point'])}，"
               f"极化率 ρ={_fmt(conf_results['polarizability']['spearman_point'])} | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. H2B-1：能隙与排序翻转（CORE239）\n")
    rep.append("| 量 | n | ρ(GFN2,ORCA) [95% CI] | Top-10 Jaccard | 总体翻转率 [95% CI] | B1 | B4 | B1/B4 | 单调 | 达标 |")
    rep.append("|---|---:|---|---:|---|---:|---:|---:|---|---|")
    for r in method_rows:
        q = r["quantity"]
        mr = method_results[q]
        br = mr["bin_rates"]
        b1 = br["bin1"]["flip_rate"]
        b4 = br["bin4"]["flip_rate"]
        rep.append(f"| {q} | {r['n_molecules']} | {_fmt(r['spearman_point'])} "
                   f"[{_fmt(r['spearman_lo'])},{_fmt(r['spearman_hi'])}] | "
                   f"{_fmt(r['top_k_jaccard_point'])} | "
                   f"{_fmt(r['pair_flip_rate_point'])} "
                   f"[{_fmt(r['pair_flip_rate_lo'])},{_fmt(r['pair_flip_rate_hi'])}] | "
                   f"{_fmt(b1)} | {_fmt(b4)} | {_fmt(mr['b1_over_b4_ratio'],2)} | "
                   f"{'是' if mr['monotone_nonincreasing'] else '否'} | "
                   f"{'是' if mr['criterion_met'] else '否'} |")
    rep.append("")
    rep.append("**逐箱翻转率**（点估计；详见 `method_pair_gap_flip_rates.csv`）：\n")
    rep.append("| 量 | B1 | B2 | B3 | B4 |")
    rep.append("|---|---:|---:|---:|---:|")
    for r in method_rows:
        q = r["quantity"]
        br = method_results[q]["bin_rates"]
        rep.append("| %s | %s | %s | %s | %s |" % (
            q, *[_fmt(br[f"bin{i}"]["flip_rate"]) for i in range(1, 5)]))
    rep.append("")
    rep.append("## 2. H2B-2（探索性）：家族分层（B1 近简并箱）\n")
    rep.append("| 量 | 同族翻转率 [95% CI] | 跨族翻转率 [95% CI] |")
    rep.append("|---|---|---|")
    for r in method_rows:
        q = r["quantity"]
        fb = method_results[q]["family_b1"]
        rep.append(f"| {q} | {_fmt(fb['same']['rate'])} "
                   f"[{_fmt(fb['same']['ci']['lo'])},{_fmt(fb['same']['ci']['hi'])}] | "
                   f"{_fmt(fb['diff']['rate'])} "
                   f"[{_fmt(fb['diff']['ci']['lo'])},{_fmt(fb['diff']['ci']['hi'])}] |")
    rep.append("")
    rep.append("> 家族与能隙/大小共变；本表仅描述，不作 PASS/FAIL。\n")
    rep.append("## 3. H2B-3：构象处理与排序（B704，n=39）\n")
    rep.append("| 量 | ρ(single,Boltzmann) [95% CI] | Top-10 Jaccard | Top-10 改变 | 分子对翻转率 |")
    rep.append("|---|---|---:|---|---:|")
    for q, v in conf_results.items():
        rep.append(f"| {q} | {_fmt(v['spearman_point'])} "
                   f"[{_fmt(v['spearman_lo'])},{_fmt(v['spearman_hi'])}] | "
                   f"{_fmt(v['top_k_jaccard_point'])} | "
                   f"{'是' if v['top_k_changed'] else '否'} | "
                   f"{_fmt(v['pair_flip_rate_point'])} |")
    rep.append("")
    rep.append("**H2B-4（探索性）**：系综修正幅度与柔性指标的相关：\n")
    for q, v in h4.items():
        rep.append(f"- {q}: n={v['n']}，ρ(|shift|, energy_range)="
                   f"{_fmt(v['spearman_shift_vs_energy_range'])}，"
                   f"ρ(|shift|, dipole_spread)={_fmt(v['spearman_shift_vs_dipole_spread'])}")
    rep.append("")
    rep.append("## 4. 诚实结论\n")
    rep.append("1. 排序稳定性受**分子对能隙**控制的程度：看 H2B-1 的逐量结果；近简并对的翻转率"
               "应显著更高，但这不是“所有量都一样”。")
    rep.append("2. **分子对不是独立样本**：本 WP 的所有区间用分子级 bootstrap；不能把 28,441 对"
               "当独立观测来夸大显著性。")
    rep.append("3. 构象处理对排序的影响见 H2B-3；若 PASS，说明“单构象排名”在构象系综下不稳健。")
    rep.append("4. 家族效应（H2B-2）只作探索；不与能隙控制混淆。")
    rep.append("5. 结论仅适用于 CORE239/B704 及本协议；不外推到 W21-246 或液相。")
    rep.append("6. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp2b_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP2B OK  H2B1={'PASS' if h1_pass else 'FAIL'} ({n_met}/5)  "
          f"H2B3={'PASS' if h3_pass else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
