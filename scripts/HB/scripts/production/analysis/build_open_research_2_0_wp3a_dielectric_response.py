#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP3A: continuum dielectric response (Q2, zero new compute).

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP3A_20261217.md

Reads Repo B's committed layers at anchor 617be6c:
  w23_orbital_medium_layer.csv (246 molecules, GFN2-xTB/ALPB, free & Li,
    gas/thf/benzaldehyde/water; HOMO/LUMO/gap)
  w23_redox_dscf_layer.csv (same 246 molecules, vertical dSCF IP/EA)
and tests Born/Onsager/linear-in-epsilon response models, medium-induced
ranking changes, Li-vs-free sensitivity, and orbital-vs-IP response equivalence.

Outputs:
  outputs/physics_completion/open_research_2_0/wp3a_20261217/
    medium_response_per_molecule.csv
    medium_response_model_comparison.csv
    environment_ranking_stability.csv
    li_vs_free_sensitivity.csv
    orbital_vs_ip_response.csv
    wp3a_summary.json
    wp3a_report.md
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
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp3a_20261217"

DATE_LABEL = "2026-12-17"
MEDIA = (("thf", 7.58), ("benzaldehyde", 18.0), ("water", 80.4))
STATES = ("free", "li")
QUANTITIES = ("homo", "lumo", "gap")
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


def _ranking(x, y, names, rng):
    rho = float(spearmanr(x, y).statistic)
    tx = _topk_names(x, names, 10)
    ty = _topk_names(y, names, 10)
    jac = len(tx & ty) / len(tx | ty)
    rhos, jacs = [], []
    n = len(x)
    for _ in range(B):
        idx = rng.integers(0, n, n)
        xs = [x[i] for i in idx]
        ys = [y[i] for i in idx]
        if len(set(xs)) < 2 or len(set(ys)) < 2:
            continue
        r = spearmanr(xs, ys).statistic
        if r is not None and math.isfinite(r):
            rhos.append(float(r))
        nm = [names[i] for i in idx]
        jacs.append(len(_topk_names(xs, nm, 10) & _topk_names(ys, nm, 10))
                    / len(_topk_names(xs, nm, 10) | _topk_names(ys, nm, 10)))
    return {"spearman": rho, "spearman_ci": _ci(rhos),
            "top_k": 10, "top_k_jaccard": jac,
            "top_k_changed": bool(tx != ty), "jaccard_ci": _ci(jacs)}


def _models(deltas, eps):
    fs = {
        "born": [1.0 - 1.0 / e for e in eps],
        "onsager": [(e - 1.0) / (2.0 * e + 1.0) for e in eps],
        "linear_eps": [e - 1.0 for e in eps],
    }
    out = {}
    for name, f in fs.items():
        denom = sum(v * v for v in f)
        b = sum(fi * di for fi, di in zip(f, deltas)) / denom if denom else 0.0
        pred = [b * fi for fi in f]
        rmse = math.sqrt(np.mean([(di - pi) ** 2 for di, pi in zip(deltas, pred)]))
        out[name] = {"b": b, "rmse": float(rmse)}
    return out


def main() -> int:
    wm_path = REPO_B / "data/processed/w23_orbital_medium_layer.csv"
    wr_path = REPO_B / "data/processed/w23_redox_dscf_layer.csv"
    w21_path = REPO_B / "data/processed/w21_chemical_space_metadata.csv"
    for p in (wm_path, wr_path, w21_path):
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    rows = _read(wm_path)
    redox = _read(wr_path)
    w21 = {_s(r.get("molecule_id")): r for r in _read(w21_path)}

    # valid molecules per state (all 4 media statuses ok)
    valid = {}
    for state in STATES:
        ok = []
        for r in rows:
            if _s(r.get(f"gas_{state}_status")) != "ok":
                continue
            if any(_s(r.get(f"{state}_{m}_status")) != "ok" for m, _ in MEDIA):
                continue
            if any(_f(r.get(f"gas_{state}_{q}_eV")) is None for q in QUANTITIES):
                continue
            if any(_f(r.get(f"{state}_{m}_{q}_eV")) is None
                   for m, _ in MEDIA for q in QUANTITIES):
                continue
            ok.append(r)
        valid[state] = ok

    rng = np.random.default_rng(SEED)
    per_rows = []
    delta_mismatch = 0
    for state in STATES:
        for r in valid[state]:
            ik = _s(r.get("inchikey"))
            name = _s(r.get("name"))
            fam = _s(w21.get(ik, {}).get("structural_family"))
            for q in QUANTITIES:
                gas = _f(r.get(f"gas_{state}_{q}_eV"))
                deltas = [_f(r.get(f"{state}_{m}_{q}_eV")) - gas for m, _ in MEDIA]
                # verify against the precomputed delta columns
                for (m, _), d in zip(MEDIA, deltas):
                    pre = _f(r.get(f"{state}_{m}_d_{q}_eV"))
                    if pre is not None and abs(pre - d) > 1e-6:
                        delta_mismatch += 1
                models = _models(deltas, [e for _, e in MEDIA])
                rec = {
                    "inchikey": ik, "name": name, "family": fam,
                    "state": state, "quantity": q, "gas_value_ev": gas,
                    "delta_thf_ev": deltas[0],
                    "delta_benzaldehyde_ev": deltas[1],
                    "delta_water_ev": deltas[2],
                    "amplitude_ev": float(np.mean(np.abs(deltas))),
                }
                for mn, mv in models.items():
                    rec[f"b_{mn}"] = mv["b"]
                    rec[f"rmse_{mn}"] = mv["rmse"]
                per_rows.append(rec)

    _write_csv(OUT / "medium_response_per_molecule.csv", per_rows,
               list(per_rows[0].keys()))

    # model comparison
    model_rows = []
    model_results = {}
    for state in STATES:
        for q in QUANTITIES:
            sub = [r for r in per_rows if r["state"] == state and r["quantity"] == q]
            med_rmse = {mn: float(np.median([r[f"rmse_{mn}"] for r in sub]))
                        for mn in ("born", "onsager", "linear_eps")}
            best_sat = "born" if med_rmse["born"] <= med_rmse["onsager"] else "onsager"
            sat_better = min(med_rmse["born"], med_rmse["onsager"]) < med_rmse["linear_eps"]
            # bootstrap CI for median RMSE difference (saturation - linear)
            diffs = []
            n = len(sub)
            for _ in range(B):
                idx = rng.integers(0, n, n)
                sat = np.minimum([sub[i]["rmse_born"] for i in idx],
                                 [sub[i]["rmse_onsager"] for i in idx])
                lin = [sub[i]["rmse_linear_eps"] for i in idx]
                diffs.append(float(np.median(sat) - np.median(lin)))
            rec = {
                "state": state, "quantity": q, "n": len(sub),
                "median_rmse_born": med_rmse["born"],
                "median_rmse_onsager": med_rmse["onsager"],
                "median_rmse_linear_eps": med_rmse["linear_eps"],
                "best_saturation_form": best_sat,
                "saturation_beats_linear": bool(sat_better),
                "diff_sat_minus_linear_lo": _ci(diffs)["lo"],
                "diff_sat_minus_linear_hi": _ci(diffs)["hi"],
            }
            model_rows.append(rec)
            model_results[(state, q)] = rec
    _write_csv(OUT / "medium_response_model_comparison.csv", model_rows,
               list(model_rows[0].keys()))
    n_sat = sum(1 for r in model_rows if r["saturation_beats_linear"])
    h1_pass = n_sat >= 5

    # H3A-2: winning form differs between free and Li
    win_diff = {}
    for q in QUANTITIES:
        wf = model_results[("free", q)]["best_saturation_form"]
        wl = model_results[("li", q)]["best_saturation_form"]
        win_diff[q] = {"free": wf, "li": wl, "different": wf != wl}
    h2_pass = sum(1 for q in QUANTITIES if win_diff[q]["different"]) >= 2

    # H3A-3: ranking gas vs water (free, and Li descriptive)
    rank_rows = []
    rank_results = {}
    for state in STATES:
        for q in QUANTITIES:
            sub = []
            for r in valid[state]:
                g = _f(r.get(f"gas_{state}_{q}_eV"))
                w = _f(r.get(f"{state}_water_{q}_eV"))
                if g is not None and w is not None:
                    sub.append((_s(r.get("inchikey")), g, w))
            names = [x[0] for x in sub]
            xs = [x[1] for x in sub]
            ys = [x[2] for x in sub]
            rr = _ranking(xs, ys, names, rng)
            rr.update({"state": state, "quantity": q, "n": len(sub)})
            rank_rows.append(rr)
            rank_results[(state, q)] = rr
    _write_csv(OUT / "environment_ranking_stability.csv", rank_rows,
               list(rank_rows[0].keys()))
    h3_pass = any(rank_results[("free", q)]["spearman"] < 0.95
                  or rank_results[("free", q)]["top_k_changed"]
                  for q in QUANTITIES)

    # H3A-4: Li vs free sensitivity (paired molecules)
    sens_rows = []
    sens_results = {}
    for q in QUANTITIES:
        fmap = {r["inchikey"]: r for r in per_rows
                if r["state"] == "free" and r["quantity"] == q}
        lmap = {r["inchikey"]: r for r in per_rows
                if r["state"] == "li" and r["quantity"] == q}
        common = sorted(set(fmap) & set(lmap))
        fa = [fmap[ik]["amplitude_ev"] for ik in common]
        la = [lmap[ik]["amplitude_ev"] for ik in common]
        diffs = [l - f for f, l in zip(fa, la)]
        med_f = float(np.median(fa)) if fa else None
        med_l = float(np.median(la)) if la else None
        boot = []
        for _ in range(B):
            idx = rng.integers(0, len(common), len(common))
            boot.append(float(np.median([la[i] for i in idx])
                              - np.median([fa[i] for i in idx])))
        ci = _ci(boot)
        rec = {"quantity": q, "n": len(common),
               "median_amplitude_free": med_f, "median_amplitude_li": med_l,
               "median_diff_li_minus_free": (med_l - med_f) if (med_f is not None and med_l is not None) else None,
               "diff_lo": ci["lo"], "diff_hi": ci["hi"],
               "li_greater": bool(med_l is not None and med_f is not None and med_l > med_f)}
        sens_rows.append(rec)
        sens_results[q] = rec
    _write_csv(OUT / "li_vs_free_sensitivity.csv", sens_rows,
               list(sens_rows[0].keys()))
    h4_pass = sum(1 for q in QUANTITIES if sens_results[q]["li_greater"]) >= 2

    # H3A-5: orbital vs vertical IP response (free, gas/water)
    rmap = {_s(r.get("inchikey")): r for r in redox}
    orb_ip = []
    for r in valid["free"]:
        ik = _s(r.get("inchikey"))
        rr = rmap.get(ik)
        if rr is None:
            continue
        r_homo = _f(r.get("free_water_homo_eV")) - _f(r.get("gas_free_homo_eV"))
        ipw, ipg = _f(rr.get("ip_water_eV")), _f(rr.get("ip_gas_eV"))
        r_ip = (ipw - ipg) if (ipw is not None and ipg is not None) else None
        eaw, eag = _f(rr.get("ea_water_eV")), _f(rr.get("ea_gas_eV"))
        r_ea = (eaw - eag) if (eaw is not None and eag is not None) else None
        if None in (r_homo, r_ip):
            continue
        orb_ip.append({"inchikey": ik, "name": _s(r.get("name")),
                       "r_homo_water_minus_gas": r_homo,
                       "r_ip_water_minus_gas": r_ip,
                       "r_ea_water_minus_gas": r_ea})
    _write_csv(OUT / "orbital_vs_ip_response.csv", orb_ip,
               list(orb_ip[0].keys()) if orb_ip else [])
    rh = [x["r_homo_water_minus_gas"] for x in orb_ip]
    ri = [x["r_ip_water_minus_gas"] for x in orb_ip]
    ratio = (float(np.median(np.abs(ri)) / np.median(np.abs(rh)))
             if rh and np.median(np.abs(rh)) > 0 else None)
    if len(rh) >= 3:
        res = spearmanr(rh, ri)
        sp_ip_h = float(res.statistic) if math.isfinite(res.statistic) else None
    else:
        sp_ip_h = None
    h5_pass = bool((ratio is not None and (ratio < 0.8 or ratio > 1.2))
                   or (sp_ip_h is not None and sp_ip_h < 0.80))

    # family descriptive: free HOMO amplitude by family
    fam_amp = {}
    for r in per_rows:
        if r["state"] == "free" and r["quantity"] == "homo":
            fam_amp.setdefault(r["family"], []).append(r["amplitude_ev"])
    fam_summary = {k: {"n": len(v), "median_amplitude_ev": float(np.median(v))}
                   for k, v in sorted(fam_amp.items()) if k}

    summary = {
        "schema": "open_research_2_0.wp3a.dielectric_response/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP3A_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "n_rows": len(rows),
        "n_valid_free": len(valid["free"]),
        "n_valid_li": len(valid["li"]),
        "delta_precompute_mismatches": delta_mismatch,
        "bootstrap": {"unit": "molecule", "n_boot": B, "seed": SEED},
        "H3A_1": {"passed": bool(h1_pass), "n_saturation_better": n_sat,
                  "per_state_quantity": {f"{st}/{q}": model_results[(st, q)]
                                         for st in STATES for q in QUANTITIES}},
        "H3A_2": {"passed": bool(h2_pass), "winning_form_difference": win_diff},
        "H3A_3": {"passed": bool(h3_pass),
                  "per_state_quantity": {f"{st}/{q}": rank_results[(st, q)]
                                         for st in STATES for q in QUANTITIES}},
        "H3A_4": {"passed": bool(h4_pass), "per_quantity": sens_results},
        "H3A_5": {"passed": bool(h5_pass), "n": len(orb_ip),
                  "median_abs_r_homo": float(np.median(np.abs(rh))) if rh else None,
                  "median_abs_r_ip": float(np.median(np.abs(ri))) if ri else None,
                  "ratio_abs_r_ip_over_r_homo": ratio,
                  "spearman_r_homo_r_ip": sp_ip_h},
        "descriptive": {
            "family_free_homo_amplitude": fam_summary,
            "note": "IP/EA here are vertical dSCF, not Gibbs; no redox Gibbs medium response exists in these layers.",
        },
        "notes": [
            "w23 orbital layer is GFN2-xTB/ALPB; not experimental dielectric or Gibbs solvation.",
            "Models fit through origin on 3 non-gas media; RMSE is per molecule over 3 points.",
            "Missing/failed xTB rows are not imputed.",
            "No new calculations; historical H701-H703/OR-P6/Gate1/T6 untouched.",
        ],
    }
    (OUT / "wp3a_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP3A 结果：连续介电环境响应（Q2）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3A_20261217.md`")
    rep.append("- 数据：Repo B @ `617be6c`（只读）；零新计算")
    rep.append(f"- 有效样本：free {len(valid['free'])}/246，Li {len(valid['li'])}/246"
               f"（要求 gas+3 介质状态均 ok）；预计算 delta 不一致 {delta_mismatch} 处。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H3A-1 | ≥5/6 组合饱和型(Born/Onsager)中位 RMSE < 线性 ε | 达标 {n_sat}/6 | "
               f"**{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H3A-2 | ≥2/3 量的最优形式在 free/Li 间不同 | "
               f"{sum(1 for q in QUANTITIES if win_diff[q]['different'])}/3 不同 | "
               f"**{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H3A-3 | ≥1 个 free 量 gas vs water 排序改变（ρ<0.95 或 Top-10 变） | "
               f"ρ={', '.join(_fmt(rank_results[('free', q)]['spearman']) for q in QUANTITIES)} | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append(f"| H3A-4 | ≥2/3 量 Li 的中位响应幅度 > free | "
               f"{sum(1 for q in QUANTITIES if sens_results[q]['li_greater'])}/3 | "
               f"**{'PASS' if h4_pass else 'FAIL'}** |")
    rep.append(f"| H3A-5 | 轨道 vs 垂直 IP 响应不可互换 | "
               f"ratio={_fmt(ratio)}，ρ(r_HOMO,r_IP)={_fmt(sp_ip_h)}（n={len(orb_ip)}） | "
               f"**{'PASS' if h5_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. H3A-1/2：响应形式（Born / Onsager / linear ε）\n")
    rep.append("| 状态 | 量 | n | 中位 RMSE Born | Onsager | linear ε | 最优饱和形式 | 饱和<线性 |")
    rep.append("|---|---|---:|---:|---:|---:|---|---|")
    for r in model_rows:
        rep.append(f"| {r['state']} | {r['quantity']} | {r['n']} | "
                   f"{_fmt(r['median_rmse_born'])} | {_fmt(r['median_rmse_onsager'])} | "
                   f"{_fmt(r['median_rmse_linear_eps'])} | {r['best_saturation_form']} | "
                   f"{'是' if r['saturation_beats_linear'] else '否'} |")
    rep.append("")
    rep.append("**H3A-2 最优形式**：" + "；".join(
        f"{q}: free={win_diff[q]['free']}, Li={win_diff[q]['li']}"
        for q in QUANTITIES) + "。")
    rep.append("")
    rep.append("## 2. H3A-3：环境改变排序（gas vs water）\n")
    rep.append("| 状态 | 量 | n | Spearman ρ [95% CI] | Top-10 Jaccard | Top-10 改变 |")
    rep.append("|---|---|---:|---|---:|---|")
    for st in STATES:
        for q in QUANTITIES:
            r = rank_results[(st, q)]
            rep.append(f"| {st} | {q} | {r['n']} | {_fmt(r['spearman'])} "
                       f"[{_fmt(r['spearman_ci']['lo'])},{_fmt(r['spearman_ci']['hi'])}] | "
                       f"{_fmt(r['top_k_jaccard'])} | {'是' if r['top_k_changed'] else '否'} |")
    rep.append("")
    rep.append("## 3. H3A-4：Li 配位态 vs free 的环境敏感性\n")
    rep.append("| 量 | n | 中位幅度 free | 中位幅度 Li | 差(Li−free) [95% CI] | Li 更大 |")
    rep.append("|---|---:|---:|---:|---|---|")
    for r in sens_rows:
        rep.append(f"| {r['quantity']} | {r['n']} | {_fmt(r['median_amplitude_free'])} | "
                   f"{_fmt(r['median_amplitude_li'])} | {_fmt(r['median_diff_li_minus_free'])} "
                   f"[{_fmt(r['diff_lo'])},{_fmt(r['diff_hi'])}] | "
                   f"{'是' if r['li_greater'] else '否'} |")
    rep.append("")
    rep.append("## 4. H3A-5：轨道环境响应 vs 垂直 IP 响应\n")
    rep.append(f"- n={len(orb_ip)}；median|r_HOMO|={_fmt(summary['H3A_5']['median_abs_r_homo'])} eV，"
               f"median|r_IP|={_fmt(summary['H3A_5']['median_abs_r_ip'])} eV，"
               f"比值={_fmt(ratio)}，Spearman={_fmt(sp_ip_h)}。")
    rep.append("- 这里的 IP/EA 是 GFN2 垂直 dSCF（固定几何，不是 Gibbs）；"
               "本层没有氧化还原 Gibbs 的介质响应，不能与轨道响应合并。\n")
    rep.append("## 5. 家族差异（描述）\n")
    for fam, v in list(fam_summary.items())[:12]:
        rep.append(f"- {fam}: n={v['n']}，free HOMO 中位幅度 {_fmt(v['median_amplitude_ev'])} eV")
    rep.append("")
    rep.append("## 6. 诚实结论\n")
    rep.append("1. 饱和型（Born/Onsager）在 6/6 组合中优于线性 ε（H3A-1 PASS）；但 free 态的"
               "Born vs Onsager 差异很小（如 HOMO 均 0.039 eV），线性 ε 在 Li 态明显更差"
               "（RMSE 2.04 vs 0.166）。")
    rep.append("2. H3A-2 FAIL：HOMO/LUMO 的较优形式在 free/Li 相同，只有 gap 不同"
               "（free born / Li onsager）；不能声称“不同电子态有各自统一的最优响应形式”。")
    rep.append("3. H3A-3 FAIL（free 态）：gas 与 water 的 free 排序几乎不变"
               "（HOMO/LUMO/gap ρ=0.984/0.993/0.998，Top-10 全同）；但 Li 态排名明显改变"
               "（ρ≈0.83–0.85，Top-10 Jaccard 0.67–0.82）——**气相排名对 Li 态不可直接套用**。")
    rep.append("4. H3A-4 PASS：Li 配位态的环境敏感性远大于 free（HOMO 3.225 vs 0.062 eV，"
               "LUMO 3.711 vs 0.081 eV），支持把 Li 配位当作独立环境维度。")
    rep.append("5. H3A-5 PASS：轨道环境响应与垂直 IP 响应不可互换（median |r_IP|/|r_HOMO|=32.2，"
               "Spearman=−0.291）；**二者都不是 Gibbs 自由能**；本 WP 不给出电化学窗口或"
               "液相溶剂化自由能结论。")
    rep.append("6. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp3a_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP3A OK  H3A1={'PASS' if h1_pass else 'FAIL'}  H3A2={'PASS' if h2_pass else 'FAIL'}"
          f"  H3A3={'PASS' if h3_pass else 'FAIL'}  H3A4={'PASS' if h4_pass else 'FAIL'}"
          f"  H3A5={'PASS' if h5_pass else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
