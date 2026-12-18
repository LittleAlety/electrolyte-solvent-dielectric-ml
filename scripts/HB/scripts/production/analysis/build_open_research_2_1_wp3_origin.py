#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP3: charge, polarization and Li-coordination origin.

Zero new calculations.  Uses Repo B GFN2/ALPB layers and Repo A 23-molecule
response table.  Separates:
  (1) charge-state contrast: neutral vs cation M+ vs LiM+ (all gas->water HOMO),
  (2) Born-type charge-stabilization baseline for IP vs HOMO,
  (3) Li local descriptors (Mulliken charge, distance, polarizability, donor),
  (4) Repo A 23-molecule descriptor correlations.

No regression residual is interpreted as a "specific coordination energy".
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
OUT = REPO_A / "outputs/physics_completion/open_research_2_1/wp3_20261217"
DATE_LABEL = "2026-12-17"
EH_TO_EV = 27.211386245988


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _i(v, default=0):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


def _s(v) -> str:
    return "" if v is None else str(v).strip()


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _eta2(values, groups) -> float:
    v = np.asarray(values, float)
    g = np.asarray(groups)
    tot = float(((v - v.mean()) ** 2).sum())
    if tot <= 0:
        return float("nan")
    ss = sum(len(v[g == u]) * (v[g == u].mean() - v.mean()) ** 2 for u in set(g.tolist()))
    return float(ss / tot)


def _ols(y, X):
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    X1 = np.column_stack([np.ones(len(X)), X])
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    pred = X1 @ beta
    res = y - pred
    ssr = float(np.sum(res ** 2))
    sst = float(np.sum((y - y.mean()) ** 2))
    return beta, (1 - ssr / sst if sst else None), res


def main() -> int:
    orb = {r["inchikey"]: r for r in _read(REPO_B / "data/processed/w23_orbital_medium_layer.csv")}
    red = {r["inchikey"]: r for r in _read(REPO_B / "data/processed/w23_redox_dscf_layer.csv")}
    w21 = {r["molecule_id"]: r for r in _read(REPO_B / "data/processed/w21_chemical_space_metadata.csv")}
    union = {r["inchikey"]: r for r in _read(
        REPO_A / "outputs/physics_completion/open_research_2_1/wp1_20261217/cross_repo_identity_union.csv")}
    xtb = {r["inchikey"]: r for r in _read(
        REPO_B / "outputs/b100/deliverables/xtb_descriptors_b100.csv")}

    # ---------------------------------------- charge-state HOMO responses -----
    charge_rows = []
    for ik in sorted(set(orb) & set(red)):
        vals = {
            "neutral_g": _f(orb[ik].get("gas_free_homo_eV")),
            "neutral_w": _f(orb[ik].get("free_water_homo_eV")),
            "cation_g": _f(red[ik].get("gas_cation_homo_eV")),
            "cation_w": _f(red[ik].get("water_cation_homo_eV")),
            "li_g": _f(orb[ik].get("gas_li_homo_eV")),
            "li_w": _f(orb[ik].get("li_water_homo_eV")),
            "li_q": _f(orb[ik].get("li_mulliken_q")),
            "li_dist": _f(orb[ik].get("li_min_dist_A")),
            "li_nearest": _s(orb[ik].get("li_nearest_atom")),
        }
        if any(vals[k] is None for k in ("neutral_g", "neutral_w", "cation_g", "cation_w", "li_g", "li_w")):
            continue
        m = w21.get(ik, {})
        da = _i(m.get("donor_atoms"))
        ident = union.get(ik, {}).get("identity_class", "")
        valid = (da > 0 and vals["li_q"] is not None and vals["li_q"] >= 0 and ident == "neutral")
        charge_rows.append({
            "inchikey": ik, "name": m.get("name") or orb[ik].get("name", ""),
            "family": m.get("structural_family", ""),
            "identity_class": ident, "donor_atoms": da,
            "li_mulliken_q": vals["li_q"], "li_min_dist_A": vals["li_dist"],
            "li_nearest_atom": vals["li_nearest"],
            "valid_neutral_donor_li": int(valid),
            "neutral_gas_homo": vals["neutral_g"], "neutral_water_homo": vals["neutral_w"],
            "cat_gas_homo": vals["cation_g"], "cat_water_homo": vals["cation_w"],
            "li_gas_homo": vals["li_g"], "li_water_homo": vals["li_w"],
            "neutral_resp": vals["neutral_w"] - vals["neutral_g"],
            "cation_resp": vals["cation_w"] - vals["cation_g"],
            "li_resp": vals["li_w"] - vals["li_g"],
            "li_minus_cation_resp": (vals["li_w"] - vals["li_g"]) - (vals["cation_w"] - vals["cation_g"]),
        })
    _write_csv(OUT / "wp3_charge_state_responses.csv", charge_rows,
               list(charge_rows[0].keys()))
    valid_rows = [r for r in charge_rows if r["valid_neutral_donor_li"] == 1]
    charge_summary = []
    for label, key in (("neutral", "neutral_resp"), ("cation_M_plus", "cation_resp"),
                       ("LiM_plus", "li_resp")):
        vals = np.array([r[key] for r in valid_rows], float)
        charge_summary.append({
            "state": label, "n": len(vals),
            "mean_response_eV": float(vals.mean()), "median_response_eV": float(np.median(vals)),
            "sd_response_eV": float(vals.std(ddof=1)),
            "min_response_eV": float(vals.min()), "max_response_eV": float(vals.max()),
        })
    ca = np.array([r["cation_resp"] for r in valid_rows], float)
    la = np.array([r["li_resp"] for r in valid_rows], float)
    charge_compare = {
        "n": len(valid_rows),
        "pearson_cation_li": float(np.corrcoef(ca, la)[0, 1]),
        "spearman_cation_li": float(spearmanr(ca, la).statistic),
        "median_li_over_cation": float(np.median(la / ca)),
        "mean_li_minus_cation": float(np.mean(la - ca)),
    }
    _write_csv(OUT / "wp3_charge_state_summary.csv", charge_summary,
               list(charge_summary[0].keys()))
    _write_csv(OUT / "wp3_charge_state_comparison.csv",
               [{"metric": k, "value": v} for k, v in charge_compare.items()],
               ["metric", "value"])

    # ------------------------------------------- Born-type baseline -----------
    born_rows = []
    for ik in sorted(set(orb) & set(red) & set(xtb)):
        alpha = _f(xtb[ik].get("polarizability_au"))
        if alpha is None or alpha <= 0:
            continue
        ipg = _f(red[ik].get("ip_gas_eV"))
        ipw = _f(red[ik].get("ip_water_eV"))
        if ipg is None or ipw is None:
            continue
        R_bohr = alpha ** (1.0 / 3.0)
        born_q1 = -0.5 * (1.0 - 1.0 / 80.4) * (1.0 / R_bohr) * EH_TO_EV
        m = w21.get(ik, {})
        ch = next((r for r in charge_rows if r["inchikey"] == ik), None)
        born_rows.append({
            "inchikey": ik, "name": m.get("name") or orb[ik].get("name", ""),
            "family": m.get("structural_family", ""),
            "polarizability_au": alpha, "R_eff_bohr": R_bohr,
            "born_q1_gas_to_water_ev": born_q1,
            "d_ip_water_gas_ev": ipw - ipg,
            "ratio_observed_Born": (ipw - ipg) / born_q1 if born_q1 else None,
            "valid_neutral_donor_li": ch["valid_neutral_donor_li"] if ch else 0,
            "neutral_resp": ch["neutral_resp"] if ch else None,
            "cation_resp": ch["cation_resp"] if ch else None,
            "li_resp": ch["li_resp"] if ch else None,
        })
    _write_csv(OUT / "wp3_born_baseline.csv", born_rows,
               list(born_rows[0].keys()))
    b = np.array([[r["d_ip_water_gas_ev"], r["born_q1_gas_to_water_ev"]] for r in born_rows], float)
    born_summary = {
        "n": len(born_rows),
        "mean_d_ip_ev": float(b[:, 0].mean()),
        "mean_Born_q1_ev": float(b[:, 1].mean()),
        "ratio_mean_d_ip_over_Born": float(b[:, 0].mean() / b[:, 1].mean()),
        "pearson_d_ip_Born": float(np.corrcoef(b[:, 0], b[:, 1])[0, 1]),
        "spearman_d_ip_Born": float(spearmanr(b[:, 0], b[:, 1]).statistic),
        "mean_neutral_resp_ev": float(np.mean([r["neutral_resp"] for r in born_rows if r["neutral_resp"] is not None])),
        "mean_cation_resp_ev": float(np.mean([r["cation_resp"] for r in born_rows if r["cation_resp"] is not None])),
        "mean_li_resp_ev": float(np.mean([r["li_resp"] for r in born_rows if r["li_resp"] is not None])),
        "note": ("Born baseline uses R_eff=alpha^(1/3) (bohr) from GFN2 polarizability; "
                 "it is a charge-stabilization scale, not a calibrated solvation radius."),
    }

    # ---------------------------------------- Li descriptors / correlations ----
    li_rows = []
    for r in charge_rows:
        if not r["valid_neutral_donor_li"]:
            continue
        ik = r["inchikey"]
        alpha = _f(xtb.get(ik, {}).get("polarizability_au"))
        dip = _f(xtb.get(ik, {}).get("dipole_D"))
        li_rows.append({
            "inchikey": ik, "name": r["name"], "family": r["family"],
            "donor_atoms": r["donor_atoms"], "li_nearest_atom": r["li_nearest_atom"],
            "li_mulliken_q": r["li_mulliken_q"], "li_min_dist_A": r["li_min_dist_A"],
            "D_orb_gas_ev": _f(orb[ik].get("gas_free_homo_eV")) - _f(orb[ik].get("gas_li_homo_eV")),
            "li_resp_ev": r["li_resp"],
            "polarizability_au": alpha, "dipole_D": dip,
        })
    _write_csv(OUT / "wp3_li_descriptors.csv", li_rows, list(li_rows[0].keys()))

    corr_rows = []
    for target in ("D_orb_gas_ev", "li_resp_ev"):
        for pred in ("li_mulliken_q", "li_min_dist_A", "polarizability_au",
                     "dipole_D", "donor_atoms"):
            vals = [(r[target], r[pred]) for r in li_rows
                    if r[target] is not None and r[pred] is not None]
            if len(vals) < 5:
                continue
            x = np.array([v[0] for v in vals], float)
            y = np.array([v[1] for v in vals], float)
            corr_rows.append({
                "target": target, "predictor": pred, "n": len(vals),
                "spearman": float(spearmanr(x, y).statistic),
                "pearson": float(np.corrcoef(x, y)[0, 1]),
            })
    _write_csv(OUT / "wp3_li_correlations.csv", corr_rows,
               list(corr_rows[0].keys()))

    group_rows = []
    for target in ("D_orb_gas_ev", "li_resp_ev"):
        for grouping in ("family", "li_nearest_atom"):
            vals = [(r[target], r[grouping]) for r in li_rows if r[target] is not None]
            if len(vals) < 5:
                continue
            group_rows.append({
                "target": target, "grouping": grouping, "n": len(vals),
                "n_groups": len(set(v[1] for v in vals)),
                "eta2": _eta2([v[0] for v in vals], [v[1] for v in vals]),
            })
    _write_csv(OUT / "wp3_li_group_eta2.csv", group_rows,
               list(group_rows[0].keys()))

    # descriptive OLS models (not causal; residuals not "specific coordination energy")
    model_rows = []
    for target in ("D_orb_gas_ev", "li_resp_ev"):
        base = [r for r in li_rows if r[target] is not None and r["li_mulliken_q"] is not None and r["li_min_dist_A"] is not None]
        y = np.array([r[target] for r in base], float)
        X1 = np.array([[r["li_mulliken_q"], r["li_min_dist_A"]] for r in base], float)
        beta, r2, res = _ols(y, X1)
        fams = [r["family"] for r in base]
        model_rows.append({
            "target": target, "model": "li_q+li_dist", "n": len(base),
            "R2": r2, "residual_family_eta2": _eta2(res, fams),
            "beta": ";".join(f"{x:.3f}" for x in beta),
        })
    _write_csv(OUT / "wp3_li_models.csv", model_rows,
               list(model_rows[0].keys()))

    # ------------------------------------------- Repo A 23 descriptors --------
    unified = {r["molecule"]: r for r in _read(
        REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/unified_physical_response.csv")}
    orp5 = {r["molecule"]: r for r in json.loads(
        (REPO_A / "outputs/physics_completion/open_research/wp_a5_20261217/orp5_orbital_vs_free.json").read_text(encoding="utf-8"))["rows"]}
    a_rows = []
    for nm, r in sorted(unified.items()):
        a_rows.append({
            "molecule": nm, "family": r.get("family", ""),
            "D_coord_ev": _f(r.get("D_coord_ev")),
            "D_orb_ev": _f(orp5.get(nm, {}).get("D_orb_ev")),
            "Li_charge_Mulliken_plus": _f(r.get("Li_charge_Mulliken_plus")),
            "Li_min_donor_LiM_plus_ang": _f(r.get("Li_min_donor_LiM_plus_ang")),
            "Li_n_donors_LiM_plus": _f(r.get("Li_n_donors_LiM_plus")),
            "denticity_plus": _f(r.get("denticity_plus")),
            "xtb_alpha_bohr3": _f(r.get("xtb_alpha_bohr3")),
            "xtb_dipole_debye": _f(r.get("xtb_dipole_debye")),
            "donor_count": _f(r.get("donor_count")),
        })
    _write_csv(OUT / "wp3_repo_a_descriptors.csv", a_rows,
               list(a_rows[0].keys()))
    a_corr = []
    for target in ("D_coord_ev", "D_orb_ev"):
        for pred in ("Li_charge_Mulliken_plus", "Li_min_donor_LiM_plus_ang",
                     "Li_n_donors_LiM_plus", "denticity_plus", "xtb_alpha_bohr3",
                     "xtb_dipole_debye", "donor_count"):
            vals = [(r[target], r[pred]) for r in a_rows
                    if r[target] is not None and r[pred] is not None]
            if len(vals) < 5:
                continue
            x = np.array([v[0] for v in vals], float)
            y = np.array([v[1] for v in vals], float)
            a_corr.append({
                "target": target, "predictor": pred, "n": len(vals),
                "spearman": float(spearmanr(x, y).statistic),
                "pearson": float(np.corrcoef(x, y)[0, 1]),
            })
    _write_csv(OUT / "wp3_repo_a_correlations.csv", a_corr,
               list(a_corr[0].keys()))

    # summary
    charges = {r["state"]: r for r in charge_summary}
    summary = {
        "schema": "open_research_2_1.wp3.origin/v1",
        "date": DATE_LABEL,
        "data": "W21-246 GFN2/ALPB orbital/redox layers + CORE polarizability + Repo A 23",
        "charge_state": {
            "n_valid_neutral_donor_li": len(valid_rows),
            "n_all_with_states": len(charge_rows),
            "summary": charges,
            "cation_vs_li": charge_compare,
            "interpretation": ("Neutral HOMO response is near zero; both charge +1 states "
                               "(M+ radical cation and LiM+ closed shell) show large positive "
                               "HOMO responses. The historical 52x Li-vs-free amplitude is "
                               "therefore largely a charged-state effect; Li-specific residual "
                               "cannot be isolated from this comparison because the electronic "
                               "states differ."),
        },
        "li_descriptors": {
            "n": len(li_rows),
            "correlations": corr_rows,
            "group_eta2": group_rows,
            "models": model_rows,
            "note": ("Mulliken charge and Li distance are method-dependent local descriptors; "
                     "polarizability/dipole only on CORE239 overlap; OLS residuals are not "
                     "specific coordination energies."),
        },
        "born": born_summary,
        "repo_a": {"n": len(a_rows), "correlations": a_corr},
        "data_quality": {
            "n_charge_rows": len(charge_rows),
            "n_no_donor_li": sum(1 for r in charge_rows if r["donor_atoms"] <= 0),
            "n_negative_li_q": sum(1 for r in charge_rows if r["li_mulliken_q"] is not None and r["li_mulliken_q"] < 0),
            "n_missing_li_q": sum(1 for r in charge_rows if r["li_mulliken_q"] is None),
            "excluded_from_li_analysis": ("donor_atoms<=0, negative Mulliken Li charge, "
                                          "missing Li charge, or salt/ion-pair identity"),
        },
        "notes": [
            "No new calculations; only existing GFN2/ALPB/Repo A tables.",
            "Born baseline is for total charge stabilization (IP); direct application to HOMO is invalid (sign/magnitude fail).",
            "The M+ vs LiM+ comparison is charge-matched but electron-count/spin-mismatched.",
            "Stage-2 minimal discriminating calculations are designed in the WP3 report, not executed.",
        ],
    }
    (OUT / "wp3_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # report
    def fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP3 结果：净电荷、极化与 Li 配位响应的物理起源（零新计算）\n")
    rep.append(f"- 日期：{DATE_LABEL}；数据：W21-246 GFN2/ALPB + CORE239 + Repo A 23；零新计算")
    rep.append("- 不把历史“Li-vs-free 幅度比”直接解释为 Li+ 特异性配位；先做电荷态对照与基线。\n")
    rep.append("## 0. 电荷态对照（gas→water HOMO 响应）\n")
    rep.append("| 态 | n | mean (eV) | median (eV) | sd |")
    rep.append("|---|---:|---:|---:|---:|")
    for r in charge_summary:
        rep.append(f"| {r['state']} | {r['n']} | {fmt(r['mean_response_eV'])} | "
                   f"{fmt(r['median_response_eV'])} | {fmt(r['sd_response_eV'])} |")
    rep.append("")
    rep.append(f"- 有效中性给体 Li 配合物 n={len(valid_rows)}；中性 HOMO 响应近 0，"
               f"M+（无 Li，+1）平均 +{charges['cation_M_plus']['mean_response_eV']:.3f} eV，"
               f"LiM+（+1）平均 +{charges['LiM_plus']['mean_response_eV']:.3f} eV。")
    rep.append(f"- M+ 与 LiM+ 的响应相关：Pearson {charge_compare['pearson_cation_li']:.3f}、"
               f"Spearman {charge_compare['spearman_cation_li']:.3f}；median Li/M+ ratio="
               f"{charge_compare['median_li_over_cation']:.3f}。")
    rep.append("- **解释**：历史约 52 倍 Li-vs-free 幅度，主要反映“带电态 vs 中性态”的差异；"
               "Li 配位确有额外差异（LiM+ 约 0.74×M+，相关 0.76），但本对照中 M+ 是自由基阳离子、"
               "LiM+ 是闭壳层，电子态不同，不能单独分离 Li 特异性。需要第二阶段同电荷/同电子态对照。\n")
    rep.append("## 1. Li 本地描述符（n=176 中性给体有效配合物）\n")
    rep.append("| target | predictor | n | Spearman | Pearson |")
    rep.append("|---|---|---:|---:|---:|")
    for r in corr_rows:
        rep.append(f"| {r['target']} | {r['predictor']} | {r['n']} | {r['spearman']:.3f} | {r['pearson']:.3f} |")
    rep.append("")
    rep.append("- Li Mulliken 电荷、Li–给体距离与 D_orb/Li 响应的相关弱（|ρ|≤0.2）；"
               "极化率子集（n=69）呈负相关（D_orb −0.47、Li 响应 −0.63）——"
               "分子极化/电子软度而非简单 Li 电荷/距离更相关。")
    rep.append("- 这些是描述性相关；Mulliken 电荷/距离依赖方法，极化率子集与家族/尺寸混淆，"
               "不能解释为因果或“特异配位能”。")
    rep.append("- 家族/最近给体原子 η² 见 `wp3_li_group_eta2.csv`；"
               "在 `li_q+li_dist` 基线后的残差仍具家族结构（见 `wp3_li_models.csv`），"
               "说明简单局域电荷/距离基线不足。\n")
    rep.append("## 2. 数据质量与合法性\n")
    rep.append(f"- 在 236 个同时有 neutral/cation/Li HOMO 的分子中，"
               f"{summary['data_quality']['n_no_donor_li']} 个 Li 态无给体原子（donor_atoms=0）、"
               f"{summary['data_quality']['n_negative_li_q']} 个 Li Mulliken 电荷为负、"
               f"{summary['data_quality']['n_missing_li_q']} 个 Li 电荷缺失。")
    rep.append("- 例如 n-Hexane、Ethylcyclobutane 的 Li Mulliken 电荷约 −8，Li–C 距离 1.15–1.18 Å，"
               "是自由基/非给体 Li 态，不是目标 Li+ 配位；若混入 Pearson 会把 D_orb 相关从弱正翻成强负。")
    rep.append("- 因此 Li 特异性分析只保留：中性单分子、donor_atoms>0、Li Mulliken 电荷非负且存在；"
               "盐/离子对另作分类，不混入。\n")
    rep.append("## 3. Born 型电荷稳定化基线\n")
    rep.append(f"- 子集 n={born_summary['n']}（CORE239 中 GFN2 极化率可得且 w23 有 IP）；"
               f"R_eff=alpha^(1/3)（bohr）作为有效半径代理。")
    rep.append(f"- 观测 ΔIP(water−gas) mean={born_summary['mean_d_ip_ev']:.3f} eV；"
               f"Born q=+1 基线 mean={born_summary['mean_Born_q1_ev']:.3f} eV；"
               f"比值 {born_summary['ratio_mean_d_ip_over_Born']:.3f}；"
               f"Spearman={born_summary['spearman_d_ip_Born']:.3f}、Pearson={born_summary['pearson_d_ip_Born']:.3f}。")
    rep.append("- Born 型基线可解释 IP/总电荷稳定化的排序和量级（比值 ~0.69），"
               "但不能直接用于 HOMO：q=+1 基线预测负移 ~−3.3 eV，而观测到的 "
               f"cation/LiM+ HOMO 响应为正（mean {born_summary['mean_cation_resp_ev']:.2f}/"
               f"{born_summary['mean_li_resp_ev']:.2f} eV）。")
    rep.append("- 因此：**Born 模型是电荷稳定化基线，不是 HOMO 轨道能位移模型**；"
               "必须从总能量/热力学量出发，不能未经推导套到轨道能。\n")
    rep.append("## 4. Repo A 23 分子描述符（探索性）\n")
    rep.append(f"- n={len(a_rows)}；Li_charge 仅部分分子有值（见 CSV）；"
               "D_coord/D_orb 与 Li 电荷、距离、给体数、极化率、偶极的 Spearman 见 `wp3_repo_a_correlations.csv`。")
    rep.append("- 这些相关弱且样本小，仅作假设生成，不作为机制确认。\n")
    rep.append("## 5. 第二阶段：最小区分性计算设计（不执行）\n")
    rep.append("1. **同电荷/同电子态对照**：中性分子 + 外部 +1 点电荷（无 Li 基函数/电子）"
               "放在 Li 位置；与真实 LiM+（同一几何）比较。再与 M+（自由基阳离子）比较，"
               "分离“净电荷/静电场”和“Li 的电子/Pauli/电荷转移”。")
    rep.append("2. **冻结几何 vs 弛豫几何**：同一 Li 位置下冻结 vs 优化，分离几何重排贡献。")
    rep.append("3. **Li 距离扫描**：Li+ 沿给体轴 r±0.3/0.6 Å；区分局域场/极化 vs 成键/电荷转移。")
    rep.append("4. **外部点电荷 vs Li+**：同位置同电荷，点电荷无电子；若 HOMO 响应差异大，"
               "说明 Li 的电子结构/Pauli 不可忽略。")
    rep.append("5. **介质扫描**：ε=1/7.58/18/80.4 与显式第一壳层；区分连续介质与显式作用。")
    rep.append("6. 每个对照必须报告：改变了哪些变量、仍有哪些混杂（电子数/自旋/几何/电荷转移）；"
               "不得把回归残差自动解释为特异配位能。\n")
    (OUT / "wp3_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP3 OK  charge_state_n={len(valid_rows)}  neutral={charges['neutral']['mean_response_eV']:.3f} "
          f"cation={charges['cation_M_plus']['mean_response_eV']:.3f} "
          f"li={charges['LiM_plus']['mean_response_eV']:.3f}  li_n={len(li_rows)}  born_n={born_summary['n']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
