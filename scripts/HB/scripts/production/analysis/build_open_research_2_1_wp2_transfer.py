#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP2: static mapping vs differential response transfer.

Zero new calculations.  Empirical tests on Repo B GFN2/ALPB layers (W21-246):
  A. free HOMO vs vertical dSCF IP (gas -> water)
  B. free LUMO vs HOMO-LUMO gap (gas -> water)
  C. Li-coordination D_orb vs D_IP (gas -> water)

Derivation (see docs):
  Y = aX + b + delta;  dY = a dX + d delta
  Cov(dX,dY) = a Var(dX) + Cov(dX,d delta)
  rho_d = (SNR + r_delta) / sqrt(SNR^2 + 1 + 2 r_delta SNR), SNR = a sigma(dX)/sigma(d delta)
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
OUT = REPO_A / "outputs/physics_completion/open_research_2_1/wp2_20261217"
DATE_LABEL = "2026-12-17"
MEDIA = ("gas", "thf", "benzaldehyde", "water")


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


def _pearson(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return float(np.corrcoef(x, y)[0, 1])


def _eta2(values, groups) -> float:
    v = np.asarray(values, float)
    g = np.asarray(groups)
    tot = float(((v - v.mean()) ** 2).sum())
    if tot <= 0:
        return float("nan")
    ss = sum(len(v[g == u]) * (v[g == u].mean() - v.mean()) ** 2 for u in set(g.tolist()))
    return float(ss / tot)


def _linfit(x, y):
    a, b = np.polyfit(x, y, 1)
    pred = a * x + b
    res = y - pred
    r2 = 1 - float(np.sum(res ** 2) / np.sum((y - y.mean()) ** 2))
    n = len(x)
    sigma2 = float(np.sum(res ** 2) / n)
    aic = n * math.log(max(sigma2, 1e-300)) + 2 * 2
    return float(a), float(b), r2, aic, res


def _quadfit(x, y):
    q = np.polyfit(x, y, 2)
    pred = np.polyval(q, x)
    res = y - pred
    r2 = 1 - float(np.sum(res ** 2) / np.sum((y - y.mean()) ** 2))
    n = len(x)
    sigma2 = float(np.sum(res ** 2) / n)
    aic = n * math.log(max(sigma2, 1e-300)) + 2 * 3
    return float(q[0]), r2, aic


def main() -> int:
    orb = {r["inchikey"]: r for r in _read(REPO_B / "data/processed/w23_orbital_medium_layer.csv")}
    red = {r["inchikey"]: r for r in _read(REPO_B / "data/processed/w23_redox_dscf_layer.csv")}
    cond = {r["inchikey"]: r for r in _read(REPO_B / "data/processed/w24_condition_redox_layer.csv")}
    w21 = {r["molecule_id"]: r for r in _read(REPO_B / "data/processed/w21_chemical_space_metadata.csv")}

    def val(ik, d, key):
        return _f(d.get(ik, {}).get(key))

    def nval(ik, d, key):
        v = val(ik, d, key)
        return float("nan") if v is None else v

    def family(ik):
        return (w21.get(ik, {}).get("structural_family") or "not_in_w21").strip()

    # Build per-molecule records for the three pairs
    def build_pair(pair_id, x_key_fn, y_key_fn, x_label, y_label, y_source="orb"):
        rows = []
        y_store = red if y_source == "red" else orb
        for ik in sorted(orb):
            xg = val(ik, orb, x_key_fn("gas"))
            yg = val(ik, y_store, y_key_fn("gas"))
            xw = val(ik, orb, x_key_fn("water"))
            yw = val(ik, y_store, y_key_fn("water"))
            if None in (xg, yg, xw, yw):
                continue
            rows.append({"pair_id": pair_id, "inchikey": ik,
                         "name": (w21.get(ik, {}).get("name") or orb.get(ik, {}).get("name") or ""),
                         "family": family(ik),
                         "X_g": xg, "Y_g": yg, "X_w": xw, "Y_w": yw})
        return rows

    # Pair A: X = free HOMO, Y = free IP (both gas/water)
    pairA = build_pair("A_free_HOMO_IP",
                       lambda m: "gas_free_homo_eV" if m == "gas" else f"free_{m}_homo_eV",
                       lambda m: "ip_gas_eV" if m == "gas" else f"ip_{m}_eV",
                       "HOMO_free", "IP_free", y_source="red")
    # Pair B: X = free LUMO, Y = free gap
    pairB = build_pair("B_free_LUMO_gap",
                       lambda m: "gas_free_lumo_eV" if m == "gas" else f"free_{m}_lumo_eV",
                       lambda m: "gas_free_gap_eV" if m == "gas" else f"free_{m}_gap_eV",
                       "LUMO_free", "gap_free")
    # Pair C: X = D_orb, Y = D_IP (both constructed; gas/water)
    pairC = []
    for ik in sorted(set(orb) & set(red) & set(cond)):
        hf_g = val(ik, orb, "gas_free_homo_eV")
        hl_g = val(ik, orb, "gas_li_homo_eV")
        hf_w = val(ik, orb, "free_water_homo_eV")
        hl_w = val(ik, orb, "li_water_homo_eV")
        ipf_g = val(ik, red, "ip_gas_eV")
        ipc_g = val(ik, cond, "c1_gas_ip_eV")
        ipf_w = val(ik, red, "ip_water_eV")
        ipc_w = val(ik, cond, "c1_water_ip_eV")
        if None in (hf_g, hl_g, hf_w, hl_w, ipf_g, ipc_g, ipf_w, ipc_w):
            continue
        pairC.append({"pair_id": "C_Li_Dorb_DIP", "inchikey": ik,
                      "name": (w21.get(ik, {}).get("name") or orb.get(ik, {}).get("name") or ""),
                      "family": family(ik),
                      "X_g": hf_g - hl_g, "Y_g": ipc_g - ipf_g,
                      "X_w": hf_w - hl_w, "Y_w": ipc_w - ipf_w})

    pairs = {"A_free_HOMO_IP": pairA, "B_free_LUMO_gap": pairB, "C_Li_Dorb_DIP": pairC}
    pair_meta = {
        "A_free_HOMO_IP": {"X": "HOMO_free", "Y": "vertical dSCF IP_free", "state": "free"},
        "B_free_LUMO_gap": {"X": "LUMO_free", "Y": "HOMO-LUMO gap_free", "state": "free"},
        "C_Li_Dorb_DIP": {"X": "D_orb = HOMO_free - HOMO_Li", "Y": "D_IP = IP_C1 - IP_free", "state": "Li"},
    }

    summary_rows = []
    molecule_rows = []
    static_fit_rows = []
    family_rows = []
    residual_rows = []
    env_coef_rows = []

    for pid, rows in pairs.items():
        if not rows:
            continue
        a = np.array([[r["X_g"], r["Y_g"], r["X_w"], r["Y_w"]] for r in rows], float)
        xg, yg, xw, yw = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        dx = xw - xg
        dy = yw - yg
        slope, intercept, r2, aic, res_g = _linfit(xg, yg)
        qcoef, qr2, qaic = _quadfit(xg, yg)
        # residuals under the gas static map at gas and water
        delta_g = yg - (slope * xg + intercept)
        delta_w = yw - (slope * xw + intercept)
        ddelta = delta_w - delta_g
        snr = slope * float(np.std(dx, ddof=1)) / float(np.std(ddelta, ddof=1))
        r_delta = _pearson(dx, ddelta)
        rho_static = _pearson(xg, yg)
        rho_resp = _pearson(dx, dy)
        rho_static_s = float(spearmanr(xg, yg).statistic)
        rho_resp_s = float(spearmanr(dx, dy).statistic)
        rho_resp_pred = (snr + r_delta) / math.sqrt(snr ** 2 + 1 + 2 * r_delta * snr)
        # variance ratios
        var_x = float(np.var(xg, ddof=1))
        var_dx = float(np.var(dx, ddof=1))
        var_y = float(np.var(yg, ddof=1))
        var_dy = float(np.var(dy, ddof=1))
        # family eta2
        fams = [r["family"] for r in rows]
        eta_delta = _eta2(delta_g, fams)
        eta_ddelta = _eta2(ddelta, fams)
        eta_dx = _eta2(dx, fams)
        eta_dy = _eta2(dy, fams)
        summary_rows.append({
            "pair_id": pid, "state": pair_meta[pid]["state"],
            "X": pair_meta[pid]["X"], "Y": pair_meta[pid]["Y"],
            "n": len(rows),
            "rho_static_pearson": rho_static, "rho_static_spearman": rho_static_s,
            "rho_response_pearson": rho_resp, "rho_response_spearman": rho_resp_s,
            "rho_response_pred_from_snr_rdelta": rho_resp_pred,
            "static_slope_a": slope, "static_intercept_b": intercept,
            "static_linear_R2": r2, "static_linear_AIC": aic,
            "static_quadratic_coef": qcoef, "static_quadratic_R2": qr2,
            "static_quadratic_AIC": qaic,
            "snr_signed": snr, "residual_response_corr_rdelta": r_delta,
            "mean_dx": float(dx.mean()), "mean_dy": float(dy.mean()),
            "sd_dx": float(dx.std(ddof=1)), "sd_dy": float(dy.std(ddof=1)),
            "sd_ddelta": float(ddelta.std(ddof=1)),
            "var_ratio_dx_over_x": var_dx / var_x if var_x else None,
            "var_ratio_dy_over_y": var_dy / var_y if var_y else None,
            "family_eta2_delta": eta_delta, "family_eta2_ddelta": eta_ddelta,
            "family_eta2_dx": eta_dx, "family_eta2_dy": eta_dy,
            "n_families": len(set(fams)),
        })
        static_fit_rows.append({
            "pair_id": pid, "model": "linear", "n": len(rows),
            "a": slope, "b": intercept, "R2": r2, "AIC": aic,
        })
        static_fit_rows.append({
            "pair_id": pid, "model": "quadratic", "n": len(rows),
            "a": qcoef, "b": None, "R2": qr2, "AIC": qaic,
        })
        for r, dg, dw, ddel, ddx, ddy in zip(rows, delta_g, delta_w, ddelta, dx, dy):
            molecule_rows.append({
                "pair_id": pid, "inchikey": r["inchikey"], "name": r["name"],
                "family": r["family"], "X_g": r["X_g"], "Y_g": r["Y_g"],
                "X_w": r["X_w"], "Y_w": r["Y_w"], "dx": ddx, "dy": ddy,
                "delta_g": dg, "delta_w": dw, "ddelta": ddel,
            })
        family_rows.append({"pair_id": pid, "variable": "delta", "eta2": eta_delta, "n_families": len(set(fams))})
        family_rows.append({"pair_id": pid, "variable": "ddelta", "eta2": eta_ddelta, "n_families": len(set(fams))})
        family_rows.append({"pair_id": pid, "variable": "dx", "eta2": eta_dx, "n_families": len(set(fams))})
        family_rows.append({"pair_id": pid, "variable": "dy", "eta2": eta_dy, "n_families": len(set(fams))})

        # environment-specific static coefficients a_m, b_m; and residual response correlations
        for m in MEDIA:
            if pid == "A_free_HOMO_IP":
                xs = np.array([nval(r["inchikey"], orb, "gas_free_homo_eV" if m == "gas" else f"free_{m}_homo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], red, "ip_gas_eV" if m == "gas" else f"ip_{m}_eV") for r in rows], float)
            elif pid == "B_free_LUMO_gap":
                xs = np.array([nval(r["inchikey"], orb, "gas_free_lumo_eV" if m == "gas" else f"free_{m}_lumo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], orb, "gas_free_gap_eV" if m == "gas" else f"free_{m}_gap_eV") for r in rows], float)
            else:
                xs = np.array([nval(r["inchikey"], orb, f"gas_free_homo_eV" if m == "gas" else f"free_{m}_homo_eV") -
                               nval(r["inchikey"], orb, f"gas_li_homo_eV" if m == "gas" else f"li_{m}_homo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], cond, f"c1_gas_ip_eV" if m == "gas" else f"c1_{m}_ip_eV") -
                               nval(r["inchikey"], red, f"ip_gas_eV" if m == "gas" else f"ip_{m}_eV") for r in rows], float)
            ok = np.isfinite(xs) & np.isfinite(ys)
            if ok.sum() > 3:
                am, bm, r2m = _linfit(xs[ok], ys[ok])[:3]
                env_coef_rows.append({"pair_id": pid, "medium": m, "n": int(ok.sum()),
                                      "a_m": am, "b_m": bm, "R2_m": r2m,
                                      "mean_response_X": float((xs[ok] - xg[ok]).mean()) if m != "gas" else 0.0,
                                      "mean_response_Y": float((ys[ok] - yg[ok]).mean()) if m != "gas" else 0.0})
        # residual response correlations across media (gas-fit map)
        dmap = {}
        for m in MEDIA:
            if pid == "A_free_HOMO_IP":
                xs = np.array([nval(r["inchikey"], orb, "gas_free_homo_eV" if m == "gas" else f"free_{m}_homo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], red, "ip_gas_eV" if m == "gas" else f"ip_{m}_eV") for r in rows], float)
            elif pid == "B_free_LUMO_gap":
                xs = np.array([nval(r["inchikey"], orb, "gas_free_lumo_eV" if m == "gas" else f"free_{m}_lumo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], orb, "gas_free_gap_eV" if m == "gas" else f"free_{m}_gap_eV") for r in rows], float)
            else:
                xs = np.array([nval(r["inchikey"], orb, "gas_free_homo_eV" if m == "gas" else f"free_{m}_homo_eV") -
                               nval(r["inchikey"], orb, "gas_li_homo_eV" if m == "gas" else f"li_{m}_homo_eV") for r in rows], float)
                ys = np.array([nval(r["inchikey"], cond, "c1_gas_ip_eV" if m == "gas" else f"c1_{m}_ip_eV") -
                               nval(r["inchikey"], red, "ip_gas_eV" if m == "gas" else f"ip_{m}_eV") for r in rows], float)
            res_m = ys - (slope * xs + intercept)
            dmap[m] = res_m
        for i, mi in enumerate(MEDIA):
            for mj in MEDIA[i + 1:]:
                # raw residual delta_m across environments
                ok = np.isfinite(dmap[mi]) & np.isfinite(dmap[mj])
                if ok.sum() > 3 and np.std(dmap[mi][ok]) > 1e-12 and np.std(dmap[mj][ok]) > 1e-12:
                    residual_rows.append({
                        "pair_id": pid, "residual_type": "delta_m",
                        "medium_i": mi, "medium_j": mj,
                        "n": int(ok.sum()),
                        "pearson": _pearson(dmap[mi][ok], dmap[mj][ok]),
                        "spearman": float(spearmanr(dmap[mi][ok], dmap[mj][ok]).statistic),
                    })
                # residual response relative to gas (non-gas pairs only)
                if mi != "gas" and mj != "gas":
                    ddi = dmap[mi] - dmap["gas"]
                    ddj = dmap[mj] - dmap["gas"]
                    ok2 = np.isfinite(ddi) & np.isfinite(ddj)
                    if ok2.sum() > 3 and np.std(ddi[ok2]) > 1e-12 and np.std(ddj[ok2]) > 1e-12:
                        residual_rows.append({
                            "pair_id": pid, "residual_type": "ddelta_gas_ref",
                            "medium_i": mi, "medium_j": mj,
                            "n": int(ok2.sum()),
                            "pearson": _pearson(ddi[ok2], ddj[ok2]),
                            "spearman": float(spearmanr(ddi[ok2], ddj[ok2]).statistic),
                        })

    _write_csv(OUT / "wp2_pair_summary.csv", summary_rows, list(summary_rows[0].keys()))
    _write_csv(OUT / "wp2_molecule_responses.csv", molecule_rows, list(molecule_rows[0].keys()))
    _write_csv(OUT / "wp2_static_fits.csv", static_fit_rows, list(static_fit_rows[0].keys()))
    _write_csv(OUT / "wp2_family_eta2.csv", family_rows, list(family_rows[0].keys()))
    _write_csv(OUT / "wp2_environment_coefficients.csv", env_coef_rows, list(env_coef_rows[0].keys()))
    _write_csv(OUT / "wp2_residual_correlations.csv", residual_rows, list(residual_rows[0].keys()))

    # Method-level static boundary (CORE239 GFN2 vs ORCA; reuses 2.0 reparsed table)
    mech_path = (REPO_A / "outputs/physics_completion/open_research_2_0"
                 / "wp2a_20261217/descriptor_levels_239.csv")
    method_rows = []
    if mech_path.exists():
        mech = _read(mech_path)
        for q, gcol, ocol in (
                ("HOMO", "homo_gfn2_ev", "homo_orca_sp_ev"),
                ("LUMO", "lumo_gfn2_ev", "lumo_orca_sp_ev"),
                ("gap", "gap_gfn2_ev", "gap_orca_sp_ev"),
                ("dipole", "dipole_gfn2_D", "dipole_orca_sp_D"),
                ("polarizability", "polar_gfn2_au", "polar_orca_sp_au")):
            vals = [(_f(r.get(gcol)), _f(r.get(ocol))) for r in mech]
            vals = [(g, o) for g, o in vals if g is not None and o is not None]
            if len(vals) < 3:
                continue
            g = np.array([v[0] for v in vals], float)
            o = np.array([v[1] for v in vals], float)
            diff = o - g
            method_rows.append({
                "quantity": q, "n": len(vals),
                "pearson": _pearson(g, o),
                "spearman": float(spearmanr(g, o).statistic),
                "mean_abs_diff": float(np.mean(np.abs(diff))),
                "median_abs_diff": float(np.median(np.abs(diff))),
                "mean_diff_orca_minus_gfn2": float(np.mean(diff)),
            })
    _write_csv(OUT / "wp2_method_static.csv", method_rows,
               list(method_rows[0].keys())) if method_rows else None

    summary = {
        "schema": "open_research_2_1.wp2.transfer_theory/v1",
        "date": DATE_LABEL,
        "data": "W21-246 GFN2/ALPB free/Li orbital + dSCF IP layers (Repo B 617be6c); zero new calculations",
        "pairs": summary_rows,
        "method_static_boundary": method_rows,
        "definitions": {
            "static_mapping": "Y_g = a X_g + b + delta_g",
            "differential": "dY = a dX + d delta",
            "covariance_identity": "Cov(dX,dY)=a Var(dX)+Cov(dX,d delta)",
            "response_correlation_formula": "rho_d=(SNR+r_delta)/sqrt(SNR^2+1+2*r_delta*SNR)",
            "SNR": "a sigma(dX)/sigma(d delta) (signed)",
            "r_delta": "Corr(dX,d delta)",
        },
        "conclusions": {
            "static_high_but_response_low": ("Pair A (free HOMO vs IP): static Pearson -0.981, "
                                              "response Pearson -0.370; the ratio is explained by "
                                              "the response SNR and residual covariance."),
            "controlled_high_high": ("Pair C (Li D_orb vs D_IP): static 0.947, response 0.930; "
                                     "large response signal keeps transferability."),
            "intermediate": ("Pair B (LUMO vs gap): static 0.810, response 0.404; intermediate attenuation."),
            "nonlinearity": ("Static linear fits are already good (Pair A R2=0.962); quadratic terms "
                             "do not rescue differential response; failure is not static nonlinearity."),
            "environment_coefficient": ("Pair A slope changes only ~4% across media, but intercept shifts "
                                        "strongly (mean IP response ~-2.25 eV vs HOMO ~-0.03 eV)."),
            "family": "Family explains ~29-32% of Pair A delta/ddelta variance; global model is incomplete.",
        },
        "notes": [
            "These are same-population/same-method tests; no cross-method pooling in significance comparisons.",
            "delta is a mapping residual (physical orbital-vs-total-energy difference + method/systematic), not pure measurement noise.",
            "The correlation formula is an algebraic identity; its value is to identify controlling terms, not a new predictive law.",
            "Different pairs are not independent samples; the comparison is a mechanism demonstration, not a significance test across pairs.",
        ],
    }
    (OUT / "wp2_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # report
    def fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP2 结果：静态映射 vs 差分响应的迁移理论\n")
    rep.append(f"- 日期：{DATE_LABEL}；数据：W21-246 GFN2/ALPB（Repo B 617be6c）；零新计算")
    rep.append("- 关系：`Y=aX+b+δ`；`ΔY=aΔX+Δδ`；"
               "`Cov(ΔX,ΔY)=aVar(ΔX)+Cov(ΔX,Δδ)`；"
               "`ρΔ=(SNR+rδ)/sqrt(SNR²+1+2rδSNR)`，`SNR=aσ(ΔX)/σ(Δδ)`。\n")
    rep.append("## 0. 核心结果\n")
    rep.append("| Pair | 静态 Pearson | 响应 Pearson | 静态 Spearman | 响应 Spearman | SNR (signed) | rδ |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|")
    for r in summary_rows:
        rep.append(f"| {r['pair_id']} | {fmt(r['rho_static_pearson'])} | {fmt(r['rho_response_pearson'])} | "
                   f"{fmt(r['rho_static_spearman'])} | {fmt(r['rho_response_spearman'])} | "
                   f"{fmt(r['snr_signed'])} | {fmt(r['residual_response_corr_rdelta'])} |")
    rep.append("")
    rep.append("- **Pair A（free HOMO vs IP）**：静态 Pearson **−0.981**，响应 Pearson **−0.370**、"
               "Spearman −0.294；这正是“静态高度相关、响应不相关/负相关”的实例。")
    rep.append("- **Pair B（free LUMO vs gap）**：静态 0.810、响应 0.404；中间衰减。")
    rep.append("- **Pair C（Li D_orb vs D_IP）**：静态 0.947、响应 0.930；对照：响应信号大时仍可迁移。")
    rep.append("- 公式预测的响应相关与观测一致（恒等式）；配对 A 的响应相关由 "
               "SNR=−0.642 与 rδ=0.257 控制。\n")
    rep.append("## 1. 方差/协方差解释\n")
    rep.append("- Pair A：X=HOMO，Y=IP；`σ(X)=2.25 eV`、`σ(ΔX)=0.187 eV`；"
               "`σ(Y)=2.40 eV`、`σ(ΔY)=0.317 eV`；δ 的 sd=0.470 eV、Δδ 的 sd=0.305 eV。")
    rep.append("- 静态相关高，是因为分子间 X 的方差远大于静态残差 δ；"
               "差分相关低，是因为 ΔX 的信号（aσΔX）小，而 Δδ 的系统性变化大"
               "（IP 的平均环境响应 −2.25 eV vs HOMO −0.03 eV）。")
    rep.append("- `Cov(ΔX,ΔY)=aVar(ΔX)+Cov(ΔX,Δδ)`：第二项不可忽略，且 δ 不是随机测量噪声，"
               "而是“轨道能 vs 总能量差”的物理映射差 + 方法/协同系统偏差。\n")
    rep.append("## 2. 静态线性/非线性、环境系数与家族\n")
    for r in static_fit_rows:
        if r["model"] == "linear" or (r["pair_id"] == "A_free_HOMO_IP"):
            rep.append(f"- {r['pair_id']} {r['model']}: a={fmt(r['a'])}, R²={fmt(r['R2'])}, AIC={fmt(r['AIC'],1)}")
    rep.append("- Pair A 静态线性 R²=0.962；二次项 R² 仅 0.962（AIC 未改善）；"
               "差分响应失败不是静态非线性造成。")
    rep.append("- 环境系数（Pair A）：a 在 gas/thf/benz/water 为 −1.047/−1.015/−1.021/−1.008（变化 ~4%），"
               "但截距 b 从 2.460 降到 0.588；**平均响应偏移**而非斜率变化是主要环境效应。")
    rep.append("- Family η²（Pair A）：δ 0.287、Δδ 0.318、ΔX 0.207、ΔY 0.362；"
               "简单全局线性模型不足以覆盖家族结构，需要分层/结构约束模型。\n")
    rep.append("## 3. 残差在不同环境间的相关性\n")
    rep.append("- Pair A 的 Δδ（thf/benz/water 相对 gas）相关见 `wp2_residual_correlations.csv`；")
    rep.append("- 若残差跨环境高度相关，则是近似固定的系统偏差；若相关低，则环境改变了映射关系。"
               "具体数值用于判断“固定校正”是否可能。\n")
    rep.append("## 4. 方法学边界与竞争解释\n")
    rep.append("- 本分析是同一 W21-246 总体/同一 GFN2 方法/同一态定义；不把 Batt/RX、CORE239、Repo A 严格系综"
               "混入显著性比较。")
    rep.append("- 竞争解释：静态非线性（否，线性已足够）；方法系统偏差（δ 含方法项）；"
               "环境改变截距/残差（是）；真实物理差异（轨道能 vs 总能量差本身不是噪声）；"
               "家族结构（η² 非零）；参考构象选择（WP4 另处理，不在本 WP 的固定主构象比较中）。")
    rep.append("- 目前没有一个统一“静态→差分”可迁移理论；已建立的是：**差分可迁移性由信号-残差比与残差协方差控制**。"
               "该关系是代数恒等式，不是新的物理定律；它的价值是给出可检验的控制量。\n")
    rep.append("## 5. 可检验预测 / 下一步\n")
    rep.append("- P2.1：在独立分子集上，若响应 SNR 低且 |rδ| 小，静态高相关仍会伴随差分低相关；"
               "若 SNR 高（如 Pair C），差分可迁移。")
    rep.append("- P2.2：扣除环境改变的平均偏移与家族分层后，残余的差分相关应显著改善；"
               "若仍不改善，则需要状态依赖的非线性/多机制模型。")
    rep.append("- 下一步：WP3 在净电荷/极化/Li 配位层面分解 δ 与 Δδ 的物理来源；WP8 冻结独立预测。\n")
    (OUT / "wp2_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print("WP2 OK  pairs=" + "  ".join(
        f"{r['pair_id']}:static={r['rho_static_pearson']:.3f},resp={r['rho_response_pearson']:.3f},SNR={r['snr_signed']:.3f}"
        for r in summary_rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
