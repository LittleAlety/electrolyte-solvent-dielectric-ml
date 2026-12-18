#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP5: OR-P5 power, effect-size uncertainty and confirmation design.

Design/simulation only (zero new calculations).  Uses the exploratory OR-P5 rows
(n=23) and Repo A/B metadata.  Pre-registration:
docs/OPEN_RESEARCH_2_1_PREREG_WP5_20261217.md

Outputs:
  outputs/physics_completion/open_research_2_1/wp5_20261217/
    wp5_effect_size.csv
    wp5_bootstrap_stats.csv
    wp5_power_curve.csv
    wp5_sensitivity.csv
    wp5_plan_options.csv
    wp5_summary.json
    wp5_report.md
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
from scipy.stats import norm

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs/physics_completion/open_research_2_1" / "wp5_20261217"
BASE_20 = REPO_A / "outputs/physics_completion/open_research_2_0"
DATE_LABEL = "2026-12-17"
SEED = 20261217
B = 5000
RHO0 = 0.6
R0 = 0.382
RATIO0 = 1.15


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v, default=math.nan):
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


def _pearson(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return float(np.corrcoef(x, y)[0, 1])


def _spearman(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    # average ties not needed here for continuous values; use scipy-free rank
    return float(np.corrcoef(rx, ry)[0, 1])


def _ols_slope(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    return float(np.polyfit(x, y, 1)[0])


def _stats(x, y) -> dict:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    mx, my = float(np.mean(x)), float(np.mean(y))
    ratio = my / mx if mx != 0 else math.nan
    ratios = y / x
    return {
        "n": len(x),
        "mean_D_G": mx, "mean_D_orb": my,
        "pearson": _pearson(x, y), "spearman": _spearman(x, y),
        "ratio_of_means": ratio,
        "mean_abs_diff": float(np.mean(np.abs(y - x))),
        "mean_diff_orb_minus_G": float(np.mean(y - x)),
        "ols_slope_orb_on_G": _ols_slope(x, y),
        "median_per_molecule_ratio": float(np.median(ratios)),
        "min_D_G": float(np.min(x)), "max_D_G": float(np.max(x)),
    }


def main() -> int:
    orp5 = json.loads((REPO_A / "outputs/physics_completion/open_research/wp_a5_20261217/orp5_orbital_vs_free.json").read_text(encoding="utf-8"))
    rows = orp5["rows"]
    fam = {r["molecule"]: r["family"] for r in _read(
        REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv")}
    for r in rows:
        r["family"] = fam.get(r["molecule"], "")
    x = np.array([_f(r["D_G_ev"]) for r in rows], float)
    y = np.array([_f(r["D_orb_ev"]) for r in rows], float)
    fams = [r["family"] for r in rows]
    cohorts = [r["cohort"] for r in rows]
    n = len(x)
    rng = np.random.default_rng(SEED)

    # -------------------------------------------------- effect size table -----
    effect_rows = []
    for i, r in enumerate(rows):
        ratio = y[i] / x[i] if x[i] != 0 else math.nan
        effect_rows.append({
            "molecule": r["molecule"], "family": r["family"],
            "cohort": r["cohort"], "D_G_ev": float(x[i]), "D_orb_ev": float(y[i]),
            "difference_orb_minus_G_ev": float(y[i] - x[i]),
            "ratio_orb_over_G": ratio,
        })
    _write_csv(OUT / "wp5_effect_size.csv", effect_rows,
               list(effect_rows[0].keys()))

    point = _stats(x, y)
    # bootstrap
    boot = {k: [] for k in ("pearson", "spearman", "ratio_of_means",
                            "mean_abs_diff", "mean_diff_orb_minus_G",
                            "ols_slope_orb_on_G", "median_per_molecule_ratio")}
    for _ in range(B):
        idx = rng.integers(0, n, n)
        s = _stats(x[idx], y[idx])
        for k in boot:
            boot[k].append(s[k])

    def ci(a):
        a = np.asarray([v for v in a if math.isfinite(v)], float)
        return float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))

    boot_rows = []
    for k, v in boot.items():
        lo, hi = ci(v)
        boot_rows.append({"statistic": k, "point": point[k],
                          "ci_lo": lo, "ci_hi": hi, "bootstrap_B": B,
                          "seed": SEED})
    _write_csv(OUT / "wp5_bootstrap_stats.csv", boot_rows,
               list(boot_rows[0].keys()))

    # stratified / leave-one-out sensitivity
    idx_main = [i for i, c in enumerate(cohorts) if c == "main"]
    idx_ext = [i for i, c in enumerate(cohorts) if c == "extension"]
    idx_no_ps = [i for i, r in enumerate(rows) if r["molecule"] != "PS"]
    loo_pearson = []
    loo_ratio = []
    for i in range(n):
        keep = [j for j in range(n) if j != i]
        s = _stats(x[keep], y[keep])
        loo_pearson.append((rows[i]["molecule"], s["pearson"]))
        loo_ratio.append((rows[i]["molecule"], s["ratio_of_means"]))
    sens_rows = [
        {"scenario": "all_23", "n": n, **{k: point[k] for k in ("pearson", "spearman", "ratio_of_means", "mean_abs_diff", "mean_diff_orb_minus_G", "ols_slope_orb_on_G", "median_per_molecule_ratio")}},
        {"scenario": "main_12", "n": len(idx_main), **{k: _stats(x[idx_main], y[idx_main])[k] for k in ("pearson", "spearman", "ratio_of_means", "mean_abs_diff", "mean_diff_orb_minus_G", "ols_slope_orb_on_G", "median_per_molecule_ratio")}},
        {"scenario": "extension_11", "n": len(idx_ext), **{k: _stats(x[idx_ext], y[idx_ext])[k] for k in ("pearson", "spearman", "ratio_of_means", "mean_abs_diff", "mean_diff_orb_minus_G", "ols_slope_orb_on_G", "median_per_molecule_ratio")}},
        {"scenario": "exclude_PS", "n": len(idx_no_ps), **{k: _stats(x[idx_no_ps], y[idx_no_ps])[k] for k in ("pearson", "spearman", "ratio_of_means", "mean_abs_diff", "mean_diff_orb_minus_G", "ols_slope_orb_on_G", "median_per_molecule_ratio")}},
    ]
    loo_r_values = [v for _, v in loo_pearson]
    loo_ratio_values = [v for _, v in loo_ratio]
    _write_csv(OUT / "wp5_sensitivity.csv", sens_rows,
               list(sens_rows[0].keys()))

    # ratio instability diagnostics
    small_dg = {
        "n_abs_DG_lt_0.1": int(np.sum(np.abs(x) < 0.1)),
        "n_abs_DG_lt_0.2": int(np.sum(np.abs(x) < 0.2)),
        "per_molecule_ratio_min": float(np.nanmin(y / x)),
        "per_molecule_ratio_max": float(np.nanmax(y / x)),
        "median_per_molecule_ratio": float(np.nanmedian(y / x)),
        "ratio_of_means": point["ratio_of_means"],
        "mean_diff_orb_minus_G": point["mean_diff_orb_minus_G"],
        "ols_slope_orb_on_G": point["ols_slope_orb_on_G"],
    }

    # -------------------------------------------------- analytic power --------
    z_a2 = norm.ppf(0.975)
    z_a1 = norm.ppf(0.95)
    z_pow = norm.ppf(0.80)
    zr = math.atanh(R0)
    z06 = math.atanh(RHO0)
    n_req_e1 = ((z_a2 + z_pow) / zr) ** 2 + 3
    n_req_e2 = ((z_a1 + z_pow) / (z06 - zr)) ** 2 + 3

    # -------------------------------------------------- MC power --------------
    means = [float(np.mean(x)), float(np.mean(y))]
    sds = [float(np.std(x, ddof=1)), float(np.std(y, ddof=1))]
    cov = [[sds[0] ** 2, R0 * sds[0] * sds[1]],
           [R0 * sds[0] * sds[1], sds[1] ** 2]]
    mean_vec = np.array(means)
    cov_mat = np.array(cov)

    def sim_power(nn, true_r, Bsim=3000):
        if nn <= 4:
            return {"power_E1_two_sided_rho0": 0.0,
                    "power_E2_one_sided_rho_lt_0.6": 0.0,
                    "power_ratio_point_gt_1.15": 0.0,
                    "power_ratio_ci_lower_gt_1.15": 0.0,
                    "power_joint_point": 0.0,
                    "power_joint_ci_lower": 0.0}
        cov_r = cov_mat.copy()
        cov_r[0, 1] = cov_r[1, 0] = true_r * sds[0] * sds[1]
        draws = rng.multivariate_normal(mean_vec, cov_r, size=(Bsim, nn))
        xs = draws[:, :, 0]
        ys = draws[:, :, 1]
        # Pearson per row
        xc = xs - xs.mean(axis=1, keepdims=True)
        yc = ys - ys.mean(axis=1, keepdims=True)
        den = np.sqrt((xc ** 2).sum(axis=1) * (yc ** 2).sum(axis=1))
        rr = (xc * yc).sum(axis=1) / den
        rr = np.clip(rr, -0.999999, 0.999999)
        # E1 two-sided H0: rho=0
        z1 = np.arctanh(rr) * math.sqrt(nn - 3)
        p_e1 = np.mean(np.abs(z1) > z_a2)
        # E2 one-sided rho<0.6
        z2 = (np.arctanh(rr) - z06) * math.sqrt(nn - 3)
        p_e2 = np.mean(z2 < -z_a1)
        # ratio of means
        mx = xs.mean(axis=1)
        my = ys.mean(axis=1)
        rat = my / mx
        p_ratio = np.mean(rat > RATIO0)
        # delta-method CI lower bound on ratio (only mx>0)
        vx = xs.var(axis=1, ddof=1)
        vy = ys.var(axis=1, ddof=1)
        cxy = ((xc * yc).sum(axis=1)) / (nn - 1)
        se = np.sqrt(np.maximum(vy + rat ** 2 * vx - 2 * rat * cxy, 0) / nn) / np.abs(mx)
        lower = rat - z_a2 * se
        p_ratio_ci = np.mean(lower > RATIO0)
        p_joint_point = np.mean((z2 < -z_a1) & (rat > RATIO0))
        p_joint_ci = np.mean((z2 < -z_a1) & (lower > RATIO0))
        return {
            "power_E1_two_sided_rho0": float(p_e1),
            "power_E2_one_sided_rho_lt_0.6": float(p_e2),
            "power_ratio_point_gt_1.15": float(p_ratio),
            "power_ratio_ci_lower_gt_1.15": float(p_ratio_ci),
            "power_joint_point": float(p_joint_point),
            "power_joint_ci_lower": float(p_joint_ci),
        }

    power_rows = []
    grid = [30, 52, 60, 77, 90, 100, 120, 150]
    for nn in grid:
        p = sim_power(nn, R0, 3000)
        p.update({"n": nn, "true_r": R0})
        power_rows.append(p)
    _write_csv(OUT / "wp5_power_curve.csv", power_rows,
               list(power_rows[0].keys()))

    # sensitivity true r
    sens_sim = []
    for true_r in (0.30, 0.382, 0.45):
        for nn in (77, 100):
            p = sim_power(nn, true_r, 2000)
            p.update({"scenario": "true_r_sensitivity", "true_r": true_r, "n": nn})
            sens_sim.append(p)

    # family cluster simulation (E2 power)
    fam_sizes = Counter(fams)
    cluster_sizes = list(fam_sizes.values())

    def cluster_power(nn, icc, true_r=R0, Bsim=2000):
        # sample cluster sizes until nn individuals
        groups = []
        while sum(groups) < nn:
            s = int(rng.choice(cluster_sizes))
            groups.append(s)
        # trim last
        excess = sum(groups) - nn
        if excess > 0:
            groups[-1] -= excess
        groups = [g for g in groups if g > 0]
        gcount = len(groups)
        # cluster effects and residuals
        cov_eff = np.array([[icc * sds[0] ** 2, true_r * icc * sds[0] * sds[1]],
                            [true_r * icc * sds[0] * sds[1], icc * sds[1] ** 2]])
        cov_res = np.array([[(1 - icc) * sds[0] ** 2, true_r * (1 - icc) * sds[0] * sds[1]],
                            [true_r * (1 - icc) * sds[0] * sds[1], (1 - icc) * sds[1] ** 2]])
        eff = rng.multivariate_normal([0, 0], cov_eff, size=(Bsim, gcount))
        # draw one residual per individual using group index
        gidx = np.repeat(np.arange(gcount), groups)
        res = rng.multivariate_normal([0, 0], cov_res, size=(Bsim, nn))
        xs = mean_vec[0] + eff[:, gidx, 0] + res[:, :, 0]
        ys = mean_vec[1] + eff[:, gidx, 1] + res[:, :, 1]
        xc = xs - xs.mean(axis=1, keepdims=True)
        yc = ys - ys.mean(axis=1, keepdims=True)
        rr = (xc * yc).sum(axis=1) / np.sqrt((xc ** 2).sum(axis=1) * (yc ** 2).sum(axis=1))
        rr = np.clip(rr, -0.999999, 0.999999)
        z2 = (np.arctanh(rr) - z06) * math.sqrt(nn - 3)
        return float(np.mean(z2 < -z_a1))

    cluster_rows = []
    for icc in (0.0, 0.1, 0.2, 0.3):
        for nn in (77, 100):
            cluster_rows.append({"icc": icc, "n": nn,
                                 "power_E2_cluster": cluster_power(nn, icc, R0, 1500)})
    # missingness simulation
    miss_rows = []
    for miss in (0.0, 0.05, 0.10, 0.20):
        # MCAR
        draws = rng.multivariate_normal(mean_vec, cov_mat, size=(2000, 77))
        xs, ys = draws[:, :, 0], draws[:, :, 1]
        keep = rng.random((2000, 77)) >= miss
        # recompute correlation then E2 using simulated n_eff
        n_eff = 77 * (1 - miss)
        rr = []
        for b in range(2000):
            xb = xs[b, keep[b]]
            yb = ys[b, keep[b]]
            if len(xb) > 2:
                rr.append(_pearson(xb, yb))
        rr = np.array(rr)
        z2 = (np.arctanh(np.clip(rr, -0.999999, 0.999999)) - z06) * math.sqrt(max(n_eff - 3, 1))
        miss_rows.append({"mechanism": "MCAR", "missing": miss, "n": 77,
                          "n_eff": n_eff,
                          "power_E2": float(np.mean(z2 < -z_a1)),
                          "mean_pearson": float(np.mean(rr))})
        # informative: drop lowest D_G fraction
        nobs = int(round(77 * (1 - miss)))
        rr2 = []
        for b in range(2000):
            xs_b = xs[b]
            ys_b = ys[b]
            order = np.argsort(xs_b)[77 - nobs:]
            rr2.append(_pearson(xs_b[order], ys_b[order]))
        rr2 = np.array(rr2)
        z2b = (np.arctanh(np.clip(rr2, -0.999999, 0.999999)) - z06) * math.sqrt(max(nobs - 3, 1))
        miss_rows.append({"mechanism": "informative_drop_low_DG", "missing": miss,
                          "n": 77, "n_eff": nobs,
                          "power_E2": float(np.mean(z2b < -z_a1)),
                          "mean_pearson": float(np.mean(rr2))})
    _write_csv(OUT / "wp5_missingness.csv", miss_rows,
               list(miss_rows[0].keys())) if miss_rows else None
    _write_csv(OUT / "wp5_family_cluster.csv", cluster_rows,
               list(cluster_rows[0].keys())) if cluster_rows else None
    _write_csv(OUT / "wp5_true_r_sensitivity.csv", sens_sim,
               list(sens_sim[0].keys())) if sens_sim else None

    # ------------------------------------------- candidate pool & cost -------
    cand = _read(BASE_20 / "wp4_20261217/wp4_li_candidate_pool.csv")
    union = {r["inchikey"]: r for r in _read(
        REPO_A / "outputs/physics_completion/open_research_2_1/wp1_20261217/cross_repo_identity_union.csv")}
    cand_cls = Counter(union.get(r["inchikey"], {}).get("identity_class", "not_in_union") for r in cand)
    cand_fams = Counter(r.get("family", "") for r in cand)

    # new external carbonate candidates (for a family-balanced confirmation design)
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    a23 = {r["inchikey"] for r in _read(
        REPO_A / "outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv")}
    patt = Chem.MolFromSmarts("[CX3](=O)([OX2][#6])[OX2][#6]")
    ext_carb = {}
    for rr in _read(REPO_B / "data/processed/redox_merged.csv"):
        ik = (rr.get("inchikey") or "").strip()
        smi = (rr.get("smiles") or "").strip()
        if not ik or ik in ext_carb or ik in a23 or ik in union:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None or "." in smi or Chem.GetFormalCharge(mol) != 0:
            continue
        if mol.HasSubstructMatch(patt):
            ext_carb[ik] = {
                "inchikey": ik, "source": rr.get("source", ""),
                "name": rr.get("name", ""), "smiles": smi,
                "HOMO_ev": rr.get("HOMO", ""), "IP_ev": rr.get("IP", ""),
                "EA_ev": rr.get("EA", ""),
            }
    ext_carb_rows = list(ext_carb.values())
    _write_csv(OUT / "wp5_external_carbonate_candidates.csv", ext_carb_rows,
               list(ext_carb_rows[0].keys())) if ext_carb_rows else None
    ext_carb_counts = Counter(r["source"] for r in ext_carb_rows)
    # cost units: state-conformer legs; historical main 12 ensemble 81 legs
    ens = _read(REPO_A / "outputs/physics_completion/ensembles/production_ensemble_labels.csv")
    hist_legs = sum(int(r["n_unique"]) for r in ens)
    hist_mols = len(set(r["name"] for r in ens))
    plan_rows = []
    for name, nn, legs, ensemble in (
            ("pilot_2_single", 2, 2 * 4, "none"),
            ("diagnostic_12_single", 12, 12 * 4, "none"),
            ("medium_24_single", 24, 24 * 4, "none"),
            ("full_77_single", 77, 77 * 4, "none"),
            ("full_77_plus_12_ensemble", 77, 77 * 4 - 12 * 4 + hist_legs, "12-molecule historical ensemble size proxy"),
            ("full_77_all_ensemble_proxy", 77, int(round(77 * 4 * hist_legs / (hist_mols * 4))), "all ensemble proxy")):
        # find power at nearest n in grid
        p = sim_power(nn, R0, 1500) if nn not in (77, 100) else next(
            (q for q in power_rows if q["n"] == nn), sim_power(nn, R0, 1500))
        plan_rows.append({
            "plan": name, "n": nn, "state_conformer_legs": legs,
            "ensemble_subset": ensemble,
            "power_E1": p.get("power_E1_two_sided_rho0"),
            "power_E2": p.get("power_E2_one_sided_rho_lt_0.6"),
            "power_joint_point": p.get("power_joint_point"),
            "power_joint_ci_lower": p.get("power_joint_ci_lower"),
            "answers": ("E1/E2/joint design questions with stated assumptions" if nn >= 52 else "pilot/feasibility only"),
            "does_not_answer": ("independent confirmation of OR-P5" if nn < 77 else "requires independent confirmation sample and protocol audit"),
            "stop_expand": ("stop if pilot effect/missingness violates assumptions" if nn < 77 else "expand only after pilot cost and failure-rate audit"),
        })
    # plan rows with simulation for 12/24 need power (sim_power supports any n)
    # overwrite plan power for 12/24/2 using sim_power
    for r in plan_rows:
        p = sim_power(r["n"], R0, 2000)
        r["power_E1"] = p["power_E1_two_sided_rho0"]
        r["power_E2"] = p["power_E2_one_sided_rho_lt_0.6"]
        r["power_joint_point"] = p["power_joint_point"]
        r["power_joint_ci_lower"] = p["power_joint_ci_lower"]
    _write_csv(OUT / "wp5_plan_options.csv", plan_rows,
               list(plan_rows[0].keys()))

    n_joint_point_80 = None
    n_joint_ci_80 = None
    for nn in range(40, 401, 5):
        p = sim_power(nn, R0, 1500)
        if n_joint_point_80 is None and p["power_joint_point"] >= 0.80:
            n_joint_point_80 = {"n": nn, **p}
        if n_joint_ci_80 is None and p["power_joint_ci_lower"] >= 0.80:
            n_joint_ci_80 = {"n": nn, **p}
        if n_joint_point_80 is not None and n_joint_ci_80 is not None:
            break

    summary = {
        "schema": "open_research_2_1.wp5.power_design/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_1_PREREG_WP5_20261217.md",
        "status": "DESIGN_ONLY_NOT_CONFIRMATORY",
        "n_exploratory": n,
        "effect_size": point,
        "bootstrap_ci": {r["statistic"]: [r["ci_lo"], r["ci_hi"]] for r in boot_rows},
        "stratified": {r["scenario"]: {k: r[k] for k in ("n", "pearson", "ratio_of_means")} for r in sens_rows},
        "leave_one_out": {
            "pearson_min": [min(loo_pearson, key=lambda t: t[1])],
            "pearson_max": [max(loo_pearson, key=lambda t: t[1])],
            "ratio_min": [min(loo_ratio, key=lambda t: t[1])],
            "ratio_max": [max(loo_ratio, key=lambda t: t[1])],
        },
        "ratio_instability": small_dg,
        "required_n": {
            "E1_two_sided_alpha_0.05_power_0.80": n_req_e1,
            "E2_one_sided_rho_lt_0.6_alpha_0.05_power_0.80": n_req_e2,
            "E4_joint_point_80pct_approx": n_joint_point_80,
            "E4_joint_ci_lower_80pct_approx": n_joint_ci_80,
        },
        "family_dependence": {
            "n_families": len(set(fams)),
            "family_sizes": dict(fam_sizes),
            "average_cluster_size": n / len(set(fams)),
            "design_effect_formula": "1+(m-1)*ICC",
            "cluster_power_rows": cluster_rows,
        },
        "missingness": miss_rows,
        "candidate_pool_198_identity": dict(cand_cls),
        "candidate_pool_198_families": dict(cand_fams),
        "external_new_carbonate_candidates": {
            "n": len(ext_carb_rows), "by_source": dict(ext_carb_counts),
            "note": ("Neutral single-component organic carbonates outside A23/union in "
                     "Batt-P30K/RX-392; candidate pool for a future family-balanced "
                     "confirmation design; no Li Gibbs exists yet."),
        },
        "cost": {
            "historical_main_12_ensemble_state_conformer_legs": hist_legs,
            "historical_main_12_molecules": hist_mols,
            "leg_definition": "one state-conformer opt+freq/single-point leg; NOT CPU-core-hours",
            "cpu_core_hours": "not_available_in_repo (see docs/44_week25_compute_budget_ledger.md)",
            "note": "cost must be measured by pilot; do not convert legs to core-hours without timing data",
        },
        "notes": [
            "All probabilities are simulation/design quantities under explicit assumptions; they are not experimental results.",
            "OR-P5 remains EXPLORATORY; no new calculations were run.",
            "E4 uses C1 (one-sided rho<0.6 significant) and ratio lower 95% CI > 1.15 in the conservative joint.",
            "Family cluster and missingness simulations are sensitivity analyses, not confirmation.",
        ],
    }
    (OUT / "wp5_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    rep = []
    rep.append("# WP5 结果：OR-P5 统计功效与独立确认设计（设计，非确认）\n")
    rep.append(f"- 日期：{DATE_LABEL}；协议：`docs/OPEN_RESEARCH_2_1_PREREG_WP5_20261217.md`")
    rep.append("- 数据：OR-P5 探索性 n=23；零新计算；OR-P5 仍 **EXPLORATORY**。\n")
    rep.append("## 0. 结论（设计）\n")
    rep.append(f"- 历史效应量：Pearson r=**{point['pearson']:.3f}**（bootstrap 95% "
               f"[{ci(boot['pearson'])[0]:.3f}, {ci(boot['pearson'])[1]:.3f}]）；"
               f"Spearman={point['spearman']:.3f}；mean ratio={point['ratio_of_means']:.3f}。")
    rep.append(f"- E1（H0:ρ=0，双侧 α=0.05，80% 功效）约需 **n≈{n_req_e1:.1f}**。")
    rep.append(f"- E2（H0:ρ≥0.6 vs ρ<0.6，单侧 α=0.05，80% 功效）约需 **n≈{n_req_e2:.1f}**。")
    rep.append("- 因此历史“52 个分子”只适用于 E1 的显著性检验，不能回答“r 是否低于 0.6”。")
    if n_joint_point_80:
        rep.append(f"- E4 联合判定（E2 显著 + ratio-of-means 点估计 >1.15）的 80% 功效约需 "
                   f"**n≈{n_joint_point_80['n']}**（点判据，宽松）。")
    if n_joint_ci_80:
        rep.append(f"- 若要求 mean ratio 的 95% CI 下限 >1.15（更严格联合判据），80% 功效约需 "
                   f"**n≈{n_joint_ci_80['n']}**（在本次模拟假设下）。")
    rep.append("")
    rep.append("## 1. 效应量不确定性\n")
    rep.append("| 统计量 | 点估计 | bootstrap 95% CI |")
    rep.append("|---|---:|---:|")
    for r in boot_rows:
        rep.append(f"| {r['statistic']} | {r['point']:.3f} | [{r['ci_lo']:.3f}, {r['ci_hi']:.3f}] |")
    rep.append("")
    rep.append("- 主集 12 / 扩展 11 / 排除 PS 的 r 分别为 "
               f"{sens_rows[1]['pearson']:.3f} / {sens_rows[2]['pearson']:.3f} / {sens_rows[3]['pearson']:.3f}；"
               "说明效应量对样本组成敏感。")
    rep.append("- leave-one-out Pearson 范围 "
               f"[{min(loo_r_values):.3f}, {max(loo_r_values):.3f}]；"
               "不能把 0.382 当成精确已知常数。\n")
    rep.append("## 2. 比值稳定性\n")
    rep.append(f"- 逐分子 ratio 范围 [{small_dg['per_molecule_ratio_min']:.2f}, "
               f"{small_dg['per_molecule_ratio_max']:.2f}]；median={small_dg['median_per_molecule_ratio']:.2f}，"
               f"ratio-of-means={small_dg['ratio_of_means']:.3f}。")
    rep.append(f"- |D_G|<0.1 有 {small_dg['n_abs_DG_lt_0.1']} 个、|D_G|<0.2 有 "
               f"{small_dg['n_abs_DG_lt_0.2']} 个；分母接近零使逐分子比值不稳定。")
    rep.append("- 推荐：正式判据使用 mean difference / OLS slope / ratio-of-means 并报告 bootstrap CI；"
               "不要用逐分子 ratio 的均值作为可迁移性判据。\n")
    rep.append("## 3. 功效曲线\n")
    rep.append("| n | E1 (ρ≠0) | E2 (ρ<0.6) | ratio>1.15 | 联合(点) | 联合(CI 下限) |")
    rep.append("|---:|---:|---:|---:|---:|---:|")
    for p in power_rows:
        rep.append(f"| {p['n']} | {p['power_E1_two_sided_rho0']:.3f} | "
                   f"{p['power_E2_one_sided_rho_lt_0.6']:.3f} | "
                   f"{p['power_ratio_point_gt_1.15']:.3f} | "
                   f"{p['power_joint_point']:.3f} | {p['power_joint_ci_lower']:.3f} |")
    rep.append("")
    rep.append("## 4. 家族依赖、缺失与失败\n")
    rep.append("- 23 个分子来自 11 个家族（每家族 1–4）；平均簇大小 2.09；"
               "ICC 0/0.1/0.2/0.3 的 E2 功效见 `wp5_summary.json`。")
    rep.append("- MCAR 5/10/20% 与信息性缺失（剔除低 D_G）的模拟结果见 summary；"
               "信息性缺失会改变 r，不能把缺失当作随机。")
    rep.append("- 样本选择策略必须预先固定：按家族分层可改善覆盖，但不能消除簇相关；"
               "发现集 23 与确认集必须分子级分离。\n")
    rep.append("## 5. 方案与成本\n")
    rep.append("| 方案 | n | state-conformer legs | E1 功效 | E2 功效 | 联合(CI) | 能回答/不能回答 |")
    rep.append("|---|---:|---:|---:|---:|---:|---|")
    for r in plan_rows:
        rep.append(f"| {r['plan']} | {r['n']} | {r['state_conformer_legs']} | "
                   f"{r['power_E1']:.3f} | {r['power_E2']:.3f} | {r['power_joint_ci_lower']:.3f} | "
                   f"{r['answers']} / {r['does_not_answer']} |")
    rep.append("")
    rep.append(f"- 历史主集 12 的实际严格系综状态-构象腿数为 **{hist_legs}**；"
               "成本以 leg 计，**CPU-core-hours 在历史台账中不可得**（docs/44），"
               "必须由 pilot 实测后再外推，不能伪造。")
    rep.append("- 小规模诊断 12 只能做可行性/效应量估计，不能当正式确认；"
               "完整确认建议 ≥77 独立样本（E2），若要用更严格的联合 CI 判据则需更多（见 summary）。")
    rep.append("- 候选池 198 的身份构成与家族分布见 summary："
               f"{summary['candidate_pool_198_identity']}；"
               "确认前需去盐/金属配合物并按家族分层。")
    rep.append("- **关键样本缺口**：候选池 198 来自 W21-227（已去 A23），其中中性 177 个，"
               "但几乎不含 A23 的碳酸酯家族（A23 的碳酸酯已全部在发现集）；"
               "直接用它做确认会混入“跨家族迁移”而非“同族确认”。"
               f"我们从外部 Batt/RX 找到 **{len(ext_carb_rows)}** 个新的中性单分子有机碳酸酯"
               f"（{dict(ext_carb_counts)}）作为未来同族确认的候选；它们目前没有 Li 态 Gibbs，"
               "需新计算。\n")
    rep.append("## 6. 诚实结论\n")
    rep.append("1. 52 个样本只回答“r 是否显著存在”（E1），不回答“r<0.6”或“轨道高估>15%”。")
    rep.append("2. 若以 E2 为目标，需约 77 独立样本；联合判据需要更多，且依赖缺失/家族依赖。")
    rep.append("3. 逐分子比值不稳定；正式分析应使用稳健量并预先冻结。")
    rep.append("4. 本 WP 不启动新计算；不把模拟概率当实验结果；OR-P5 仍 EXPLORATORY。\n")
    (OUT / "wp5_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP5 OK  r={point['pearson']:.3f}  n_E1={n_req_e1:.1f}  n_E2={n_req_e2:.1f}  "
          f"n_joint_point={n_joint_point_80['n'] if n_joint_point_80 else None}  "
          f"n_joint_ci={n_joint_ci_80['n'] if n_joint_ci_80 else None}  cand_classes={dict(cand_cls)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
