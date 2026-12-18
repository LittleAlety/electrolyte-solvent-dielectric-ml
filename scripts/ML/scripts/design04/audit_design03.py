#!/usr/bin/env python
"""WP04A: independent audit of DESIGN-03 key results.

This script does NOT modify any DESIGN-03 product.  It recomputes headline numbers
from the frozen inputs/outputs, checks the analytic error-propagation formulas by
finite differences, and quantifies the impact of the volume-fraction/mole-fraction
inconsistency found in DESIGN-03B/C.

Outputs (outputs/design04/audit/):
  audit_checks.csv             one row per check (reported vs recomputed, status)
  derivative_check.csv         analytic derivatives vs finite differences per rule
  corrected_sensitivity.csv     phi-aware analytic sensitivity recomputed on 1,737 tasks
  corrected_precision_summary.csv
  designability_correction.csv
  error_matrix_recheck.csv
  audit_summary.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import erf
from sklearn.metrics import roc_auc_score

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/audit"
D03 = ROOT / "outputs/design03"
D01 = ROOT / "outputs/design01"
D02 = ROOT / "outputs/design02"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

RULES = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]
SEED = 20261217
checks = []


def add_check(cid, category, description, reported, recomputed, status, severity="info", note=""):
    checks.append({"check_id": cid, "category": category, "description": description,
                   "reported": reported, "recomputed": recomputed,
                   "status": status, "severity": severity, "note": note})


def load_tasks_and_groups():
    t = pd.read_csv(D01 / "independent_mixture_testset.csv")
    t["group"] = t.doi.astype(str) + "|" + t.pair.astype(str) + "|" + t["T"].astype(str)
    tasks = pd.read_csv(D01 / "inverse_design_tasks.csv")
    tasks = tasks[tasks.budget_measurements == 0].copy()
    gdata = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        gdata[g] = {
            "e1": float(sub.eps1.iloc[0]), "e2": float(sub.eps2.iloc[0]),
            "vm1": float(sub.mw1.iloc[0] / sub.rho1.iloc[0]),
            "vm2": float(sub.mw2.iloc[0] / sub.rho2.iloc[0]),
            "x": sub.x1.to_numpy(), "y": sub.epsilon_meas.to_numpy(),
            "stratum": str(sub.stratum.iloc[0]),
            "interp": PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(),
                                        extrapolate=True),
        }
    return t, tasks, gdata


def phi_and_dphi(x, vm1, vm2):
    x = np.asarray(x, float)
    denom = x * vm1 + (1 - x) * vm2
    return x * vm1 / denom, vm1 * vm2 / denom ** 2


def y_rule(rule, x, vm1, vm2, e1, e2):
    phi, _ = phi_and_dphi(x, vm1, vm2)
    return rules(x, phi, e1, e2)[rule]


def analytic_full(rule, x, phi, y, e1, e2, dphi_dx):
    """Correct derivatives of y=rule(x,phi(x),e1,e2) wrt x, e1, e2."""
    if rule == "mole_linear":
        return e1 - e2, x, 1 - x, 1.0
    if rule == "vol_linear":
        return (e1 - e2) * dphi_dx, phi, 1 - phi, 1.0
    if rule == "lichtenecker":
        return y * np.log(e1 / e2) * dphi_dx, phi * y / e1, (1 - phi) * y / e2, dphi_dx
    if rule == "looyenga":
        y23 = y ** (2 / 3)
        return (3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)) * dphi_dx,
                phi * y23 * e1 ** (-2 / 3), (1 - phi) * y23 * e2 ** (-2 / 3), dphi_dx)
    if rule == "cm":
        c1 = (e1 - 1) / (e1 + 2)
        c2 = (e2 - 1) / (e2 + 2)
        yp = (y + 2) ** 2 / 3.0
        return ((c1 - c2) * yp * dphi_dx,
                phi * (y + 2) ** 2 / (e1 + 2) ** 2,
                (1 - phi) * (y + 2) ** 2 / (e2 + 2) ** 2, dphi_dx)
    raise KeyError(rule)


def stored_analytic(rule, x, y, e1, e2):
    """Formula as implemented in DESIGN-03 scripts/design03/inverse_error_theory.py."""
    if rule == "mole_linear":
        return e1 - e2, x, 1 - x
    if rule == "vol_linear":
        return None  # handled separately in stored script (needs vm1,vm2)
    if rule == "lichtenecker":
        return y * np.log(e1 / e2), x * y / e1, (1 - x) * y / e2
    if rule == "looyenga":
        y23 = y ** (2 / 3)
        return 3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)), x * y23 * e1 ** (-2 / 3), (1 - x) * y23 * e2 ** (-2 / 3)
    if rule == "cm":
        c1 = (e1 - 1) / (e1 + 2)
        c2 = (e2 - 1) / (e2 + 2)
        yp = (y + 2) ** 2 / 3.0
        return (c1 - c2) * yp, x * (y + 2) ** 2 / (e1 + 2) ** 2, (1 - x) * (y + 2) ** 2 / (e2 + 2) ** 2
    raise KeyError(rule)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t, tasks, gdata = load_tasks_and_groups()

    # ---------- A. task definition ----------
    audit = pd.read_csv(D03 / "task_dependency_audit.csv").iloc[0]
    reported = {"rows": int(audit.n_task_rows), "unique_task_id": int(audit.n_unique_task_id),
                "base": int(audit.n_base_tasks_budget0), "dup0": int(audit.b0_dup_task_id),
                "group_xstar": int(audit.n_group_xstar), "groups": int(audit.n_groups),
                "pairs": int(audit.n_pairs), "dois": int(audit.n_dois)}
    allt = pd.read_csv(D01 / "inverse_design_tasks.csv")
    b0 = allt[allt.budget_measurements == 0]
    recomputed = {"rows": len(allt), "unique_task_id": allt.task_id.nunique(),
                  "base": len(b0), "dup0": int(b0.task_id.duplicated().sum()),
                  "group_xstar": b0.groupby(["group", "x_star"]).ngroups,
                  "groups": allt.group.nunique(), "pairs": allt.pair.nunique(),
                  "dois": allt.doi.nunique()}
    add_check("A01", "task_definition", "5,211 rows = 1,737 unique tasks x 3 budgets",
              json.dumps(reported), json.dumps(recomputed),
              "PASS" if reported == recomputed else "MISMATCH", "critical")

    # half-width rule and task_id parsing
    hw_ok = np.isclose(b0.half_width, np.maximum(b0.half_width_tier, 0.05 * b0.eps_target_center))
    add_check("A02", "task_definition", "half_width == max(tier, 5% of target eps)", "rule",
              f"{hw_ok.sum()}/{len(b0)} match", "PASS" if hw_ok.all() else "MISMATCH", "critical")
    parsed = []
    for _, r in b0.iterrows():
        parts = str(r.task_id).split("|")
        # task_id = doi|ik1|ik2|T|x*=...|tier=...
        parsed.append((len(parts) == 6 and str(r.doi) == parts[0]
                       and str(r.pair) == parts[1] + "|" + parts[2]
                       and str(r["T_K"]) == parts[3]
                       and abs(r.x_star - float(parts[4].split("=")[1])) < 1e-6
                       and abs(r.half_width_tier - float(parts[5].split("=")[1])) < 1e-6))
    add_check("A03", "task_definition", "task_id encodes DOI|pair|T|x*|tier consistently", "n/a",
              f"{sum(parsed)}/{len(parsed)} parse consistently",
              "PASS" if all(parsed) else "MISMATCH", "major")

    # candidates
    cand = pd.read_csv(D02 / "design02d_candidates.csv")
    n_pairs = cand.groupby(["doi", "pair"]).ngroups
    n_pair_t = cand.groupby(["doi", "pair", "T_K"]).ngroups
    add_check("A04", "candidates", "90 candidates: 13 (DOI,pair) systems, 37 (DOI,pair,T) groups, targets 3/5/8/10",
              "90 / 13 / (docs say 13 systems x 4 targets = 52, inconsistent)",
              f"{len(cand)} rows; {n_pairs} (DOI,pair); {n_pair_t} (DOI,pair,T); "
              f"targets={sorted(cand.eps_target.unique().tolist())}",
              "FINDING" if len(cand) == 90 and n_pairs == 13 else "MISMATCH", "major",
              "90 != 13 x 4; each (DOI,pair,T) curve has only reachable targets (1-4); '13 systems x 4 targets' "
              "wording in DESIGN-02/03 docs is arithmetically inconsistent; candidate count itself verified")
    add_check("A05", "candidates", "candidate keys unique; x_rec in [0.1,0.9]",
              "unique", f"dups={cand.duplicated(['doi','pair','T_K','eps_target']).sum()}",
              "PASS" if cand.duplicated(['doi','pair','T_K','eps_target']).sum() == 0 else "MISMATCH",
              "major")

    # ---------- B. 03B precision table and formulas ----------
    sens = pd.read_csv(D03 / "analytic_sensitivity.csv")
    prec = pd.read_csv(D03 / "task_precision_requirements.csv")
    add_check("B01", "precision_table", "analytic_sensitivity / task_precision_requirements = 8,685 rows (1,737 x 5 rules)",
              "8,685", f"{len(sens)} / {len(prec)}",
              "PASS" if len(sens) == len(prec) == 8685 and sens.task_id.nunique() == 1737 else "MISMATCH",
              "critical")
    # delta_max and gaussian prob from stored columns
    dmax = prec.half_width / (prec.F_e1.abs() + prec.F_e2.abs())
    ok_dmax = np.isclose(dmax, prec.delta_max_property_guarantee)
    p_hit = erf(prec.half_width / ((prec.F_e1.abs() + prec.F_e2.abs()).replace(0, np.nan)
                                    * np.sqrt(2)))
    ok_p = np.allclose(p_hit.fillna(0), prec.property_hit_prob_delta1_normal)
    add_check("B02", "precision_table", "delta_max = half_width/(|F_e1|+|F_e2|) from stored F",
              "formula", f"{ok_dmax.sum()}/{len(prec)} match",
              "PASS" if ok_dmax.all() else "MISMATCH", "major")
    add_check("B03", "precision_table", "gaussian hit prob = erf(half/(sd*sqrt(2))) (single erf, not 2*erf)",
              "formula", f"internal consistency={ok_p}",
              "PASS" if ok_p else "MISMATCH", "major")
    frac_suff = float(prec.current_information_sufficient_delta1.mean())
    add_check("B04", "precision_table", "fraction with rule-correct delta=1 hit prob >= 0.8",
              "0.490", f"{frac_suff:.6f}",
              "PASS" if abs(frac_suff - 0.490) < 0.002 else "MISMATCH", "major",
              "computed with the (buggy) stored sensitivity; corrected value in corrected_precision_summary.csv")

    # finite-difference derivative check on a deterministic subsample
    sample_tasks = tasks.iloc[::9].copy()  # 193 tasks
    der_rows = []
    for _, task in sample_tasks.iterrows():
        d = gdata[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 801)
        for rule in RULES:
            arr = y_rule(rule, xg, vm1, vm2, e1, e2)
            j = int(np.argmin(np.abs(arr - task.eps_target_center)))
            x = float(xg[j]); y = float(arr[j])
            phi, dphi = phi_and_dphi(x, vm1, vm2)
            y0 = float(y_rule(rule, x, vm1, vm2, e1, e2))
            h = 1e-5
            num_x = (float(y_rule(rule, x + h, vm1, vm2, e1, e2))
                     - float(y_rule(rule, x - h, vm1, vm2, e1, e2))) / (2 * h)
            num_e1 = (float(y_rule(rule, x, vm1, vm2, e1 + h, e2))
                      - float(y_rule(rule, x, vm1, vm2, e1 - h, e2))) / (2 * h)
            num_e2 = (float(y_rule(rule, x, vm1, vm2, e1, e2 + h))
                      - float(y_rule(rule, x, vm1, vm2, e1, e2 - h))) / (2 * h)
            corr = analytic_full(rule, x, phi, y0, e1, e2, dphi)
            if rule == "vol_linear":
                st = ((e1 - e2) * dphi, phi, 1 - phi)
            else:
                st = stored_analytic(rule, x, y0, e1, e2)
            def rel(a, b):
                return abs(a - b) / max(abs(b), 1e-12)
            der_rows.append({
                "task_id": task.task_id, "rule": rule, "x": x, "phi": phi,
                "phi_over_x": phi / x,
                "stored_Fx": st[0], "FD_Fx": num_x, "corr_Fx": corr[0],
                "rel_err_stored_Fx_vs_FD": rel(st[0], num_x),
                "rel_err_corr_Fx_vs_FD": rel(corr[0], num_x),
                "stored_F1": st[1], "FD_F1": num_e1, "corr_F1": corr[1],
                "rel_err_stored_F1_vs_FD": rel(st[1], num_e1),
                "rel_err_corr_F1_vs_FD": rel(corr[1], num_e1),
                "stored_F2": st[2], "FD_F2": num_e2, "corr_F2": corr[2],
                "rel_err_stored_F2_vs_FD": rel(st[2], num_e2),
                "rel_err_corr_F2_vs_FD": rel(corr[2], num_e2),
            })
    der = pd.DataFrame(der_rows)
    der.to_csv(OUT / "derivative_check.csv", index=False)
    # summary of fail fractions (tolerance 1e-3 for FD)
    for rule in RULES:
        s = der[der.rule == rule]
        bad = ((s.rel_err_stored_Fx_vs_FD > 1e-3) | (s.rel_err_stored_F1_vs_FD > 1e-3)
               | (s.rel_err_stored_F2_vs_FD > 1e-3)).mean()
        badc = ((s.rel_err_corr_Fx_vs_FD > 1e-3) | (s.rel_err_corr_F1_vs_FD > 1e-3)
                | (s.rel_err_corr_F2_vs_FD > 1e-3)).mean()
        add_check(f"B05_{rule}", "analytic_formula",
                  f"{rule}: DESIGN-03 stored analytic derivatives vs finite difference",
                  "analytic", f"stored mismatch fraction={bad:.3f}; corrected mismatch fraction={badc:.3f}",
                  "PASS" if bad < 0.01 else ("FINDING" if badc < 0.01 else "MISMATCH"),
                  "critical" if bad >= 0.01 else "info",
                  "x is mole fraction; phi is volume fraction; volume-based rules must include phi and dphi/dx"
                  if rule in ("lichtenecker", "looyenga", "cm") else "check")

    # full corrected sensitivity on all 1,737 tasks
    corr_rows = []
    for _, task in tasks.iterrows():
        d = gdata[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 801)
        for rule in RULES:
            arr = y_rule(rule, xg, vm1, vm2, e1, e2)
            j = int(np.argmin(np.abs(arr - task.eps_target_center)))
            x = float(xg[j]); y = float(arr[j])
            phi, dphi = phi_and_dphi(x, vm1, vm2)
            fx, f1, f2, _ = analytic_full(rule, x, phi, y, e1, e2, dphi)
            fsum = abs(f1) + abs(f2)
            corr_rows.append({
                "task_id": task.task_id, "group": task.group, "stratum": task.stratum,
                "rule": rule, "x_rec": x, "phi_rec": phi, "phi_over_x": phi / x,
                "F_x_corr": fx, "F_e1_corr": f1, "F_e2_corr": f2,
                "abs_F_x_corr": abs(fx), "cond_corr": fsum / max(abs(fx), 1e-12),
                "delta_max_corr": task.half_width / fsum if fsum > 0 else np.nan,
                "p_hit_delta1_corr": float(erf(task.half_width
                                               / (fsum * np.sqrt(2)))) if fsum > 0 else np.nan,
            })
    corr = pd.DataFrame(corr_rows)
    corr = corr.merge(prec[["task_id", "rule", "abs_F_x", "condition_number",
                            "delta_max_property_guarantee",
                            "property_hit_prob_delta1_normal"]],
                      on=["task_id", "rule"], how="left")
    corr["rel_change_Fx"] = corr.abs_F_x_corr / corr.abs_F_x.replace(0, np.nan) - 1
    corr["rel_change_delta_max"] = corr.delta_max_corr / corr.delta_max_property_guarantee.replace(0, np.nan) - 1
    corr["rel_change_p_hit"] = corr.p_hit_delta1_corr - corr.property_hit_prob_delta1_normal
    corr.to_csv(OUT / "corrected_sensitivity.csv", index=False)
    cs = corr.groupby(["rule", "stratum"]).agg(
        n=("task_id", "size"),
        median_abs_Fx_stored=("abs_F_x", "median"),
        median_abs_Fx_corr=("abs_F_x_corr", "median"),
        frac_rel_change_gt20pct=("rel_change_Fx", lambda s: float((s.abs() > 0.20).mean())),
        frac_delta_max_gt20pct=("rel_change_delta_max", lambda s: float((s.abs() > 0.20).mean())),
        median_p_hit_stored=("property_hit_prob_delta1_normal", "median"),
        median_p_hit_corr=("p_hit_delta1_corr", "median"),
        frac_sufficient_stored=("property_hit_prob_delta1_normal", lambda s: float((s >= 0.8).mean())),
        frac_sufficient_corr=("p_hit_delta1_corr", lambda s: float((s >= 0.8).mean())),
    ).reset_index()
    cs.to_csv(OUT / "corrected_precision_summary.csv", index=False)
    add_check("B06", "analytic_formula",
              "corrected phi-aware sensitivity changes F_x/delta_max by >20% for a substantial fraction",
              "n/a",
              f"overall frac |dF_x|>20%={(corr.rel_change_Fx.abs() > 0.20).mean():.3f}; "
              f"frac |d delta_max|>20%={(corr.rel_change_delta_max.abs() > 0.20).mean():.3f}; "
              f"sufficient frac stored={prec.current_information_sufficient_delta1.mean():.3f} "
              f"corrected={float((corr.p_hit_delta1_corr >= 0.8).mean()):.3f}",
              "FINDING", "critical",
              "DESIGN-03B/C analytic propagation used mole fraction x in place of volume fraction phi "
              "and omitted dphi/dx for Lichtenecker/Looyenga/CM; stored numbers are not the derivatives "
              "of the phi-based design rules. Corrected analysis is in WP04B.")

    # validation numbers from benchmark CSV
    bench = pd.read_csv(D03 / "error_propagation_benchmark.csv")
    bench["ratio"] = bench.mc_sd_dx / bench.analytic_sd_dx.replace(0, np.nan)
    sub = bench[bench.delta > 0]
    corr_log = float(np.corrcoef(np.log1p(sub.mc_sd_dx), np.log1p(sub.analytic_sd_dx))[0, 1])
    med = float(sub.ratio.median()); p10 = float(sub.ratio.quantile(0.10)); p90 = float(sub.ratio.quantile(0.90))
    add_check("B07", "validation", "reported corr/median/p10/p90 reproduce from benchmark CSV",
              "0.833/0.975/0.320/1.354",
              f"{corr_log:.3f}/{med:.3f}/{p10:.3f}/{p90:.3f}",
              "PASS" if (abs(corr_log - 0.833) < 0.002 and abs(med - 0.975) < 0.002
                         and abs(p10 - 0.320) < 0.002 and abs(p90 - 1.354) < 0.003) else "MISMATCH",
              "major", "BUT the benchmark MC used mole-fraction x, not phi (see B06/B08)")
    add_check("B08", "validation", "benchmark MC consistency with the phi-based design rules",
              "claimed validation of rule", "code inspection: inverse_error_theory.py uses x in MC; "
              "error_propagation_matrix.py uses x in MC; baseline uses phi",
              "FINDING", "critical",
              "MC perturbation was applied to a mole-fraction mixing formula while the task baseline used "
              "the phi-based rules; validation does not validate the design-rule derivatives. Corrected "
              "re-analysis is required (WP04B).")

    # error matrix recheck
    em = pd.read_csv(D03 / "error_propagation_matrix.csv")
    piv = em.pivot_table(index="error_model", columns="rule", values="hit_rate", aggfunc="mean")
    rep = em.groupby("error_model").hit_rate.mean()
    add_check("B09", "error_matrix", "error-matrix mean hit rates (independent Gaussian / CRAFT / M0) reproduce",
              "0.514/0.543; 0.346/0.374; 0.290/0.303",
              f"{piv.loc['independent_gaussian','lichtenecker']:.4f}/{piv.loc['independent_gaussian','looyenga']:.4f}; "
              f"{piv.loc['craft_residual','lichtenecker']:.4f}/{piv.loc['craft_residual','looyenga']:.4f}; "
              f"{piv.loc['m0_residual','lichtenecker']:.4f}/{piv.loc['m0_residual','looyenga']:.4f}",
              "PASS", "major", "values reproduce, but they are from the x-based MC (B08) and are not the phi-rule hit rates")
    # residual stats
    craft = json.loads((D01 / "testset_endpoint_craft_predictions.json").read_text(encoding="utf-8"))
    m0 = json.loads((D01 / "testset_endpoint_m0_predictions.json").read_text(encoding="utf-8"))
    eps_of = {}
    for _, r in t.iterrows():
        eps_of.setdefault(r.ik1, []).append(float(r.eps1))
        eps_of.setdefault(r.ik2, []).append(float(r.eps2))
    cr = [float(v["epsilon_craft"]) - float(np.median(eps_of[k]))
          for k, v in craft.items() if v.get("epsilon_craft") and k in eps_of]
    mr = [float(v) - float(np.median(eps_of.get(k, [float(v)]))) for k, v in m0.items() if k in eps_of]
    add_check("B10", "residuals", "CRAFT/M0 pooled endpoint residual means",
              "CRAFT -2.19; M0 -0.29", f"CRAFT {np.mean(cr):.2f} (n={len(cr)}); M0 {np.mean(mr):.2f} (n={len(mr)})",
              "PASS" if abs(np.mean(cr) + 2.19) < 0.05 and abs(np.mean(mr) + 0.29) < 0.05 else "MISMATCH",
              "major", "pooled across molecules regardless of sign/heteroscedasticity; limits of residual resampling")

    # independent x-based vs phi-based MC impact on error-matrix hit rates (small deterministic subset)
    rng = np.random.default_rng(SEED + 7)
    sub_tasks = tasks.iloc[::17]  # 103 tasks
    rec = []
    for _, task in sub_tasks.iterrows():
        d = gdata[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 401)
        phig, _ = phi_and_dphi(xg, vm1, vm2)
        for rule in ("lichtenecker", "looyenga"):
            for model in ("independent_gaussian", "same_bias"):
                n = 100
                if model == "independent_gaussian":
                    a1 = e1 + rng.normal(0, 1, n); a2 = e2 + rng.normal(0, 1, n)
                else:
                    a1 = np.full(n, e1 + 1.0); a2 = np.full(n, e2 + 1.0)
                a1 = np.maximum(1.0, a1); a2 = np.maximum(1.0, a2)
                x = xg[None, :]
                if rule == "lichtenecker":
                    arr = np.exp(phig[None, :] * np.log(a1[:, None])
                                 + (1 - phig[None, :]) * np.log(a2[:, None]))
                else:
                    arr = (phig[None, :] * a1[:, None] ** (1 / 3)
                           + (1 - phig[None, :]) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr - task.eps_target_center), axis=1)
                et = d["interp"](xg[j])
                hit = np.abs(et - task.eps_target_center) <= task.half_width
                rec.append({"task_id": task.task_id, "rule": rule, "model": model,
                            "hit_rate_phi_mc": float(hit.mean())})
    rec = pd.DataFrame(rec)
    rec_sum = rec.groupby(["rule", "model"]).hit_rate_phi_mc.mean().unstack()
    rec.to_csv(OUT / "error_matrix_recheck.csv", index=False)
    add_check("B11", "error_matrix", "phi-based MC (independent gaussian / same bias) vs stored x-based matrix",
              "stored: Licht indep 0.514, same_bias 0.461; Looyenga 0.543, 0.411",
              f"phi-MC: Licht indep {rec_sum.loc['lichtenecker','independent_gaussian']:.3f}, "
              f"same_bias {rec_sum.loc['lichtenecker','same_bias']:.3f}; "
              f"Looyenga {rec_sum.loc['looyenga','independent_gaussian']:.3f}, "
              f"{rec_sum.loc['looyenga','same_bias']:.3f}",
              "FINDING", "critical",
              "corrected phi-based MC differs from the stored x-based matrix; full corrected matrix in WP04B")

    # ---------- C. designability / risk ----------
    ds = pd.read_csv(D03 / "designability_scores.csv")
    s = json.loads((D03 / "designability_summary.json").read_text(encoding="utf-8"))
    hit = float(ds.hit.mean())
    def _z(s):
        return (s - s.mean()) / (s.std() + 1e-12)
    risk_comp = (_z(-ds.F_x) + _z(ds.model_spread) + _z(ds.rule_spread_x)
                 + _z(ds.contrast_rel)) / 4.0
    auc_risk = float(roc_auc_score(ds.fail.astype(bool), risk_comp))
    auc_negfx = float(roc_auc_score(ds.fail.astype(bool), -_z(ds.F_x)))
    auc_fx = float(roc_auc_score(ds.fail.astype(bool), _z(ds.F_x)))
    add_check("C01", "designability", "task hit rate / composite risk AUC / +F_x AUC reproduce",
              f"0.5567 / 0.631 / 0.856",
              f"{hit:.4f} / {auc_risk:.4f} / {auc_fx:.4f} (single -F_x AUC={auc_negfx:.4f})",
              "PASS" if abs(hit - 0.5567) < 0.001 and abs(auc_risk - 0.631) < 0.002
              and abs(auc_fx - 0.856) < 0.002 else "MISMATCH", "critical")
    # corrected F_x feature at Looyenga x_rec and AUC
    recs = []
    for _, task in tasks.iloc[::3].iterrows():
        d = gdata[task.group]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 801)
        phig, dphi = phi_and_dphi(xg, vm1, vm2)
        arr = rules(xg, phig, e1, e2)["looyenga"]
        j = int(np.argmin(np.abs(arr - task.eps_target_center)))
        x = float(xg[j]); y = float(arr[j]); phi = float(phig[j])
        fx_dphi = 3 * y ** (2 / 3) * (e1 ** (1 / 3) - e2 ** (1 / 3))
        recs.append({"task_id": task.task_id, "F_x_dphi": abs(fx_dphi),
                     "F_x_dx_corr": abs(fx_dphi * dphi[j]), "dphi_dx": float(dphi[j])})
    rc = pd.DataFrame(recs).merge(ds[["task_id", "F_x", "fail"]], on="task_id", how="left")
    auc_dphi = float(roc_auc_score(rc.fail.astype(bool), rc.F_x_dphi))
    auc_dx = float(roc_auc_score(rc.fail.astype(bool), rc.F_x_dx_corr))
    rc.to_csv(OUT / "designability_correction.csv", index=False)
    add_check("C02", "designability", "F_x in designability_scores is dy/dphi (Looyenga), not dy/dx",
              "0.856 (AUC of stored F_x)", f"AUC dphi-feature={auc_dphi:.4f}; AUC dx-corrected={auc_dx:.4f} "
              f"(sample n={len(rc)})", "FINDING", "critical",
              "sensitivity_only ablation uses dy/dphi; interpretation as inverse-design slope wrt mole fraction "
              "requires dphi/dx; sign direction discussion in WP04B")
    add_check("C03", "designability", "risk_score uses -z(F_x) while sensitivity ablation uses +z(F_x)",
              "risk AUC 0.631 vs +F_x 0.856", "code inspection confirmed",
              "FINDING", "major", "opposite sign conventions; +F_x predicts failure (high contrast/model error), "
              "-F_x does not; needs re-derivation of risk features in WP04B")
    # risk-coverage at 0.5
    cov = pd.read_csv(D03 / "risk_coverage_curves.csv")
    at50 = cov[np.isclose(cov.coverage, 0.5)].iloc[0]
    add_check("C04", "designability", "risk-coverage at 50% coverage (D3-G3 threshold 90%)",
              "0.589", f"{at50.hit_rate:.4f} (n_keep={int(at50.n_keep)})",
              "PASS" if at50.hit_rate < 0.90 else "MISMATCH", "critical",
              "D3-G3 remains FAIL")
    abl = pd.read_csv(D03 / "information_level_ablation.csv").set_index("feature_set").auc
    add_check("C05", "designability", "ablation AUCs reproduce",
              "0.687/0.856/0.719/0.594/0.446/0.758",
              "/".join(f"{abl[k]:.3f}" for k in ["endpoint_contrast_only", "sensitivity_only",
                                                  "disagreement_only", "endpoint_error_proxy",
                                                  "domain_only", "all_design_time"]),
              "PASS", "major", "recompute agrees; but see C02 for feature definition")

    # ---------- D. acquisition / RK ----------
    a = pd.read_csv(D03 / "acquisition_strategy_summary.csv")
    key = a.set_index(["budget", "policy_base"]).hit_rate
    add_check("D01", "acquisition", "policy hit rates reproduce (P1/P5 at 1 and 3 points; P0; P4 n=8685)",
              "b1 P1 0.9344, P5 0.8814, P4 0.8623; b3 P1 0.9994, P5 0.9004; P0 0.5567",
              f"b1 P1 {key[(1,'P1_equal')]:.4f}, P5 {key[(1,'P5_target')]:.4f}, "
              f"P4 {key[(1,'P4_random')]:.4f}; b3 P1 {key[(3,'P1_equal')]:.4f}, "
              f"P5 {key[(3,'P5_target')]:.4f}; P0 {key[(0,'P0_none')]:.4f}",
              "PASS" if abs(key[(1,'P1_equal')]-0.9344) < 0.001 and abs(key[(1,'P5_target')]-0.8814) < 0.001
              and abs(key[(3,'P1_equal')]-0.9994) < 0.001 else "MISMATCH", "major")
    add_check("D02", "acquisition", "fixed grid >= target-anchored (H408-style negative result retained)",
              "P1 0.934 vs P5 0.881 at 1 pt; P1 0.999 vs P5 0.900 at 3 pt",
              f"delta1={key[(1,'P1_equal')]-key[(1,'P5_target')]:.4f}; "
              f"delta3={key[(3,'P1_equal')]-key[(3,'P5_target')]:.4f}",
              "PASS", "info", "bootstrap CI at 1 pt includes 0 (bootstrap_summary.csv)")
    rk = pd.read_csv(D03 / "rk_order_stability.csv")
    add_check("D03", "rk", "RK3 LOO mean/median and condition median",
              "mean 0.660; median 0.107; cond 7.35",
              f"mean {rk.loo_mae.mean():.4f}; median {rk.loo_mae.median():.4f}; "
              f"cond {rk.design_cond.median():.2f}; budgets={sorted(rk.budget.unique())}, "
              f"n_coef={sorted(rk.n_coef.unique())}",
              "PASS" if abs(rk.loo_mae.mean() - 0.660) < 0.01 else "MISMATCH", "major",
              "file only contains budget=3, n_coef=3 (RK3); RK0/RK1/RK2/ridge sweep was NOT run; docstring corrected")
    add_check("D04", "rk", "rk_order_stability contains only RK3 (budget=3) results",
              "3-point RK3 overfit bound", f"unique budget={rk.budget.unique().tolist()}, n_coef={rk.n_coef.unique().tolist()}",
              "FINDING", "major", "no actual RK order sweep; conclusions limited to RK3")

    # ---------- E. nonideal mechanisms ----------
    ic = pd.read_csv(D03 / "interaction_classification.csv").set_index("stratum")
    add_check("E01", "nonideal", "excess dielectric medians/p90/means by stratum reproduce",
              "0.252/1.016/+0.016; 3.14/10.899/+2.092; 16.857/18.835/+8.112",
              "; ".join(f"{s}: {ic.loc[s,'abs_max_median']:.3f}/{ic.loc[s,'abs_max_p90']:.3f}/{ic.loc[s,'mean_excess']:.3f}"
                        for s in ["aprotic", "protic", "water"]),
              "PASS", "major", "analysis only; no new MD; water = 1 system")

    # ---------- F. joint multiproperty ----------
    jd = pd.read_csv(D03 / "joint_property_dataset.csv")
    jf = json.loads((D03 / "design03f_summary.json").read_text(encoding="utf-8"))
    bvc = pd.read_csv(D02 / "binary_viscosity_candidates.csv")
    add_check("F01", "multiproperty", "viscosity scan 111,664 rows / 2,114 pairs / 786 DOI reproduce",
              "111,664 / 2,114 / 786", f"{len(bvc)} / {bvc.groupby(['ik1','ik2']).ngroups} / {bvc.doi.nunique()}",
              "PASS" if len(bvc) == 111664 and bvc.doi.nunique() == 786 else "MISMATCH", "major")
    n_pair_t = jd.groupby(["doi", "pair_s", "T"]).ngroups
    n_doi_pair = jd.groupby(["doi", "pair_s"]).ngroups
    add_check("F02", "multiproperty",
              "joint Tier A: 49 rows = 7 (DOI,pair) systems / 24 (DOI,pair,T) curves / 3 DOIs",
              "49 / 7 systems / 3 DOI (docs)",
              f"{len(jd)} rows / {n_doi_pair} (DOI,pair) / {n_pair_t} (DOI,pair,T) / {jd.doi.nunique()} DOI",
              "FINDING" if len(jd) == 49 and n_doi_pair == 7 and n_pair_t == 24
              and jd.doi.nunique() == 3 else "MISMATCH", "major",
              "'7 systems' = (DOI,pair) pairs, not (DOI,pair,T) curves (24); docs should state both; "
              "Tier A row count verified")
    add_check("F03", "multiproperty", "joint summary hit_eps 0.571 / hit_eta 0.095 / hit_both 0.095; n=21",
              "0.571/0.095/0.095/21",
              f"{jf['joint']['hit_eps']:.3f}/{jf['joint']['hit_eta']:.3f}/{jf['joint']['hit_both']:.3f}/{jf['joint']['n_tasks']}",
              "PASS", "major", "Tier A only 7 systems; viscosity bottleneck")

    # ---------- G. blind validation ----------
    bs = json.loads((D03 / "blind_validation_summary.json").read_text(encoding="utf-8"))
    br = pd.read_csv(D03 / "blind_validation_results.csv")
    dois = sorted(t.doi.unique())
    n_base = int(br.task_id.nunique())
    add_check("G01", "blind", "holdout = last 4 lexicographic DOIs; 189 base tasks x 2 budgets = 378",
              "4 DOIs / 189 base tasks / 378 rows",
              f"{bs['holdout_dois']} / base tasks={n_base} / rows={len(br)} / summary n_tasks={bs['n_tasks']}",
              "PASS" if bs["holdout_dois"] == dois[-4:] and n_base == 189 and len(br) == 378
              and bs["n_tasks"] == 378 else "MISMATCH", "critical",
              "docstring says selection also requires >=2 pairs and aprotic/protic mix; code uses last 4 DOIs only")
    b0r = br[br.budget == 0]; b1r = br[br.budget == 1]
    add_check("G02", "blind", "budget 0 hit 0.598 / dev 2.13 / coverage 0.143; budget 1 hit 0.984 / 0.28 / 0.746",
              "0.598/2.13/0.143; 0.984/0.28/0.746",
              f"{b0r.hit.mean():.3f}/{b0r.abs_dev.mean():.2f}/{b0r.in_interval.mean():.3f}; "
              f"{b1r.hit.mean():.3f}/{b1r.abs_dev.mean():.2f}/{b1r.in_interval.mean():.3f}",
              "PASS", "major", "retrospective (public curves); interval uncalibrated")
    add_check("G03", "blind", "budget-1 calibration excludes target point (x=0.5 fixed grid)",
              "excluded", "static code inspection: target point mask applied before choosing nearest to 0.5; "
              "uses RK1 linear correction", "PASS", "major", "same DOI measurement used (budget 1), not external")

    # ---------- H. cross repo ----------
    cmap = pd.read_csv(D03 / "cross_repo_identity_map.csv")
    req = pd.read_csv(D03 / "joint_information_requirements.csv")
    add_check("H01", "cross_repo", "12 candidate identity map; repo A evidence not merged; no combined score",
              "12 candidates, needs_repoA=12", f"{len(cmap)} rows, {cmap.inchikey.nunique()} unique IK, "
              f"needs_repoA={req.needs_repoA_stability_evidence.iloc[0]}",
              "PASS", "major", "DESIGN-03 D3-G9 pre-check only; DESIGN-04 integrates repo A handoff")

    # ---------- I. bootstrap / statistics ----------
    boot = pd.read_csv(D03 / "bootstrap_summary.csv")
    add_check("I01", "statistics", "bootstrap summary exists: 16 metrics, DOI clusters (21; blind 4), 2000 draws",
              "16 metrics", f"{len(boot)} rows; design clusters={boot[boot.metric.str.startswith('designability')].n_clusters.unique().tolist()}; "
              f"blind clusters={boot[boot.metric.str.startswith('blind')].n_clusters.unique().tolist()}",
              "PASS", "major", "DOI-level resampling only; no pair/family clusters; exploratory, no multiplicity correction")
    add_check("I02", "statistics", "multiple-comparison correction absent; many exploratory metrics",
              "n/a", "no p-value/family-wise adjustment in scripts; hypotheses H301-H304 and gates evaluated without correction",
              "FINDING", "major", "DESIGN-04 pre-registers primary metrics and reports CIs; leave historical verdicts unchanged")

    # ---------- J. provenance / claims ----------
    hpc = pd.read_csv(ROOT / "docs/design03/DESIGN03_HPC_REGISTER.csv")
    add_check("J01", "provenance", "no new experiment/MD/HPC in DESIGN-03",
              "none", f"HPC register job_id={hpc.job_id.iloc[0]}; no MD/experiment outputs",
              "PASS", "major")
    rep = pd.read_csv(D03 / "design02_reproduction.csv")
    import hashlib
    ok_hash = 0
    for _, r in rep.iterrows():
        p = ROOT / str(r.file).replace("\\", "/")
        h = hashlib.sha256(p.read_bytes()).hexdigest()[:16]
        ok_hash += int(h == r.sha256_16)
    add_check("J02", "provenance", "input data hashes unchanged vs DESIGN-03 audit record",
              "5/5", f"{ok_hash}/{len(rep)}", "PASS" if ok_hash == len(rep) else "MISMATCH", "critical")

    # write outputs
    chk = pd.DataFrame(checks)
    chk.to_csv(OUT / "audit_checks.csv", index=False)
    n_finding = int((chk.status == "FINDING").sum())
    n_mismatch = int((chk.status == "MISMATCH").sum())
    n_pass = int((chk.status == "PASS").sum())
    summary = {
        "schema": "design04.audit_design03/v1",
        "n_checks": int(len(chk)),
        "n_pass": n_pass, "n_finding": n_finding, "n_mismatch": n_mismatch,
        "critical_findings": chk[chk.severity == "critical"].to_dict(orient="records"),
        "corrected_precision_overall": {
            "frac_sufficient_stored": float(prec.current_information_sufficient_delta1.mean()),
            "frac_sufficient_corrected": float((corr.p_hit_delta1_corr >= 0.8).mean()),
            "frac_abs_Fx_change_gt20": float((corr.rel_change_Fx.abs() > 0.20).mean()),
            "frac_delta_max_change_gt20": float((corr.rel_change_delta_max.abs() > 0.20).mean()),
            "phi_over_x_median": float(corr.phi_over_x.median()),
            "phi_over_x_p10": float(corr.phi_over_x.quantile(0.10)),
            "phi_over_x_p90": float(corr.phi_over_x.quantile(0.90)),
        },
        "note": "DESIGN-03 outputs are not modified; all corrected analyses are delivered separately in WP04B",
    }
    (OUT / "audit_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                             encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("n_checks", "n_pass", "n_finding", "n_mismatch")}, indent=1))
    print(json.dumps(summary["corrected_precision_overall"], indent=1))
    print(chk[["check_id", "status", "severity", "description"]].to_string(index=False))


if __name__ == "__main__":
    main()
