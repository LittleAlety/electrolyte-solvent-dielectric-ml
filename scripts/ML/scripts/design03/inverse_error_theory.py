#!/usr/bin/env python
"""DESIGN-03B: inverse-design error propagation theory.

For a binary mixing rule y = F(x, p1, p2):
  inverse:  F(x*, p1, p2) = y*
  first order:  dx = -(F_p1 dp1 + F_p2 dp2) / F_x
  Var(dx) = (F_p1^2 s1^2 + F_p2^2 s2^2 + 2 F_p1 F_p2 cov) / F_x^2

Two design reliabilities:
  R1 composition recovery : |x_rec - x_feasible|
  R2 property target      : |F(x_rec) - y*| <= half   (first order: ~ |F_p1 dp1 + F_p2 dp2|)

This script computes analytic sensitivities for 5 mixing rules on the frozen 1,737
tasks, and validates against Monte-Carlo on the independent test set.

Outputs (outputs/design03/):
  analytic_sensitivity.csv
  error_propagation_benchmark.csv
  task_precision_requirements.csv
  inverse_conditioning_map.csv
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import erf

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

RULES = ["mole_linear", "vol_linear", "lichtenecker", "looyenga", "cm"]
DELTAS = [0.25, 0.5, 1.0, 2.0]


def stable_seed(*parts):
    """Deterministic integer seed (Python's built-in hash() is randomized per process)."""
    h = hashlib.sha256("|".join(map(str, parts)).encode("utf-8")).hexdigest()
    return int(h[:8], 16)


def analytic(y, x, e1, e2, vm1, vm2, rule):
    """return (F_x, F_e1, F_e2) at (x, y=F(x,e1,e2))"""
    if rule == "mole_linear":
        return (e1 - e2), x, (1 - x)
    if rule == "vol_linear":
        denom = x * vm1 + (1 - x) * vm2
        dphi = vm1 * vm2 / denom ** 2
        return (e1 - e2) * dphi, x * vm1 / denom, (1 - x) * vm2 / denom
    if rule == "lichtenecker":
        return y * np.log(e1 / e2), x * y / e1, (1 - x) * y / e2
    if rule == "looyenga":
        y23 = y ** (2 / 3)
        return 3 * y23 * (e1 ** (1 / 3) - e2 ** (1 / 3)), x * y23 * e1 ** (-2 / 3), (1 - x) * y23 * e2 ** (-2 / 3)
    if rule == "cm":
        # (y-1)/(y+2) = x*(e1-1)/(e1+2) + (1-x)*(e2-1)/(e2+2)
        c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
        yp = (y + 2) ** 2 / 3.0
        return (c1 - c2) * yp, x * (y + 2) ** 2 / (e1 + 2) ** 2, (1 - x) * (y + 2) ** 2 / (e2 + 2) ** 2
    raise KeyError(rule)


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    tasks = pd.read_csv(IN01 / "inverse_design_tasks.csv")
    tasks = tasks[tasks.budget_measurements == 0].copy()  # 1737 base tasks

    # group data
    gdata = {}
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        gdata[g] = {
            "e1": float(sub.eps1.iloc[0]), "e2": float(sub.eps2.iloc[0]),
            "vm1": float(sub.mw1.iloc[0] / sub.rho1.iloc[0]),
            "vm2": float(sub.mw2.iloc[0] / sub.rho2.iloc[0]),
            "x": sub.x1.to_numpy(), "y": sub.epsilon_meas.to_numpy(),
            "interp": PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True),
            "stratum": sub.stratum.iloc[0],
        }

    sens_rows = []
    for _, task in tasks.iterrows():
        g = task.group
        d = gdata[g]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        rr = rules(xg, phig, e1, e2)
        for rule in RULES:
            arr = rr[rule]
            j = int(np.argmin(np.abs(arr - task.eps_target_center)))
            xrec = float(xg[j]); y = float(arr[j])
            fx, f1, f2 = analytic(y, xrec, e1, e2, vm1, vm2, rule)
            sens_rows.append({
                "task_id": task.task_id, "group": g, "stratum": task.stratum,
                "rule": rule, "x_star": float(task.x_star),
                "eps_target": float(task.eps_target_center),
                "x_rec": xrec, "y_pred": y,
                "F_x": float(fx), "F_e1": float(f1), "F_e2": float(f2),
                "abs_F_x": abs(float(fx)),
                "contrast_abs": abs(e1 - e2), "contrast_rel": abs(np.log(e1 / e2)),
                "endpoint_uncertainty_ratio": float(abs(f1) + abs(f2)),
                "condition_number": float((abs(f1) + abs(f2)) / max(abs(fx), 1e-12)),
            })
    sens = pd.DataFrame(sens_rows)
    sens.to_csv(OUT / "analytic_sensitivity.csv", index=False)

    # ---- task-level precision requirements (first-order, normal approximation) ----
    req = sens.merge(tasks[["task_id", "half_width"]], on="task_id", how="left")
    fsum = req["F_e1"].abs() + req["F_e2"].abs()
    req["property_sd_dy_per_unit_endpoint_error"] = fsum
    # largest endpoint error (Gaussian sigma, independent endpoints) such that the
    # first-order property shift at the recommended x stays inside the task half-width
    req["delta_max_property_guarantee"] = np.where(fsum > 0,
                                                   req["half_width"] / fsum.replace(0, np.nan),
                                                   np.nan)
    req["delta_max_property_80pct"] = req["delta_max_property_guarantee"] / 1.2815515655446004
    req["composition_sd_dx_per_unit_endpoint_error"] = (
        np.sqrt(req["F_e1"] ** 2 + req["F_e2"] ** 2) / req["abs_F_x"].replace(0, np.nan))
    req["composition_sd_dx_at_delta1"] = req["composition_sd_dx_per_unit_endpoint_error"]
    req["composition_95ci_half_width_at_delta1"] = 1.959963984540054 * req["composition_sd_dx_at_delta1"]
    req["property_sd_dy_at_delta1"] = fsum
    from scipy.special import erf as _erf
    _z = req["half_width"] / req["property_sd_dy_at_delta1"].replace(0, np.nan) / np.sqrt(2)
    req["property_hit_prob_delta1_normal"] = _erf(_z)
    req["property_hit_prob_delta1_normal"] = req["property_hit_prob_delta1_normal"].fillna(0.0)
    # rule disagreement: spread of the recommended composition across the 5 rules
    rule_spread = sens.groupby("task_id")["x_rec"].agg(lambda s: float(s.max() - s.min()))
    req = req.merge(rule_spread.rename("rule_spread_x").reset_index(), on="task_id", how="left")
    req["dominant_error_source"] = np.where(
        req["composition_sd_dx_at_delta1"] > req["rule_spread_x"],
        "endpoint", "mixing_rule")
    req["current_information_sufficient_delta1"] = req["property_hit_prob_delta1_normal"] >= 0.8
    precision_cols = [
        "task_id", "group", "stratum", "rule", "half_width", "eps_target", "x_star", "x_rec",
        "y_pred", "F_x", "F_e1", "F_e2", "abs_F_x", "condition_number",
        "property_sd_dy_per_unit_endpoint_error", "delta_max_property_guarantee",
        "delta_max_property_80pct", "composition_sd_dx_per_unit_endpoint_error",
        "composition_sd_dx_at_delta1", "composition_95ci_half_width_at_delta1",
        "property_sd_dy_at_delta1", "property_hit_prob_delta1_normal", "rule_spread_x",
        "dominant_error_source", "current_information_sufficient_delta1",
    ]
    precision = req[precision_cols].copy()
    precision["current_information_sufficient_delta1"] = (
        precision["current_information_sufficient_delta1"].astype(bool))
    precision.to_csv(OUT / "task_precision_requirements.csv", index=False)

    # ---- analytic vs MC validation (Gaussian, independent) ----
    # For each task/rule/delta: analytic Var(dx), and analytic property-shift sd
    bench = []
    for _, task in tasks.iterrows():
        g = task.group; d = gdata[g]
        e1, e2, vm1, vm2 = d["e1"], d["e2"], d["vm1"], d["vm2"]
        xg = np.linspace(0.10, 0.90, 401)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        for rule in ("lichtenecker", "looyenga"):
            for delta in DELTAS:
                rng = np.random.default_rng(20261217 + stable_seed(task.task_id, rule, delta) % 10000)
                n_mc = 100
                a1 = np.maximum(1.0, e1 + rng.normal(0, delta, n_mc))
                a2 = np.maximum(1.0, e2 + rng.normal(0, delta, n_mc))
                x = xg[None, :]
                if rule == "lichtenecker":
                    arr = np.exp(x * np.log(a1[:, None]) + (1 - x) * np.log(a2[:, None]))
                else:
                    arr = (x * a1[:, None] ** (1 / 3) + (1 - x) * a2[:, None] ** (1 / 3)) ** 3
                j = np.argmin(np.abs(arr - task.eps_target_center), axis=1)
                xrec_mc = xg[j]
                # reference (delta=0) recommendation and analytic
                base = rules(xg, phig, e1, e2)[rule]
                j0 = int(np.argmin(np.abs(base - task.eps_target_center)))
                x0 = float(xg[j0]); y0 = float(base[j0])
                fx, f1, f2 = analytic(y0, x0, e1, e2, vm1, vm2, rule)
                sd_dx_analytic = np.sqrt(f1 ** 2 + f2 ** 2) * delta / max(abs(fx), 1e-12)
                # property shift at x0: first order |f1 dp1 + f2 dp2|
                sd_dy_analytic = np.sqrt(f1 ** 2 + f2 ** 2) * delta
                et = d["interp"](xrec_mc)
                hit = np.abs(et - task.eps_target_center) <= task.half_width
                bench.append({
                    "task_id": task.task_id, "rule": rule, "delta": delta,
                    "analytic_sd_dx": float(sd_dx_analytic),
                    "mc_sd_dx": float(np.std(xrec_mc)),
                    "analytic_sd_dy": float(sd_dy_analytic),
                    "mc_mean_abs_dy": float(np.mean(np.abs(et - task.eps_target_center))),
                    "mc_hit_rate": float(np.mean(hit)),
                    "analytic_hit_prob_normal": float(
                        erf(task.half_width / max(sd_dy_analytic, 1e-12) / np.sqrt(2))
                        if sd_dy_analytic > 0 else 0.0),
                    "abs_F_x": abs(float(fx)),
                    "stratum": task.stratum,
                })
    b = pd.DataFrame(bench)
    b.to_csv(OUT / "error_propagation_benchmark.csv", index=False)

    # correlation between analytic and MC sd_dx
    sub = b[b.delta > 0].copy()
    sub["ratio_dx"] = sub.mc_sd_dx / sub.analytic_sd_dx.replace(0, np.nan)
    corr = float(np.corrcoef(np.log1p(sub.mc_sd_dx), np.log1p(sub.analytic_sd_dx))[0, 1])
    summary = {
        "schema": "design03b.error_propagation/v1",
        "n_tasks": int(len(tasks)),
        "n_sens_rows": int(len(sens)),
        "rules": RULES,
        "validation": {
            "corr_log_mc_vs_analytic_sd_dx": corr,
            "median_ratio_mc_over_analytic": float(sub.ratio_dx.median()),
            "p10_ratio": float(sub.ratio_dx.quantile(0.10)),
            "p90_ratio": float(sub.ratio_dx.quantile(0.90)),
            "note": "first-order propagation validated against Monte-Carlo on the same tasks; "
                    "ratios ~1 indicate good agreement; ratio<1 means first order overestimates",
        },
        "two_reliabilities": {
            "composition_recovery_sd_dx": "sqrt(F1^2+F2^2)*delta/|F_x|  (amplified by small slope)",
            "property_target_sd_dy": "sqrt(F1^2+F2^2)*delta  (NOT amplified by 1/F_x)",
            "note": "the two reliabilities differ: near-flat curves give large composition error "
                    "but the property at the recommended composition stays within ~|F_p|*delta",
        },
        "task_precision_requirements": {
            "n_rows": int(len(precision)),
            "n_tasks": int(precision.task_id.nunique()),
            "frac_current_information_sufficient_delta1": float(
                precision["current_information_sufficient_delta1"].mean()),
            "by_stratum_sufficient_fraction": {
                str(k): float(v) for k, v in precision.groupby("stratum")[
                    "current_information_sufficient_delta1"].mean().items()},
            "median_delta_max_property_guarantee": float(
                precision["delta_max_property_guarantee"].median()),
            "median_delta_max_property_80pct": float(
                precision["delta_max_property_80pct"].median()),
            "dominant_error_source_counts": {
                str(k): int(v) for k, v in precision["dominant_error_source"].value_counts().items()},
            "note": "hit probability and delta_max are first-order, conditional on the mixing rule "
                    "being correct (endpoint error only); model misspecification / rule error is "
                    "NOT included, so this is a rule-correct benchmark, not an upper bound on "
                    "observed hit (observed 0.51-0.54 at delta=1 over the 1,737 tasks)",
        },
    }
    (OUT / "error_propagation_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")

    # conditioning map: |F_x| distribution, condition number
    cond = sens.groupby(["rule", "stratum"]).agg(
        n=("task_id", "size"),
        abs_Fx_median=("abs_F_x", "median"),
        abs_Fx_p10=("abs_F_x", lambda s: s.quantile(0.10)),
        cond_median=("condition_number", "median"),
        cond_p90=("condition_number", lambda s: s.quantile(0.90)),
    ).reset_index()
    cond.to_csv(OUT / "inverse_conditioning_map.csv", index=False)

    print(json.dumps(summary, indent=1))
    print(cond.to_string())


if __name__ == "__main__":
    main()
