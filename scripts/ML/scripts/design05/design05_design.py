#!/usr/bin/env python
"""DESIGN-05 WP0520: experiment-assisted multiproperty design extension.

Wraps DESIGN-04's `multiproperty_design.design_candidate` and adds:
  * explicit measurement budget and property costs;
  * expected value of information (EVSI) for epsilon or viscosity measurements;
  * calibrated-probability status (explicitly NOT_CALIBRATED when unavailable);
  * explicit decision states: INFORMATION_SUFFICIENT, ADDITIONAL_MEASUREMENT_REQUIRED,
    MODEL_OUT_OF_DOMAIN, TARGET_UNREACHABLE, INSUFFICIENT_INFORMATION;
  * recommended property/composition to measure, expected information value, applicable
    domain, rejection reason, feasible composition range, joint prediction intervals.

No arbitrary weighted score is used: ranking is by expected gain in joint hit probability
(or per-unit-cost gain when costs differ); all probabilities are raw model probabilities
when calibration is not established.

Binary neutral-solvent mixtures only; no salt/ternary extrapolation.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design04"))
import multiproperty_design as mpd  # noqa: E402

JOINT = ROOT / "outputs/design04/viscosity/joint_property_dataset.csv"
VISC_PRED = ROOT / "outputs/design04/viscosity/viscosity_test_predictions.csv"
CURVES = ROOT / "outputs/design05/wp0509/pair_model_dataset.csv"
GRID_X = np.round(np.linspace(0.15, 0.85, 15), 3)


def _shape(x):
    x = np.asarray(x, float)
    return x * (1 - x)


def _amp_var_prior():
    """Dev-based prior amplitude variance for epsilon shape (unitless, eps units)."""
    try:
        d = pd.read_csv(CURVES)
        d = d[d.split == "dev"]
        return float(np.var(d["A1"].dropna()))
    except Exception:
        return 4.0


def _visc_excess_var_prior():
    try:
        d = pd.read_csv(JOINT)
        d = d[d.tier.isin(["A", "B"])]
        v = pd.to_numeric(d["viscosity_excess"], errors="coerce").dropna()
        return float(np.var(v)) if len(v) > 3 else 0.04
    except Exception:
        return 0.04


def _visc_log_sigma():
    try:
        d = pd.read_csv(VISC_PRED)
        d = d[(d.eval_set == "heldout_matched_AB") & (d.tier == "A+B") & (d.model == "arrhenius")]
        return float(d.log_error.std()) if len(d) else 0.25
    except Exception:
        return 0.25


def _gauss_hit_prob(mu, sd, tol, two_sided=True):
    sd = max(float(sd), 1e-9)
    if two_sided:
        return float(norm.cdf((tol - mu) / sd) - norm.cdf((-tol - mu) / sd))
    return float(1 - norm.cdf((tol - mu) / sd))


def design_assisted(spec):
    """Return assisted design result with state, EVSI, recommendation, provenance."""
    s = dict(spec)
    budget = int(s.pop("measurement_budget", 0))
    cost_eps = float(s.pop("cost_eps", 1.0)); cost_eta = float(s.pop("cost_eta", 1.0))
    risk_tol = float(s.get("risk_tolerance", 0.20))
    base = mpd.design_candidate(s)
    out = {"spec": s, "measurement_budget": budget, "costs": {"eps": cost_eps, "eta": cost_eta},
           "base_status": base.get("status"), "probability_calibration": "NOT_CALIBRATED",
           "probability_calibration_note": "DESIGN-04/05 calibration criteria not met "
                                           "(D4-G3/D5-G6); only raw model probabilities are available",
           "raw_candidate": base.get("candidate"), "feasibility": base.get("feasibility"),
           "system": base.get("system")}
    cand = base.get("candidate") or {}
    if base.get("status") in ("NO_FEASIBLE_COMPOSITION", None) or not cand:
        out.update({"state": "TARGET_UNREACHABLE",
                    "reason": "no composition satisfies epsilon tolerance and viscosity ceiling in allowed range",
                    "rejection_reason": "no composition satisfies epsilon tolerance and viscosity ceiling in allowed range",
                    "recommended_formulation": None, "next_measurement": None,
                    "expected_information_value": None})
        return out
    sysd = base.get("system") or {}
    xrec = float(cand["x_rec"])
    eps_pred = float(cand["pred_eps"]); eta_pred = float(cand["pred_eta_Pa_s"])
    eps_tol = float(s["eps_tol"]); eps_target = float(s["eps_target"])
    eta_cap = s.get("eta_max")
    eta_cap = None if eta_cap in (None, "", "none") else float(eta_cap)
    # current predictive uncertainties from the program's 80% intervals
    e_lo, e_hi = cand.get("eps_interval80", [np.nan, np.nan])
    sd_eps = (float(e_hi) - float(e_lo)) / (2 * 1.2815515655446004) if np.isfinite(e_lo) else 0.05 * eps_pred
    eta_lo, eta_hi = cand.get("eta_interval80", [np.nan, np.nan])
    if np.isfinite(eta_lo) and eta_lo > 0 and eta_hi > 0:
        sd_log = (math.log(float(eta_hi)) - math.log(float(eta_lo))) / (2 * 1.2815515655446004)
    else:
        sd_log = _visc_log_sigma()
    # states
    ad_flags = []
    if str(cand.get("stratum")) == "water":
        ad_flags.append("water stratum (data-poor)")
    Tm = sysd.get("T_measured", [])
    if Tm and not any(abs(float(t) - float(sysd.get("T", 0))) < 1e-6 for t in Tm):
        ad_flags.append("temperature not in matched measured range")
    if not sysd.get("tiers"):
        ad_flags.append("system not in matched dataset; endpoints supplied by caller")
    ood = bool(str(cand.get("stratum")) == "water")
    raw_p = float(cand.get("joint_hit_prob", np.nan))
    # current joint hit probability (Gaussian approximation; eta one-sided if cap)
    p_eps_cur = _gauss_hit_prob(eps_pred - eps_target, sd_eps, eps_tol, True)
    if eta_cap is not None:
        p_eta_cur = float(norm.cdf((math.log(eta_cap) - math.log(eta_pred)) / max(sd_log, 1e-9)))
    else:
        p_eta_cur = 1.0
    p_cur = p_eps_cur * p_eta_cur
    # prior amplitude variances from dev / matched data
    var_A = max(_amp_var_prior(), 0.25 * sd_eps ** 2 if np.isfinite(sd_eps) else 1.0)
    var_B = max(_visc_excess_var_prior(), 0.25 * sd_log ** 2)
    # measurement noise: 5% relative for epsilon (declared), assumed 0.05 log for viscosity
    meas_eps = 0.05 * eps_pred if eps_pred > 0 else 0.1
    meas_log = 0.05
    s_rec = float(_shape(xrec))
    options = []
    for xm in GRID_X:
        sm = float(_shape(xm))
        if sm <= 1e-6:
            continue
        # epsilon measurement
        if abs(xm - xrec) < 0.04:
            pass  # measuring at the recommended point is allowed but least informative for amplitude
        # posterior variance of amplitude after measuring epsilon at xm
        denom = meas_eps ** 2 + sm ** 2 * var_A
        varA_post = var_A - (sm ** 2 * var_A ** 2) / denom
        # new variance of epsilon prediction at xrec (other components unchanged)
        sd_eps_new = math.sqrt(max(sd_eps ** 2 - s_rec ** 2 * (var_A - varA_post), 1e-12))
        p_eps_new = _gauss_hit_prob(eps_pred - eps_target, sd_eps_new, eps_tol, True)
        p_new = p_eps_new * p_eta_cur
        options.append({"property": "epsilon", "x_measure": float(xm), "cost": cost_eps,
                        "expected_joint_hit_prob": p_new, "delta_joint_hit_prob": p_new - p_cur,
                        "delta_per_cost": (p_new - p_cur) / max(cost_eps, 1e-9),
                        "variance_reduction_amp": var_A - varA_post})
        # viscosity measurement (log)
        denomB = meas_log ** 2 + sm ** 2 * var_B
        varB_post = var_B - (sm ** 2 * var_B ** 2) / denomB
        sd_log_new = math.sqrt(max(sd_log ** 2 - s_rec ** 2 * (var_B - varB_post), 1e-12))
        if eta_cap is not None:
            p_eta_new = float(norm.cdf((math.log(eta_cap) - math.log(eta_pred)) / max(sd_log_new, 1e-9)))
        else:
            p_eta_new = 1.0
        p_new2 = p_eps_cur * p_eta_new
        options.append({"property": "viscosity", "x_measure": float(xm), "cost": cost_eta,
                        "expected_joint_hit_prob": p_new2, "delta_joint_hit_prob": p_new2 - p_cur,
                        "delta_per_cost": (p_new2 - p_cur) / max(cost_eta, 1e-9),
                        "variance_reduction_amp": var_B - varB_post})
    options = sorted(options, key=lambda d: d["delta_joint_hit_prob"], reverse=True)
    best_opt = options[0] if options else None
    best_cost = max(options, key=lambda d: d["delta_per_cost"]) if options else None
    # decision state
    if ood:
        state = "MODEL_OUT_OF_DOMAIN"
        reason = "water-containing pair (data-poor stratum) or out-of-domain"
    elif raw_p >= 1 - risk_tol and p_cur >= 1 - risk_tol:
        state = "INFORMATION_SUFFICIENT"
        reason = "raw model joint hit probability meets risk tolerance (probability NOT calibrated)"
    elif budget > 0 and best_opt is not None and best_opt["delta_joint_hit_prob"] > 1e-4:
        state = "ADDITIONAL_MEASUREMENT_REQUIRED"
        reason = "model-based probability below tolerance; measurement has positive expected information value"
    else:
        state = "INSUFFICIENT_INFORMATION"
        reason = ("no measurement budget left or expected information value negligible; "
                  "probability is not calibrated")
    out.update({
        "state": state, "state_reason": reason,
        "recommended_formulation": {
            "x_rec": xrec, "x_interval": cand.get("x_interval"),
            "pred_eps": eps_pred, "pred_eta_Pa_s": eta_pred,
            "eps_interval80": cand.get("eps_interval80"),
            "eps_interval95": cand.get("eps_interval95"),
            "eta_interval80": cand.get("eta_interval80"),
            "joint_hit_prob_raw": raw_p, "joint_hit_prob_calibrated": None,
            "feasible_x_intervals": cand.get("feasible_x_intervals")},
        "current_gaussian_hit_prob": p_cur,
        "next_measurement": best_opt,
        "best_measurement_per_cost": best_cost,
        "expected_information_value": best_opt["delta_joint_hit_prob"] if best_opt else None,
        "expected_information_value_per_cost": best_opt["delta_per_cost"] if best_opt else None,
        "stability_proxy": cand.get("stability_proxy"),
        "applicability_domain": (cand.get("applicability_domain") or []) + ad_flags,
        "missing_information": cand.get("missing_information"),
        "rejection_reason": reason if state in ("INSUFFICIENT_INFORMATION", "TARGET_UNREACHABLE",
                                                "MODEL_OUT_OF_DOMAIN") else None,
        "next_experiment": cand.get("next_experiment"),
        "model": cand.get("model"),
        "evidence_grade": "model-based; not prospective experimental validation",
    })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec")
    ap.add_argument("--pair"); ap.add_argument("--T", type=float)
    ap.add_argument("--eps-target", type=float); ap.add_argument("--eps-tol", type=float)
    ap.add_argument("--visc-max", type=float)
    ap.add_argument("--budget", type=int, default=0)
    ap.add_argument("--cost-eps", type=float, default=1.0)
    ap.add_argument("--cost-eta", type=float, default=1.0)
    ap.add_argument("--risk-tolerance", type=float, default=0.20)
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.spec:
        spec = json.loads(Path(args.spec).read_text(encoding="utf-8"))
    else:
        spec = {"pair": args.pair, "T": args.T, "eps_target": args.eps_target, "eps_tol": args.eps_tol,
                "risk_tolerance": args.risk_tolerance}
        if args.visc_max is not None:
            spec["eta_max"] = args.visc_max
    spec["measurement_budget"] = args.budget
    spec["cost_eps"] = args.cost_eps; spec["cost_eta"] = args.cost_eta
    res = design_assisted(spec)
    txt = json.dumps(res, indent=2, ensure_ascii=False, default=str)
    if args.out:
        Path(args.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
