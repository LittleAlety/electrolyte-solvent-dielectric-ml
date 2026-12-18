#!/usr/bin/env python
"""DESIGN-06 experiment-assisted design CLI.

Inputs: component identities (InChIKey/pair), T, pure endpoints/provenance, target epsilon
and tolerance, existing measured mixture points, remaining budget.
Outputs: recommended composition or abstention, basis, missing information, next measurement.
No calibrated probability is displayed: probability_calibration is NOT_CALIBRATED.
Neutral binary solvents only; no salt/ternary extrapolation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design06"))
from scipy.stats import norm  # noqa: E402
from models import mixing as MX  # noqa: E402

XG = np.round(np.arange(0.05, 0.9501, 0.01), 4)


def parse_cal(s):
    out = []
    if not s:
        return out
    for part in s.split(";"):
        part = part.strip()
        if not part:
            continue
        x, e = part.split(":")
        out.append((float(x), float(e)))
    return out


def sigma_assumed(model):
    # pre-registered conservative residual model; NOT a calibrated uncertainty
    return 0.55 if model in ("M09", "M13") else 0.75


def design(ik_a, ik_b, T, ea, eb, Va, Vb, target, tol, cal, remaining_budget,
           model="M09", eta_cap=None, eta_a=None, eta_b=None, endpoint_source="user-supplied", extra=None):
    if Va <= 0 or Vb <= 0:
        raise ValueError("Va,Vb (pure molar volumes) must be positive")
    cal = sorted(cal, key=lambda z: abs(z[0] - 0.5))
    cal_x = [c[0] for c in cal]
    cal_e = [c[1] for c in cal]
    phi = XG * Va / (XG * Va + (1 - XG) * Vb)
    fref = phi * ea + (1 - phi) * eb
    pred = None
    if len(cal) == 0:
        if model == "M09":
            # 0-point fallback is volume linear with prior-zero excess
            pred = fref
            basis = "0-point volume-linear baseline F_ref (no mixture measurement)"
        elif model == "M13":
            pred = np.exp(XG * np.log(ea) + (1 - XG) * np.log(eb))
            basis = "0-point log-linear ideal mixing"
        else:
            pred = fref
            basis = "0-point volume-linear baseline F_ref"
    else:
        xm, em = cal[0][0], cal[0][1]
        # use up to all calibration points for A0 in RK1 (or log RK1); least squares
        xc = np.array([c[0] for c in cal], float); ec = np.array([c[1] for c in cal], float)
        if model == "M13":
            phi_c = xc * Va / (xc * Va + (1 - xc) * Vb)
            base_c = np.exp(xc * np.log(ea) + (1 - xc) * np.log(eb))
            y = np.log(np.maximum(ec, 1e-9)) - np.log(base_c)
            w = xc * (1 - xc)
            A0 = float(np.sum(w * y) / max(np.sum(w * w), 1e-12))
            pred = np.exp(XG * np.log(ea) + (1 - XG) * np.log(eb) + XG * (1 - XG) * A0)
            basis = f"1-point log-space single-parameter RK correction (A0={A0:.4f}) calibrated at x={xm:.4f}"
        else:
            fc = MX.fref_vol(xc, Va, Vb, ea, eb)
            y = ec - fc
            w = xc * (1 - xc)
            A0 = float(np.sum(w * y) / max(np.sum(w * w), 1e-12))
            pred = fref + XG * (1 - XG) * A0
            basis = f"1-point linear single-parameter RK1 (A0={A0:.4f}) calibrated at x={xm:.4f}"
    margin = np.abs(pred - target)
    j = int(np.argmin(margin))
    xstar = float(XG[j]); predv = float(pred[j]); marginv = float(margin[j])
    sd = sigma_assumed(model)
    sd_tot = math.sqrt(sd ** 2 + (phi[j] * 0.02 * abs(ea)) ** 2 + ((1 - phi[j]) * 0.02 * abs(eb)) ** 2)
    # pre-registered model-based criterion, uncalibrated; do not display numeric probability
    p = float(norm.cdf((tol - marginv) / sd_tot) - norm.cdf((-tol - marginv) / sd_tot))
    feasible_pts = XG[margin <= tol]
    if marginv > tol:
        state = "TARGET_UNREACHABLE"
        accept = False; reason = "no composition in [0.05,0.95] reaches target within tolerance under the selected model"
    elif remaining_budget <= 0 and len(cal) == 0:
        state = "INSUFFICIENT_INFORMATION"
        accept = False; reason = "zero-point model cannot support a reliable recommendation; no remaining measurement budget"
    elif len(cal) == 0 and remaining_budget > 0:
        state = "ADDITIONAL_MEASUREMENT_REQUIRED"
        accept = False; reason = "no mixture measurement yet; measure at the midpoint-nearest composition first"
    elif p < 0.5:
        state = "ADDITIONAL_MEASUREMENT_REQUIRED" if remaining_budget > 0 else "INSUFFICIENT_INFORMATION"
        accept = False; reason = "model-based uncalibrated margin/uncertainty does not meet acceptance rule"
    else:
        state = "RECOMMENDATION_UNCALIBRATED"
        accept = True; reason = "predicted feasible with model-based margin; probability NOT calibrated"
    eta_info = None
    if eta_cap is not None and eta_a is not None and eta_b is not None and eta_a > 0 and eta_b > 0:
        eta_pred = math.exp(xstar * math.log(eta_a) + (1 - xstar) * math.log(eta_b))
        eta_info = {"eta_pred_ideal_Pa_s": eta_pred, "eta_cap_Pa_s": eta_cap,
                    "model_based_feasible": bool(eta_pred <= eta_cap),
                    "note": "ideal log-linear eta from pure endpoints; joint hit requires same-condition measurement"}
    # next measurement
    already = {round(c[0], 4) for c in cal}
    next_meas = None
    if not accept and remaining_budget > 0:
        order = [0.5, 0.25, 0.75]
        for d in order:
            cand = float(np.round(min(XG, key=lambda z: abs(z - d))), )
            if all(abs(cand - a) > 0.02 for a in already):
                next_meas = {"x": cand, "design_target_x": d,
                             "property": "epsilon (and viscosity if eta cap applies)",
                             "why": "nearest unused measured composition to frozen design point",
                             "cost_units": 1.0}
                break
    out = {
        "schema": "design06.design_cli/v1",
        "inputs": {"ik_a": ik_a, "ik_b": ik_b, "T_K": T, "eps_a": ea, "eps_b": eb,
                   "V_a_cm3_mol": Va, "V_b_cm3_mol": Vb, "target_eps": target, "eps_tol": tol,
                   "existing_measurements": [{"x": x, "eps": e} for x, e in cal],
                   "remaining_budget": remaining_budget, "model": model,
                   "endpoint_source": endpoint_source, "extra": extra or {}},
        "input_hash": hashlib.sha256(json.dumps([ik_a, ik_b, T, ea, eb, Va, Vb, target, tol, cal,
                                                 remaining_budget, model, endpoint_source],
                                                sort_keys=True, default=str).encode()).hexdigest()[:16],
        "state": state,
        "recommendation": None if not accept else {
            "x": xstar, "predicted_eps": predv, "target_eps": target, "eps_tol": tol,
            "model_assumed_interval": [predv - 1.2816 * sd_tot, predv + 1.2816 * sd_tot],
            "interval_semantics": "model-assumed, not calibrated coverage",
            "multiple_feasible_grid_points": [float(z) for z in feasible_pts[:20]],
            "feasible_x_min": float(feasible_pts.min()) if len(feasible_pts) else None,
            "feasible_x_max": float(feasible_pts.max()) if len(feasible_pts) else None,
        },
        "probability_calibration": "NOT_CALIBRATED",
        "probability_note": "No calibrated hit probability is shown or claimed; decision uses pre-registered uncalibrated model-based rule.",
        "basis": basis,
        "model": model,
        "abstention_reason": None if accept else reason,
        "acceptable": accept,
        "next_measurement": next_meas,
        "missing_information": [s for s in ["measured mixture point(s)", "same-condition viscosity" if eta_cap is not None else None]
                                if s] if len(cal) == 0 or eta_cap is not None else [],
        "eta": eta_info,
        "applicability_domain": "neutral binary solvent mixture, T and endpoint provenance user-supplied; water-containing or salted systems are outside validated scope; no salt/battery extrapolation",
        "notes": ["x is mole fraction of component a; phi = x*Va/(x*Va+(1-x)*Vb) is an additive pure-volume approximation",
                  "no extrapolation beyond x in [0.05,0.95]; target outside endpoint span is reported unreachable"],
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ik-a", default="component_a"); ap.add_argument("--ik-b", default="component_b")
    ap.add_argument("--T", type=float, required=True); ap.add_argument("--eps-a", type=float, required=True)
    ap.add_argument("--eps-b", type=float, required=True); ap.add_argument("--Va", type=float, required=True)
    ap.add_argument("--Vb", type=float, required=True); ap.add_argument("--target", type=float, required=True)
    ap.add_argument("--tol", type=float, default=1.0); ap.add_argument("--cal", default="")
    ap.add_argument("--remaining-budget", type=int, default=0); ap.add_argument("--model", default="M09")
    ap.add_argument("--eta-cap", type=float); ap.add_argument("--eta-a", type=float); ap.add_argument("--eta-b", type=float)
    ap.add_argument("--endpoint-source", default="user-supplied")
    ap.add_argument("--out")
    args = ap.parse_args()
    res = design(args.ik_a, args.ik_b, args.T, args.eps_a, args.eps_b, args.Va, args.Vb,
                 args.target, args.tol, parse_cal(args.cal), args.remaining_budget, args.model,
                 args.eta_cap, args.eta_a, args.eta_b, args.endpoint_source)
    txt = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
