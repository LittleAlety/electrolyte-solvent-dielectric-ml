#!/usr/bin/env python
"""DESIGN-07 decision CLI/API.

Outputs RECOMMEND, MEASURE_NEXT or ABSTAIN.  Inputs: identities, T, pure endpoints and
molar volumes, target, tolerance, candidate interval, measured points, remaining budget.
Common decision rule (same across representations): measure while no measurement exists;
choose x minimizing |pred_eps - target|; if inverse invalid -> ABSTAIN INVALID_INVERSE;
if min margin > tolerance -> ABSTAIN TARGET_UNREACHABLE; else RECOMMEND.
No calibrated probability is displayed; probability_calibration is NOT_CALIBRATED.
Neutral binary solvents only; no salt/ternary/battery extrapolation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/design07"))
import core as C  # noqa: E402

XG = np.round(np.arange(0.05, 0.9501, 0.005), 4)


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
    return sorted(out, key=lambda z: abs(z[0] - 0.5))


def default_lambda():
    """Global default from D07 selection (majority across folds); fallback 1.0 (M09)."""
    p = ROOT / "outputs/design07/decision/selection_log.csv"
    try:
        s = pd.read_csv(p)
        lam = s[s.config == "R42"].selected_lambda.tolist()
        vals, counts = np.unique(lam, return_counts=True)
        best = vals[np.argmax(counts)]
        return float(best)
    except Exception:
        return 1.0


def design(ik_a, ik_b, T, ea, eb, Va, Vb, target, tol, cal, remaining_budget,
           lam=None, xmin=0.05, xmax=0.95, eta_cap=None, eta_a=None, eta_b=None,
           endpoint_source="user-supplied", synthetic=False, model="boxcox"):
    import pandas as pd, json as _json
    if lam is None:
        lam = default_lambda()
    xg = XG[(XG >= xmin) & (XG <= xmax)]
    cal_x = [c[0] for c in cal]; cal_e = [c[1] for c in cal]
    pred, valid, dinfo = C.transform_predict("boxcox" if model == "boxcox" else model, lam, xg, Va, Vb, ea, eb, cal_x, cal_e)
    pv = np.where(valid, pred, np.nan)
    out = {
        "schema": "design07.decision/v1",
        "inputs": {"ik_a": ik_a, "ik_b": ik_b, "T_K": T, "eps_a": ea, "eps_b": eb,
                   "V_a_cm3_mol": Va, "V_b_cm3_mol": Vb, "target_eps": target, "eps_tol": tol,
                   "x_min": xmin, "x_max": xmax, "measured_points": [{"x": x, "eps": e} for x, e in cal],
                   "remaining_budget": remaining_budget, "representation": f"BoxCox lambda={lam}",
                   "model": model, "endpoint_source": endpoint_source, "synthetic_example": bool(synthetic)},
        "input_hash": hashlib.sha256(_json.dumps([ik_a, ik_b, T, ea, eb, Va, Vb, target, tol, cal, remaining_budget, lam, xmin, xmax], sort_keys=True, default=str).encode()).hexdigest()[:16],
        "probability_calibration": "NOT_CALIBRATED",
        "probability_note": "No calibrated hit probability is displayed; uncertainty is reported as an uncalibrated model-assumed scale only.",
        "uncertainty_qualification": "common Gaussian scale sigma=0.55 (uncalibrated; not fitted per model); endpoint 2% pure-endpoint uncertainty assumed; not a confidence interval with validated coverage",
        "domain": "neutral binary solvent mixture with trusted pure endpoints; water-rich/salted/ternary systems outside validated scope; no battery/fast-charge extrapolation",
        "component_direction": "x is mole fraction of component A (ik_a); swapping A/B swaps x -> 1-x and target fraction f -> 1-f",
        "basis": f"g_lambda(eps)=(1-phi)g_lambda(eps_B)+phi*g_lambda(eps_A)+x(1-x)A0, lambda={lam}, A0 fitted from measured point(s)",
    }
    # 1) no measurement
    if len(cal) == 0:
        if remaining_budget > 0:
            out.update({"decision": "MEASURE_NEXT", "state": "MEASURE_NEXT",
                        "recommendation": None, "next_measurement": {"x": 0.5, "design_target_x": 0.5,
                                                                      "property": "epsilon (and viscosity if eta cap applies)",
                                                                      "cost_units": 1.0,
                                                                      "why": "nearest midpoint measurement is required before any representation/decision is reliable"},
                        "reason": "zero mixture measurements; measure midpoint nearest composition first"})
        else:
            out.update({"decision": "ABSTAIN", "state": "ABSTAIN", "abstention_reason": "INSUFFICIENT_INFORMATION",
                        "recommendation": None, "next_measurement": None,
                        "reason": "zero measurements and zero remaining budget"})
        return out
    if not np.isfinite(pv).any():
        out.update({"decision": "ABSTAIN", "state": "ABSTAIN", "abstention_reason": "INVALID_INVERSE",
                    "recommendation": None, "next_measurement": None,
                    "reason": "inverse Box-Cox domain violated for all candidate compositions; no clipping used"})
        return out
    margin = np.abs(pv - target)
    j = int(np.nanargmin(margin))
    xstar = float(xg[j]); predbest = float(pv[j]); m = float(margin[j])
    feasible = xg[margin <= tol]
    p_score = float(norm.cdf((tol - m) / 0.55) - norm.cdf((-tol - m) / 0.55))
    if m > tol:
        out.update({"decision": "ABSTAIN", "state": "ABSTAIN", "abstention_reason": "TARGET_UNREACHABLE",
                    "recommendation": None,
                    "next_measurement": ({"x": 0.25 if remaining_budget > 0 else None, "cost_units": 1.0,
                                          "why": "add asymmetric offset point if remaining budget"} if remaining_budget > 0 else None),
                    "reason": "minimum predicted margin exceeds tolerance; no composition in candidate interval reaches target under the frozen representation"})
    else:
        out.update({"decision": "RECOMMEND", "state": "RECOMMEND",
                    "recommendation": {"x": xstar, "predicted_eps": predbest, "target_eps": target, "eps_tol": tol,
                                       "margin": m, "x_interval_feasible": [float(feasible.min()), float(feasible.max())] if len(feasible) else None,
                                       "multiple_feasible_points": [float(z) for z in feasible[:20]],
                                       "model_assumed_scale_interval": [predbest - 1.2816 * math.sqrt(0.55 ** 2 + (C.phi(xstar, Va, Vb) * 0.02 * abs(ea)) ** 2 + ((1 - C.phi(xstar, Va, Vb)) * 0.02 * abs(eb)) ** 2),
                                                                         predbest + 1.2816 * math.sqrt(0.55 ** 2 + (C.phi(xstar, Va, Vb) * 0.02 * abs(ea)) ** 2 + ((1 - C.phi(xstar, Va, Vb)) * 0.02 * abs(eb)) ** 2)]},
                    "next_measurement": ({"x": 0.25, "cost_units": 1.0,
                                          "why": "optional asymmetric check only if higher reliability is required; D07 found no default cost/hit gain (H704 FAIL)"} if remaining_budget > 0 else None),
                    "reason": "predicted feasible composition in candidate interval under frozen representation; probability NOT calibrated"})
    eta_info = None
    if eta_cap is not None and eta_a is not None and eta_b is not None and eta_a > 0 and eta_b > 0:
        eta_pred = math.exp(xstar * math.log(eta_a) + (1 - xstar) * math.log(eta_b))
        eta_info = {"eta_pred_ideal_Pa_s": eta_pred, "eta_cap_Pa_s": eta_cap,
                    "model_based_feasible": bool(eta_pred <= eta_cap),
                    "note": "eta separate; ideal log-linear pure-endpoint interpolation; joint hit requires same-condition measured eta"}
    out["eta"] = eta_info
    return out


def main():
    import pandas as pd
    ap = argparse.ArgumentParser()
    ap.add_argument("--ik-a", default="component_a"); ap.add_argument("--ik-b", default="component_b")
    ap.add_argument("--T", type=float, required=True); ap.add_argument("--eps-a", type=float, required=True)
    ap.add_argument("--eps-b", type=float, required=True); ap.add_argument("--Va", type=float, required=True)
    ap.add_argument("--Vb", type=float, required=True); ap.add_argument("--target", type=float, required=True)
    ap.add_argument("--tol", type=float, default=1.0); ap.add_argument("--cal", default="")
    ap.add_argument("--remaining-budget", type=int, default=1)
    ap.add_argument("--lambda", dest="lam", type=float, default=None)
    ap.add_argument("--xmin", type=float, default=0.05); ap.add_argument("--xmax", type=float, default=0.95)
    ap.add_argument("--eta-cap", type=float); ap.add_argument("--eta-a", type=float); ap.add_argument("--eta-b", type=float)
    ap.add_argument("--endpoint-source", default="user-supplied"); ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--out")
    args = ap.parse_args()
    res = design(args.ik_a, args.ik_b, args.T, args.eps_a, args.eps_b, args.Va, args.Vb,
                 args.target, args.tol, parse_cal(args.cal), args.remaining_budget, args.lam,
                 args.xmin, args.xmax, args.eta_cap, args.eta_a, args.eta_b, args.endpoint_source, args.synthetic)
    txt = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
