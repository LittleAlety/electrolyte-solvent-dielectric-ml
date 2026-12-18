#!/usr/bin/env python
"""DESIGN-04G: callable multiproperty inverse-design program (binary solvent pairs).

Given a target static permittivity (with tolerance), an optional viscosity ceiling,
temperature and composition bounds, search binary composition x in [x_min, x_max]
using the DESIGN-01/03/04 conventions:
  * epsilon: volume-fraction mixing rule (default Looyenga; choose mole_linear /
    lichtenecker / looyenga), plus optional model-error term calibrated on dev tasks;
  * viscosity: Arrhenius log-linear mixing rule with pure-component endpoint
    viscosities, with optional Grunberg-Nissan interaction parameter G;
  * uncertainty: Monte-Carlo over endpoint errors, model structural error and
    viscosity log-residuals; joint hit probability = P(|eps(x)-eps*|<=tol AND eta(x)<=eta_max);
  * feasibility: point-prediction feasible intervals for epsilon and viscosity,
    intersection, UNREACHABLE detection; no arbitrary weighted score (Pareto-style
    feasible set + probability ranking only).

Evidence / honesty:
  * binary neutral-solvent mixtures only; no salts, no ternary extrapolation;
  * liquid range / miscibility is NOT predicted; a pair is flagged if T is outside
    the measured dataset range or the pair is absent from the matched dataset;
  * pure-component endpoints come from the caller or from the matched dataset;
  * stability proxy: optional GFN2 gap proxy from Repo A is a ranking proxy only,
    NOT an electrochemical stability window; if absent, stability is reported MISSING;
  * output confidence is a model-based probability, not a validated prospective
    reliability (D4-G3 calibration FAIL in DESIGN-04).

Usage examples
--------------
python scripts/design04/multiproperty_design.py --spec spec.json --out candidates.json
python scripts/design04/multiproperty_design.py --pair "IK1|IK2" --T 298.15 \
    --eps-target 10.0 --eps-tol 0.5 --visc-max 0.002 --risk-tolerance 0.2 --out candidates.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
JOINT = ROOT / "outputs/design04/viscosity/joint_property_dataset.csv"
VISC_PRED = ROOT / "outputs/design04/viscosity/viscosity_test_predictions.csv"
DEV_ERR = ROOT / "outputs/design04/error_theory/dev_rule_error_stats.csv"
REPOA = ROOT / "data/design04/repoA_handoff/core239_microphysics.csv"
WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"
RULES = ("mole_linear", "lichtenecker", "looyenga")
Z = 1.2815515655446004
SEED = 20261217


def phi_of_x(x, vm1, vm2):
    x = np.asarray(x, float)
    denom = x * vm1 + (1 - x) * vm2
    return x * vm1 / denom


def eps_mix(rule, x, e1, e2, phi):
    x = np.asarray(x, float); phi = np.asarray(phi, float)
    if rule == "mole_linear":
        return x * e1 + (1 - x) * e2
    if rule == "lichtenecker":
        return np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
    if rule == "looyenga":
        return (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
    raise KeyError(rule)


def eta_arrhenius(x, eta1, eta2, G=0.0):
    return np.exp(x * np.log(eta1) + (1 - x) * np.log(eta2) + x * (1 - x) * G)


def _load_system(pair, T):
    """Look up a matched dielectric+viscosity system in the DESIGN-04 dataset."""
    if not JOINT.exists():
        return None
    d = pd.read_csv(JOINT)
    p = d[(d.pair_key == pair) & (np.isclose(d["T"], float(T)))]
    if not len(p):
        return None
    p = p.sort_values("x_a")
    first = p.iloc[0]
    out = {
        "pair": pair, "T": float(T), "ik_a": pair.split("|")[0], "ik_b": pair.split("|")[1],
        "eps_a": float(first.eps_a), "eps_b": float(first.eps_b),
        "eta_a": float(first.eta_a_pure_Pa_s) if pd.notna(first.eta_a_pure_Pa_s) else None,
        "eta_b": float(first.eta_b_pure_Pa_s) if pd.notna(first.eta_b_pure_Pa_s) else None,
        "stratum": str(first.stratum),
        "tiers": sorted(p.tier.unique().tolist()),
        "dois": sorted(p.doi.unique().tolist()),
        "viscosity_source_dois": sorted(p.viscosity_source_doi.dropna().unique().tolist())
        if "viscosity_source_doi" in p else [],
        "source_rows": len(p),
        "x_measured_min": float(p.x_a.min()), "x_measured_max": float(p.x_a.max()),
        "eps_measured_min": float(p.epsilon_meas.min()), "eps_measured_max": float(p.epsilon_meas.max()),
        "visc_measured_min": float(p.viscosity_Pa_s.min()), "visc_measured_max": float(p.viscosity_Pa_s.max()),
        "T_measured": sorted(d[d.pair_key == pair]["T"].unique().tolist()),
        "phi_curve": {"x": p.x_a.astype(float).tolist(), "phi": p.phi_a.astype(float).tolist()},
    }
    return out


def _molar_volumes(system, x):
    """Ideal-mixing molar volumes from pure densities if available; else None."""
    # The matched dataset carries only pure viscosity/epsilon, not densities; use
    # a neutral ideal-volume approximation phi=x unless densities are provided in spec.
    vm_a = system.get("vm_a"); vm_b = system.get("vm_b")
    if vm_a and vm_b and float(vm_a) > 0 and float(vm_b) > 0:
        return float(vm_a), float(vm_b)
    return None


def _load_dev_rule_sd(rule, stratum):
    if DEV_ERR.exists():
        d = pd.read_csv(DEV_ERR)
        r = d[(d.rule == rule) & (d.stratum == stratum)]
        if len(r):
            return float(r.sd_dx.iloc[0]), float(r.bias_dx.iloc[0])
        r = d[d.rule == rule]
        if len(r):
            return float(r.sd_dx_overall.iloc[0]), float(r.bias_dx_overall.iloc[0])
    return 0.15, -0.02


def _load_visc_sigma(model="arrhenius"):
    if VISC_PRED.exists():
        d = pd.read_csv(VISC_PRED)
        d = d[(d.eval_set == "heldout_matched_AB") & (d.tier == "A+B")
              & (d.model == model)]
        if len(d):
            return float(d.log_error.std())
    return 0.25


def load_spec(spec_path):
    return json.loads(Path(spec_path).read_text(encoding="utf-8"))


def design_candidate(spec):
    """Core API: spec dict -> dict with candidates / feasibility / provenance.

    Required spec keys: pair ("IK1|IK2"), T, eps_target, eps_tol.
    Optional: eta_max, x_min=0.10, x_max=0.90, eps_rule='looyenga',
    eta_model='arrhenius', G=0.0, risk_tolerance=0.2, eps_endpoint_sigma_rel=0.05,
    eps_model_sigma=None (calibrated on dev), eta_log_sigma=None,
    stability_proxy_min=None, eta_a/eta_b/eps_a/eps_b overrides.
    """
    pair = spec["pair"]; T = float(spec["T"])
    sysd = _load_system(pair, T)
    if sysd is None:
        required = ["eps_a", "eps_b", "eta_a", "eta_b"]
        if not all(spec.get(k) is not None for k in required):
            raise ValueError(f"system {pair} at T={T} not in matched dataset; provide "
                             "eps_a, eps_b, eta_a, eta_b (and optionally stratum, vm_a, vm_b) in spec")
        sysd = {"pair": pair, "T": float(T), "ik_a": pair.split("|")[0], "ik_b": pair.split("|")[1],
                "eps_a": None, "eps_b": None, "eta_a": None, "eta_b": None,
                "vm_a": None, "vm_b": None, "stratum": spec.get("stratum", "unknown"),
                "tiers": [], "dois": [], "viscosity_source_dois": [], "source_rows": 0,
                "x_measured_min": None, "x_measured_max": None,
                "eps_measured_min": None, "eps_measured_max": None,
                "visc_measured_min": None, "visc_measured_max": None, "T_measured": []}
    for k in ("eps_a", "eps_b", "eta_a", "eta_b", "vm_a", "vm_b"):
        if k in spec and spec[k] is not None:
            sysd[k] = spec[k]
    if sysd.get("eta_a") is None or sysd.get("eta_b") is None:
        raise ValueError("pure-component viscosities unavailable for this system")
    eps_target = float(spec["eps_target"]); eps_tol = float(spec["eps_tol"])
    eta_max = spec.get("eta_max"); eta_max = None if eta_max in (None, "", "none") else float(eta_max)
    x_min = float(spec.get("x_min", 0.10)); x_max = float(spec.get("x_max", 0.90))
    eps_rule = spec.get("eps_rule", "looyenga")
    if eps_rule not in RULES:
        raise ValueError(f"eps_rule must be one of {RULES}")
    eta_model = spec.get("eta_model", "arrhenius")
    G = float(spec.get("G", 0.0))
    risk_tol = float(spec.get("risk_tolerance", 0.20))
    sig_eps_rel = float(spec.get("eps_endpoint_sigma_rel", 0.05))
    stratum = sysd.get("stratum", "protic")
    sd_dx, bias_dx = _load_dev_rule_sd(eps_rule, stratum)
    sd_eps_model = spec.get("eps_model_sigma")
    sd_eta_log = spec.get("eta_log_sigma")
    if sd_eta_log is None:
        sd_eta_log = _load_visc_sigma("arrhenius")
    e1, e2 = float(sysd["eps_a"]), float(sysd["eps_b"])
    eta1, eta2 = float(sysd["eta_a"]), float(sysd["eta_b"])
    vms = _molar_volumes(sysd, np.array([0.5]))
    if vms is not None:
        vm1, vm2 = vms
        phi = lambda x: phi_of_x(x, vm1, vm2)
    elif spec.get("use_measured_phi", False) and sysd.get("phi_curve") and len(sysd["phi_curve"]["x"]) >= 2:
        _px = np.asarray(sysd["phi_curve"]["x"], float)
        _pp = np.asarray(sysd["phi_curve"]["phi"], float)
        _order = np.argsort(_px)
        _pint = PchipInterpolator(_px[_order], _pp[_order], extrapolate=True)
        phi = lambda x: np.clip(_pint(np.asarray(x, float)), 0.0, 1.0)
    else:
        vm1 = vm2 = 1.0
        phi = lambda x: np.asarray(x, float)  # ideal-volume fallback, declared

    xg = np.linspace(x_min, x_max, 1201)
    ep = eps_mix(eps_rule, xg, e1, e2, phi(xg))
    eta = eta_arrhenius(xg, eta1, eta2, G)
    eps_ok = np.abs(ep - eps_target) <= eps_tol
    eta_ok = np.ones_like(xg, bool) if eta_max is None else (eta <= eta_max)
    feas = eps_ok & eta_ok

    # feasibility intervals (contiguous true runs)
    def intervals(mask):
        out = []
        start = None
        for i, v in enumerate(mask):
            if v and start is None:
                start = i
            if not v and start is not None:
                out.append((float(xg[start]), float(xg[i - 1]))); start = None
        if start is not None:
            out.append((float(xg[start]), float(xg[-1])))
        return out

    eps_intervals = intervals(eps_ok)
    eta_intervals = intervals(eta_ok)
    joint_intervals = intervals(feas)

    # Monte Carlo uncertainty at a given composition
    rng = np.random.default_rng(SEED)
    n_mc = 2000

    def mc_at(xc):
        xc = float(xc)
        ph = float(phi(np.array([xc]))[0])
        if eps_rule == "mole_linear":
            ph = xc
        # endpoint uncertainty (relative, independent Gaussian) + model structural error
        d1 = rng.normal(0.0, sig_eps_rel * e1, n_mc)
        d2 = rng.normal(0.0, sig_eps_rel * e2, n_mc)
        a1 = np.maximum(0.5, e1 + d1); a2 = np.maximum(0.5, e2 + d2)
        eps_draws = eps_mix(eps_rule, xc, a1, a2, np.full(n_mc, ph))
        if sd_eps_model is not None:
            eps_draws = eps_draws + rng.normal(0.0, float(sd_eps_model), n_mc)
        else:
            # convert dev composition sd to epsilon sd through the local slope
            h = 0.01
            yp = eps_mix(eps_rule, min(x_max, xc + h), e1, e2, phi(np.array([min(x_max, xc + h)]))[0])
            ym = eps_mix(eps_rule, max(x_min, xc - h), e1, e2, phi(np.array([max(x_min, xc - h)]))[0])
            slope = abs(yp - ym) / (2 * h)
            eps_draws = eps_draws + rng.normal(0.0, sd_dx * slope, n_mc)
        eta_draws = eta_arrhenius(xc, eta1, eta2, G) * np.exp(rng.normal(0.0, sd_eta_log, n_mc))
        hit_eps = np.abs(eps_draws - eps_target) <= eps_tol
        hit_eta = np.ones(n_mc, bool) if eta_max is None else (eta_draws <= eta_max)
        joint = hit_eps & hit_eta
        return {
            "x": xc,
            "pred_eps": float(eps_mix(eps_rule, xc, e1, e2, ph if eps_rule != "mole_linear" else xc)),
            "pred_eta": float(eta_arrhenius(xc, eta1, eta2, G)),
            "eps_interval80": [float(np.quantile(eps_draws, 0.10)), float(np.quantile(eps_draws, 0.90))],
            "eps_interval95": [float(np.quantile(eps_draws, 0.025)), float(np.quantile(eps_draws, 0.975))],
            "eta_interval80": [float(np.quantile(eta_draws, 0.10)), float(np.quantile(eta_draws, 0.90))],
            "hit_prob_eps": float(hit_eps.mean()),
            "hit_prob_eta": float(hit_eta.mean()),
            "joint_hit_prob": float(joint.mean()),
            "marginal_margin_eps": float(eps_tol - abs(float(eps_mix(eps_rule, xc, e1, e2, ph if eps_rule != "mole_linear" else xc)) - eps_target)),
        }

    if not joint_intervals:
        return {
            "status": "NO_FEASIBLE_COMPOSITION",
            "reason": "target epsilon/viscosity constraints have empty intersection in x range",
            "spec": {k: v for k, v in spec.items()},
            "system": sysd,
            "feasibility": {"eps_intervals": eps_intervals, "eta_intervals": eta_intervals,
                            "joint_intervals": []},
            "candidates": [],
            "next_experiment": "relax the epsilon tolerance / viscosity ceiling or widen x range; "
                               "if target is outside [min(eps_a,eps_b), max(eps_a,eps_b)] it is UNREACHABLE",
        }
    # choose candidate composition maximizing joint hit probability, tie-break closest to target
    cand_x = []
    for lo, hi in joint_intervals:
        grid = np.linspace(lo, hi, 41)
        for xc in grid:
            cand_x.append(float(xc))
    # evaluate MC on a coarse subset and pick best; plus best point-prediction point
    scored = [mc_at(xc) for xc in cand_x]
    best = max(scored, key=lambda d: (d["joint_hit_prob"], d["hit_prob_eps"], -d["marginal_margin_eps"]))
    best_x = best["x"]
    # Pareto/frontier over feasible interval: report interval and top-3 distinct hit-prob levels
    scored_sorted = sorted(scored, key=lambda d: d["joint_hit_prob"], reverse=True)
    top = []
    for s in scored_sorted:
        if all(abs(s["x"] - t["x"]) > 0.03 for t in top):
            top.append(s)
        if len(top) >= 5:
            break
    risk_level = ("LOW" if best["joint_hit_prob"] >= 1 - risk_tol else
                  "HIGH" if best["joint_hit_prob"] >= 0.5 else "VERY_HIGH")
    meets_risk = bool(best["joint_hit_prob"] >= 1 - risk_tol)
    # applicability domain / missing information
    ad = []
    if sysd.get("stratum") == "unknown":
        ad.append("system not in matched dataset: no binary epsilon/viscosity validation for this pair/T")
    if pair.split("|")[0] == WATER or pair.split("|")[1] == WATER:
        ad.append("water-containing pair (data-poor stratum)")
    if sysd.get("stratum") == "protic":
        ad.append("protic system: classical rule bias possible (see dev rule error)")
    if str(T) not in [str(t) for t in sysd.get("T_measured", [])]:
        ad.append("T not in measured dataset range for this pair")
    missing = []
    if "A" not in sysd.get("tiers", []) and "B" not in sysd.get("tiers", []):
        missing.append("no same-DOI/pair/T epsilon-viscosity matched data (only tier C/D)")
    else:
        missing.append("viscosity data tier: " + ",".join(sysd.get("tiers", [])))
    missing.append("binary liquid range / miscibility not predicted experimentally")
    missing.append("electronic stability evidence not available (GFN2 gap proxy only)")
    # optional Repo A stability proxy (ranking only)
    stab = {"available": False, "note": "GFN2 gap proxy only; not an electrochemical window"}
    if REPOA.exists():
        r = pd.read_csv(REPOA)
        r = r.set_index("inchikey")
        ik1, ik2 = pair.split("|")
        g1 = float(r.loc[ik1, "gfn2_gap_ev"]) if ik1 in r.index and pd.notna(r.loc[ik1, "gfn2_gap_ev"]) else None
        g2 = float(r.loc[ik2, "gfn2_gap_ev"]) if ik2 in r.index and pd.notna(r.loc[ik2, "gfn2_gap_ev"]) else None
        if g1 is not None and g2 is not None:
            stab = {"available": True, "gfn2_gap_a_ev": g1, "gfn2_gap_b_ev": g2,
                    "min_gap_ev": min(g1, g2), "note": "GFN2 gap ranking proxy only; NOT electrochemical window"}
    stab_ok = True
    if spec.get("stability_proxy_min") is not None:
        if stab["available"]:
            stab_ok = stab["min_gap_ev"] >= float(spec["stability_proxy_min"])
        else:
            stab_ok = False
    cand_interval = None
    for lo, hi in joint_intervals:
        if lo - 1e-9 <= best["x"] <= hi + 1e-9:
            cand_interval = [float(lo), float(hi)]
            break
    candidate = {
        "candidate_id": f"{pair}|T={T}|eps={eps_target}+-{eps_tol}",
        "pair": pair, "T_K": T, "stratum": sysd.get("stratum"),
        "eps_target": eps_target, "eps_tol": eps_tol,
        "eta_max_Pa_s": eta_max, "risk_tolerance": risk_tol,
        "x_rec": best["x"], "x_interval": cand_interval,
        "pred_eps": best["pred_eps"], "pred_eta_Pa_s": best["pred_eta"],
        "eps_interval80": best["eps_interval80"], "eps_interval95": best["eps_interval95"],
        "eta_interval80": best["eta_interval80"],
        "joint_hit_prob": best["joint_hit_prob"], "hit_prob_eps": best["hit_prob_eps"],
        "hit_prob_eta": best["hit_prob_eta"], "risk_level": risk_level,
        "meets_risk_tolerance": meets_risk, "stability_proxy_ok": stab_ok,
        "feasible_x_intervals": [list(iv) for iv in joint_intervals],
        "eps_feasible_intervals": [list(iv) for iv in eps_intervals],
        "eta_feasible_intervals": [list(iv) for iv in eta_intervals],
        "data_source": {"matched_dataset": str(JOINT.relative_to(ROOT)) if JOINT.exists() else None,
                        "dois": sysd.get("dois"), "viscosity_source_dois": sysd.get("viscosity_source_dois"),
                        "tiers": sysd.get("tiers"), "n_rows": sysd.get("source_rows"),
                        "x_measured_range": [sysd.get("x_measured_min"), sysd.get("x_measured_max")]},
        "applicability_domain": ad or ["binary mixture consistent with matched dataset"],
        "missing_information": missing,
        "stability_proxy": stab,
        "model": {"eps_rule": eps_rule, "eta_model": eta_model, "G": G,
                  "eps_endpoint_sigma_rel": sig_eps_rel,
                  "eps_model_sigma": sd_eps_model, "eps_model_sd_dx_dev": sd_dx,
                  "eta_log_sigma": sd_eta_log, "seed": SEED, "n_mc": n_mc},
        "evidence_grade": "retrospective / model-based; NOT prospective experimental validation",
        "next_experiment": ("measure epsilon(x) and dynamic viscosity at the recommended x and two neighbours"
                            " (same DOI/pair/T), with density for phi; then re-fit model-error prior") if meets_risk
        else ("before any experiment, reduce unmatched uncertainty: endpoint-pure measurement, "
              "viscosity at x≈0.5, or relax constraints; candidate is below the requested risk tolerance"),
    }
    return {
        "status": "OK" if meets_risk and stab_ok else ("BELOW_RISK_TOLERANCE" if not meets_risk else "STABILITY_PROXY_FAIL"),
        "candidate": candidate,
        "pareto_feasible_top": top,
        "system": sysd,
        "feasibility": {"eps_intervals": eps_intervals, "eta_intervals": eta_intervals,
                        "joint_intervals": joint_intervals},
        "note": "binary neutral-solvent mixture only; no salt/ternary extrapolation; no arbitrary weighted score",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec")
    ap.add_argument("--pair")
    ap.add_argument("--T", type=float)
    ap.add_argument("--eps-target", type=float)
    ap.add_argument("--eps-tol", type=float)
    ap.add_argument("--visc-max", type=float)
    ap.add_argument("--xmin", type=float, default=0.10)
    ap.add_argument("--xmax", type=float, default=0.90)
    ap.add_argument("--eps-rule", default="looyenga")
    ap.add_argument("--risk-tolerance", type=float, default=0.20)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.spec:
        spec = load_spec(args.spec)
    else:
        spec = {"pair": args.pair, "T": args.T, "eps_target": args.eps_target,
                "eps_tol": args.eps_tol, "x_min": args.xmin, "x_max": args.xmax,
                "eps_rule": args.eps_rule, "risk_tolerance": args.risk_tolerance}
        if args.visc_max is not None:
            spec["eta_max"] = args.visc_max
    res = design_candidate(spec)
    txt = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
