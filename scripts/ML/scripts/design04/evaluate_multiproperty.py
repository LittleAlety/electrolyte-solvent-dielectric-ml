#!/usr/bin/env python
"""DESIGN-04G evaluation: joint epsilon-viscosity inverse design on matched test systems.

Uses the multiproperty design program (Looyenga epsilon + Arrhenius viscosity,
pure endpoints only) and evaluates retrospectively on the matched dielectric+viscosity
systems (Tier A/B, same DOI/pair/T).  Targets are defined from the measured curves
(retrospective task definition, NOT prospective validation):
  x* in {0.3, 0.5, 0.7} nearest measured interior point;
  epsilon target = measured epsilon at x*; half-width = max(tier, 5% of target),
  tier in {0.5,1.0,2.0}; viscosity cap = measured viscosity at x* x 1.25;
  allowed x in [0.10, 0.90].
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design04/multiproperty"
OUT.mkdir(parents=True, exist_ok=True)
JOINT = ROOT / "outputs/design04/viscosity/joint_property_dataset.csv"
sys.path.insert(0, str(ROOT / "scripts/design04"))
import multiproperty_design as mpd  # noqa: E402


def main():
    d = pd.read_csv(JOINT)
    d = d[d.tier.isin(["A", "B"])].copy()
    d["system_key"] = d.doi.astype(str) + "|" + d.pair_key.astype(str) + "|" + d["T"].astype(str)
    rows = []
    for sk, g in d.groupby("system_key"):
        g = g.sort_values("x_a").drop_duplicates("x_a")
        if len(g) < 4:
            continue
        e1, e2 = float(g.eps_a.iloc[0]), float(g.eps_b.iloc[0])
        eta1, eta2 = float(g.eta_a_pure_Pa_s.iloc[0]), float(g.eta_b_pure_Pa_s.iloc[0])
        if not (np.isfinite(e1) and np.isfinite(e2) and np.isfinite(eta1) and np.isfinite(eta2)):
            continue
        if e1 <= 1 or e2 <= 1 or eta1 <= 0 or eta2 <= 0:
            continue
        pair = str(g.pair_key.iloc[0]); T = float(g["T"].iloc[0]); doi = str(g.doi.iloc[0])
        strat = str(g.stratum.iloc[0])
        try:
            eps_interp = PchipInterpolator(g.x_a, g.epsilon_meas, extrapolate=False)
            eta_interp = PchipInterpolator(g.x_a, g.viscosity_Pa_s, extrapolate=False)
        except Exception:
            continue
        interior = g[(g.x_a >= 0.05) & (g.x_a <= 0.95)]
        if len(interior) < 2:
            continue
        xs = interior.x_a.to_numpy()
        seen = set()
        for xstar in (0.3, 0.5, 0.7):
            i = int(np.argmin(np.abs(xs - xstar)))
            xm = float(xs[i])
            if round(xm, 4) in seen:
                continue
            seen.add(round(xm, 4))
            et = float(eps_interp(xm)); eta_t = float(eta_interp(xm))
            if not np.isfinite(et) or not np.isfinite(eta_t):
                continue
            for tier in (0.5, 1.0, 2.0):
                half = max(tier, 0.05 * et)
                cap = 1.25 * eta_t
                spec = {"pair": pair, "T": T, "eps_target": et, "eps_tol": half,
                        "eta_max": cap, "x_min": 0.10, "x_max": 0.90,
                        "eps_rule": "looyenga", "risk_tolerance": 0.20}
                # deterministic point-prediction feasible interval (no MC) for x_rec:
                lo_x = max(0.10, float(g.x_a.min())); hi_x = min(0.90, float(g.x_a.max()))
                xg = np.linspace(lo_x, hi_x, 1201)
                phi_int = PchipInterpolator(g.x_a, g.phi_a, extrapolate=False)
                phi_x = np.clip(phi_int(xg), 0.0, 1.0)
                ep = mpd.eps_mix("looyenga", xg, e1, e2, phi_x)
                eta = mpd.eta_arrhenius(xg, eta1, eta2, 0.0)
                ok = (np.abs(ep - et) <= half) & (eta <= cap)
                if not ok.any():
                    rec = {"system_key": sk, "doi": doi, "pair": pair, "T": T, "stratum": strat,
                           "x_star": xm, "eps_target": et, "half_width": half, "eta_cap": cap,
                           "tier": tier, "status": "NO_FEASIBLE_COMPOSITION", "x_rec": np.nan,
                           "hit_eps": False, "hit_eta": False, "hit_both": False}
                    rows.append(rec)
                    continue
                xfeas = xg[ok]
                # pick feasible x closest to target center
                j = int(np.argmin(np.abs(ep[ok] - et)))
                xrec = float(xfeas[j])
                eps_meas = float(eps_interp(xrec)); eta_meas = float(eta_interp(xrec))
                hit_eps = abs(eps_meas - et) <= half
                hit_eta = eta_meas <= cap
                rec = {"system_key": sk, "doi": doi, "pair": pair, "T": T, "stratum": strat,
                       "x_star": xm, "eps_target": et, "half_width": half, "eta_cap": cap,
                       "tier": tier, "status": "OK",
                       "x_rec": xrec, "x_interval": [float(xfeas.min()), float(xfeas.max())],
                       "pred_eps": float(np.interp(xrec, xg, ep)),
                       "pred_eta": float(np.interp(xrec, xg, eta)),
                       "eps_meas_at_xrec": eps_meas, "eta_meas_at_xrec": eta_meas,
                       "abs_eps_err": abs(eps_meas - et),
                       "hit_eps": bool(hit_eps), "hit_eta": bool(hit_eta),
                       "hit_both": bool(hit_eps and hit_eta)}
                rows.append(rec)
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "joint_design_eval.csv", index=False)
    summ = []
    for key in [("ALL", res)]:
        pass
    def summarize(name, sub):
        ok = sub[sub.status == "OK"]
        return {"group": name, "n_tasks": int(len(sub)), "n_systems": int(sub.system_key.nunique()),
                "n_ok": int(len(ok)), "unreachable_frac": float((sub.status != "OK").mean()),
                "hit_eps": float(ok.hit_eps.mean()) if len(ok) else None,
                "hit_eta": float(ok.hit_eta.mean()) if len(ok) else None,
                "hit_both": float(ok.hit_both.mean()) if len(ok) else None,
                "median_feasible_width": float(ok.apply(lambda r: r["x_interval"][1] - r["x_interval"][0], axis=1).median()) if len(ok) else None}
    summ.append(summarize("ALL", res))
    for s, g in res.groupby("stratum"):
        summ.append(summarize(s, g))
    for t, g in res.groupby("tier"):
        summ.append(summarize(f"tier_{t}", g))
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "joint_design_summary.csv", index=False)
    summary = {
        "schema": "design04g.multiproperty_eval/v1",
        "n_systems_total": int(res.system_key.nunique()),
        "n_tasks": int(len(res)),
        "by_stratum": summ.to_dict(orient="records"),
        "note": "retrospective evaluation on matched Tier A/B systems; endpoints only used by the "
                "model (Looyenga epsilon + Arrhenius viscosity, ideal-volume phi fallback); "
                "targets/viscosity caps are constructed from measured curves; NOT prospective validation",
        "D3_G6_context": "DESIGN-03 had 7 (DOI,pair) systems / 21 tasks / joint hit 0.095; "
                         "DESIGN-04 matched Tier A/B has 24 (DOI,pair,T) systems",
    }
    (OUT / "joint_design_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                   encoding="utf-8")
    print(summ.round(3).to_string(index=False))
    print(json.dumps(summary["note"], ensure_ascii=False))


if __name__ == "__main__":
    main()
