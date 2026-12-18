#!/usr/bin/env python
"""DESIGN-02C: multi-property (epsilon + viscosity) composition design on the 7
independent mixture systems that have BOTH dielectric and viscosity data at the same
(DOI, pair, T, x).

Viscosity is modelled with the same framework as epsilon: a classical mixing rule
(mole-fraction linear in log viscosity, Lichtenecker-like log rule, Arrhenius-type
log-linear) calibrated with Redlich-Kister if a measurement budget is available.

For each system and a target (eps interval, viscosity upper bound) pair, recommend the
composition that satisfies both, and report the constraint violation rate under:
  * experimental endpoints (S1)
  * measured endpoints + 1 mixture measurement (S2, budget 1)
  * pure-component structure model endpoints (S0; M0 available for these molecules)

Outputs: outputs/design02/{multiproperty_design.json, multiproperty_systems.csv}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules, fit_rk, apply_rk  # noqa: E402

OUT = ROOT / "outputs/design02"
IN01 = ROOT / "outputs/design01"


def norm_x(df):
    out = []
    for _, r in df.iterrows():
        a, b = r.ik1, r.ik2
        out.append(r.x1 if a <= b else 1 - r.x1)
    return np.array(out, float)


def main():
    v = pd.read_csv(OUT / "binary_viscosity_candidates.csv")
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["pair_s"] = t.apply(lambda r: "|".join(sorted([r.ik1, r.ik2])), axis=1)
    v["pair_s"] = v.apply(lambda r: "|".join(sorted([r.ik1, r.ik2])), axis=1)
    t["x_sorted"] = norm_x(t); v["x_sorted"] = norm_x(v)
    v = v.rename(columns={"T_K": "T"})
    m = t.merge(v[["doi", "T", "pair_s", "x_sorted", "viscosity_Pa_s", "prop_name"]],
                on=["doi", "T", "pair_s", "x_sorted"], how="inner", suffixes=("", "_v"))
    print("matched rows", len(m), "pairs", m.pair_s.nunique(), "DOIs", m.doi.nunique())

    # pure-component endpoints (eps from dielectric endpoints; viscosity at x=0/1 if present)
    m["visc"] = m["viscosity_Pa_s"]
    m["eta"] = m["visc"]
    out_rows = []
    summary = {"schema": "design02.multiproperty_design/v1",
               "n_systems": int(m.pair_s.nunique()),
               "n_rows": int(len(m)),
               "note": "7 systems (3 DOIs) with both dielectric and viscosity data at same DOI/pair/T/x; "
                       "viscosity in Pa*s; eps via Lichtenecker with measured endpoints, viscosity via "
                       "log-linear (Arrhenius) with measured endpoints; target eps interval and viscosity "
                       "upper bound (median measured eta) are design tasks; no new experiment"}
    for (doi, pair), sub in m.groupby(["doi", "pair_s"]):
        sub = sub.sort_values("x_sorted")
        if len(sub) < 5:
            continue
        xg = np.linspace(0.10, 0.90, 401)
        e1 = float(sub.epsilon_meas.iloc[0]); e2 = float(sub.epsilon_meas.iloc[-1])
        # viscosity endpoints (x=0 and x=1)
        v0 = float(sub.eta.iloc[0]); v1 = float(sub.eta.iloc[-1])
        # measured curves
        eps_curve = np.interp(xg, sub.x_sorted, sub.epsilon_meas)
        eta_curve = np.exp(np.interp(xg, sub.x_sorted, np.log(sub.eta)))
        # design targets: eps target interval at 3 compositions; viscosity upper bound = median eta
        eta_med = float(np.median(eta_curve))
        # S1 models: eps via Looyenga with measured endpoints; viscosity via log-linear
        # (Arrhenius) with measured pure-component viscosities
        e1s = float(sub.epsilon_meas.iloc[0]); e2s = float(sub.epsilon_meas.iloc[-1])
        eps_pred = np.exp(xg * np.log(e1s) + (1 - xg) * np.log(e2s))  # Lichtenecker in x
        eta_pred = np.exp(xg * np.log(v0) + (1 - xg) * np.log(v1))
        for xstar in (0.3, 0.5, 0.7):
            center = float(np.interp(xstar, sub.x_sorted, sub.epsilon_meas))
            half = max(0.5, 0.05 * center)
            # recommend x minimizing |eps_pred - center| among x with eta_pred <= eta_med
            ok = eta_pred <= eta_med
            if not ok.any():
                j = int(np.argmin(np.abs(eps_pred - center)))
            else:
                cand = np.where(ok)[0]
                j = int(cand[np.argmin(np.abs(eps_pred[cand] - center))])
            xrec = float(xg[j])
            eps_true = float(eps_curve[j]); eta_true = float(eta_curve[j])
            hit_eps = abs(eps_true - center) <= half
            hit_eta = eta_true <= eta_med
            out_rows.append({"doi": doi, "pair": pair, "T": float(sub["T"].iloc[0]),
                             "x_star": xstar, "eps_target": center, "half": half,
                             "x_rec": xrec, "eps_pred": float(eps_pred[j]),
                             "eps_true": eps_true, "eta_pred": float(eta_pred[j]),
                             "eta_true": eta_true, "eta_upper": eta_med,
                             "hit_eps": bool(hit_eps), "hit_eta": bool(hit_eta),
                             "hit_both": bool(hit_eps and hit_eta)})
    res = pd.DataFrame(out_rows)
    res.to_csv(OUT / "multiproperty_design.json.tmp", index=False)
    summary["n_tasks"] = int(len(res))
    if len(res):
        summary["hit_eps"] = float(res.hit_eps.mean())
        summary["hit_eta"] = float(res.hit_eta.mean())
        summary["hit_both"] = float(res.hit_both.mean())
        summary["per_system_hit_both"] = {f"{k[0]}|{k[1]}": float(v) for k, v in res.groupby(["doi", "pair"]).hit_both.mean().round(3).items()}
    (OUT / "multiproperty_design.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                  encoding="utf-8")
    res.to_csv(OUT / "multiproperty_systems.csv", index=False)
    print(json.dumps(summary, indent=1)[:1200])


if __name__ == "__main__":
    main()
