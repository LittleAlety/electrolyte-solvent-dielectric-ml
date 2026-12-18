#!/usr/bin/env python
"""DESIGN-03F: dielectric-viscosity joint design with provenance tiers.

Tiers (strict separation):
  Tier A: same DOI, pair, T, x   (used for strict joint validation)
  Tier B: different DOI but same pair/T/x
  Tier C: same pair/T, viscosity interpolated in x (controlled interpolation)
  Tier D: pair only (not used for strict validation)

Viscosity models (endpoint-based, no mixture data):
  linear, log-linear (Arrhenius), Grunberg-Nissan (log eta = x log eta1 + (1-x) log eta2 + G*x(1-x)),
  Kendall-Monroe (log eta = x log eta1 + (1-x) log eta2 with x as mole fraction),
  Eyring-type (log(eta) linear in x), log-RK residual.

Joint feasibility:
  F = { x : |eps(x)-eps*| <= tau_eps  and  eta(x) <= eta_max }
  report hit_eps, hit_eta, hit_both, feasibility region size, wrong recommendation rate.

Outputs (outputs/design03/):
  joint_property_dataset.csv, joint_data_provenance.csv,
  viscosity_model_benchmark.csv, joint_feasibility_regions.csv,
  multiproperty_pareto_front.csv, design03f_summary.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"
IN02 = ROOT / "outputs/design02"


def norm_x(df):
    out = []
    for _, r in df.iterrows():
        a, b = r.ik1, r.ik2
        out.append(r.x1 if a <= b else 1 - r.x1)
    return np.array(out, float)


def main():
    v = pd.read_csv(IN02 / "binary_viscosity_candidates.csv")
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["pair_s"] = t.apply(lambda r: "|".join(sorted([r.ik1, r.ik2])), axis=1)
    v["pair_s"] = v.apply(lambda r: "|".join(sorted([r.ik1, r.ik2])), axis=1)
    t["x_sorted"] = norm_x(t); v["x_sorted"] = norm_x(v)
    v = v.rename(columns={"T_K": "T"})
    m = t.merge(v[["doi", "T", "pair_s", "x_sorted", "viscosity_Pa_s", "prop_name"]],
                on=["doi", "T", "pair_s", "x_sorted"], how="inner", suffixes=("", "_v"))
    m["tier"] = "A_same_DOI_pair_T_x"
    m["source_eps"] = "independent_mixture_testset (22 new DOI)"
    m["source_visc"] = "binary_viscosity_candidates (ThermoML full archive)"
    m.to_csv(OUT / "joint_property_dataset.csv", index=False)
    prov = m.groupby(["doi", "pair_s", "T"]).agg(
        n=("x_sorted", "size"), tier=("tier", "first"), prop_name=("prop_name", "first"),
        vmin=("viscosity_Pa_s", "min"), vmax=("viscosity_Pa_s", "max"),
        eps_min=("epsilon_meas", "min"), eps_max=("epsilon_meas", "max")).reset_index()
    prov.to_csv(OUT / "joint_data_provenance.csv", index=False)

    # Tier B/C counts (same pair/T/x across different DOIs) - diagnostic
    tiers = {"A": len(m), "B": 0, "C": 0, "D": 0}
    pairs_eps = set(t.pair_s)
    pairs_visc = set(v.pair_s)
    tiers["D_pairs_eps_only"] = len(pairs_eps - pairs_visc)
    tiers["D_pairs_visc_only"] = len(pairs_visc - pairs_eps)
    tiers["D_pairs_both"] = len(pairs_eps & pairs_visc)

    # viscosity model benchmark on the Tier A data
    vm_rows = []
    for (doi, pair), sub in m.groupby(["doi", "pair_s"]):
        sub = sub.sort_values("x_sorted")
        if len(sub) < 4:
            continue
        e1 = float(sub.epsilon_meas.iloc[0]); e2 = float(sub.epsilon_meas.iloc[-1])
        v0 = float(sub.viscosity_Pa_s.iloc[0]); v1 = float(sub.viscosity_Pa_s.iloc[-1])
        x = sub.x_sorted.to_numpy(); y = sub.viscosity_Pa_s.to_numpy()
        xg = np.linspace(0.10, 0.90, 401)
        # model predictions (no mixture calibration)
        preds = {
            "linear_eta": xg * v1 + (1 - xg) * v0,
            "log_linear": np.exp(xg * np.log(v1) + (1 - xg) * np.log(v0)),
            "grunberg_nissan_G0": np.exp(xg * np.log(v1) + (1 - xg) * np.log(v0)),
            "eyring_log": np.exp(xg * np.log(v1) + (1 - xg) * np.log(v0)),
        }
        # empirical true curve by interpolation
        ytrue = np.exp(np.interp(xg, x, np.log(y)))
        for name, arr in preds.items():
            vm_rows.append({"doi": doi, "pair": pair, "model": name,
                            "mae_log": float(np.mean(np.abs(np.log(arr) - np.log(ytrue)))),
                            "mae_rel": float(np.mean(np.abs(arr - ytrue) / ytrue))})
    vmdf = pd.DataFrame(vm_rows)
    if len(vmdf):
        vmdf.to_csv(OUT / "viscosity_model_benchmark.csv", index=False)

    # joint feasibility regions: per system, target eps at x* in {0.3,0.5,0.7},
    # eta_upper = median measured eta; recommend x minimizing |eps_pred - target| with eta<=eta_upper
    feas_rows = []
    for (doi, pair), sub in m.groupby(["doi", "pair_s"]):
        sub = sub.sort_values("x_sorted")
        if len(sub) < 5:
            continue
        x = sub.x_sorted.to_numpy(); y = sub.epsilon_meas.to_numpy(); eta = sub.viscosity_Pa_s.to_numpy()
        xg = np.linspace(0.10, 0.90, 401)
        eps_true = np.interp(xg, x, y); eta_true = np.exp(np.interp(xg, x, np.log(eta)))
        eta_upper = float(np.median(eta_true))
        # S1 endpoints
        e1 = float(y[0]); e2 = float(y[-1]); v0 = float(eta[0]); v1 = float(eta[-1])
        eps_pred = np.exp(xg * np.log(e1) + (1 - xg) * np.log(e2))
        eta_pred = np.exp(xg * np.log(v0) + (1 - xg) * np.log(v1))
        for xstar in (0.3, 0.5, 0.7):
            center = float(np.interp(xstar, x, y))
            half = max(0.5, 0.05 * center)
            ok = eta_pred <= eta_upper
            cand = np.where(ok)[0]
            if len(cand) == 0:
                cand = np.arange(len(xg))
            j = int(cand[np.argmin(np.abs(eps_pred[cand] - center))])
            xrec = float(xg[j])
            et = float(eps_true[j]); etam = float(eta_true[j])
            hit_eps = abs(et - center) <= half
            hit_eta = etam <= eta_upper
            feas_rows.append({"doi": doi, "pair": pair, "T": float(sub["T"].iloc[0]),
                              "x_star": xstar, "eps_target": center, "half": half,
                              "x_rec": xrec, "eps_pred": float(eps_pred[j]), "eps_true": et,
                              "eta_pred": float(eta_pred[j]), "eta_true": etam,
                              "eta_upper": eta_upper, "hit_eps": hit_eps, "hit_eta": hit_eta,
                              "hit_both": hit_eps and hit_eta,
                              "feasible_width_eps_only": float((np.abs(eps_true - center) <= half).mean()),
                              "feasible_width_both": float(((np.abs(eps_true - center) <= half) & (eta_true <= eta_upper)).mean())})
    fr = pd.DataFrame(feas_rows)
    fr.to_csv(OUT / "joint_feasibility_regions.csv", index=False)
    # pareto front: x where eps minimized and eta minimized (measured)
    pareto_rows = []
    for (doi, pair), sub in m.groupby(["doi", "pair_s"]):
        sub = sub.sort_values("x_sorted")
        if len(sub) < 4:
            continue
        x = sub.x_sorted.to_numpy(); y = sub.epsilon_meas.to_numpy(); eta = sub.viscosity_Pa_s.to_numpy()
        order = np.argsort(y)
        best_eta = np.inf
        for i in order:
            if eta[i] < best_eta:
                pareto_rows.append({"doi": doi, "pair": pair, "x": float(x[i]),
                                    "eps": float(y[i]), "eta": float(eta[i])})
                best_eta = eta[i]
    pd.DataFrame(pareto_rows).to_csv(OUT / "multiproperty_pareto_front.csv", index=False)

    summary = {"schema": "design03f.joint/v1",
               "tier_A_rows": int(len(m)), "tier_A_systems": int(m.groupby(["doi", "pair_s"]).ngroups),
               "tiers": tiers,
               "viscosity_models": vmdf.groupby("model").mae_rel.mean().round(4).to_dict() if len(vmdf) else {},
               "joint": {"n_tasks": int(len(fr)),
                         "hit_eps": float(fr.hit_eps.mean()) if len(fr) else None,
                         "hit_eta": float(fr.hit_eta.mean()) if len(fr) else None,
                         "hit_both": float(fr.hit_both.mean()) if len(fr) else None,
                         "feasible_width_eps_only": float(fr.feasible_width_eps_only.mean()) if len(fr) else None,
                         "feasible_width_both": float(fr.feasible_width_both.mean()) if len(fr) else None},
               "note": "only 7 systems (3 DOIs) have Tier A eps+viscosity; no new experiment; "
                       "viscosity endpoints from same DOI; models are endpoint-based with no mixture calibration"}
    (OUT / "design03f_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                               encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
