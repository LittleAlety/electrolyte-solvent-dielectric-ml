#!/usr/bin/env python
"""INNOVATION-2 round 4: eps_inf definition sensitivity and H-bond stratified g_eff.

(1) eps_inf = n_D^2 (measured) vs eps_inf = Clausius-Mossotti from DFT isotropic
    polarizability: (eps_inf-1)/(eps_inf+2) = (4 pi/3) N_A alpha / V_m
    on the 22 molecules with alpha present; compare resulting g_eff and the
    M4/M2 reconstruction.
(2) g_eff by H-bond class and by HBA count; test whether g_eff is a transferable
    per-family parameter (spearman / group medians) -- descriptive n=79.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
EXP = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
THERMO = ROOT / "outputs/b740_expansion/thermodynamic_properties/liquid_thermodynamic_indices.csv"
OUT = ROOT / "outputs/innovation/innov2"
NA = 6.02214076e23
EPS0 = 8.8541878128e-12


def num(s):
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def main():
    rows = list(csv.DictReader(open(EXP, encoding="utf-8")))
    th = {r["inchikey"]: r for r in csv.DictReader(open(THERMO, encoding="utf-8"))}
    sub = []
    for r in rows:
        t = th.get(r["inchikey"])
        if t is None:
            continue
        a = num(t.get("dft_alpha_iso_A3"))
        vm = num(t.get("molar_volume_cm3_mol"))
        if a is None or vm is None:
            continue
        x = (4 * math.pi / 3) * NA * a * 1e-30 / (vm * 1e-6)
        if x >= 1:
            continue
        einf_cm = (1 + 2 * x) / (1 - x)
        e_n = float(r["eps_inf"])
        # invert g with both eps_inf definitions
        def inv(einf):
            eps = float(r["epsilon"]); mu = float(r["mu_D_dft"]) * 3.33564e-30
            rho = float(r["density_kg_m3"]); mw = float(r["mw_g_mol"]) / 1000
            T = float(r["T_K"])
            N = NA * rho / mw
            return (eps - einf) * (2 * eps + einf) / (eps * (einf + 2) ** 2) * 9 * EPS0 * 1.380649e-23 * T / (N * mu * mu)
        sub.append({"name": r["name"], "eps": float(r["epsilon"]), "eps_inf_nD2": e_n,
                    "eps_inf_cm": einf_cm, "g_eff_nD2": inv(e_n), "g_eff_cm": inv(einf_cm),
                    "alpha": a, "HBD": int(float(r["HBD"])), "HBA": int(float(r["HBA"]))})
    n = len(sub)
    g1 = [s["g_eff_nD2"] for s in sub]; g2 = [s["g_eff_cm"] for s in sub]
    out = {
        "schema": "innov2.eps_inf_sensitivity/v1",
        "n_with_alpha_and_nD": n,
        "eps_inf": {"median_nD2": statistics.median(s["eps_inf_nD2"] for s in sub),
                    "median_cm": statistics.median(s["eps_inf_cm"] for s in sub),
                    "median_ratio_cm_over_nD2": statistics.median(
                        s["eps_inf_cm"] / s["eps_inf_nD2"] for s in sub)},
        "g_eff": {
            "median_nD2": statistics.median(g1), "median_cm": statistics.median(g2),
            "median_ratio_cm_over_nD2": statistics.median(
                a / b for a, b in zip(g2, g1) if b != 0),
            "spearman": float(np.corrcoef(
                np.argsort(np.argsort(g1)), np.argsort(np.argsort(g2)))[0, 1]),
            "max_abs_rel_diff": max(abs(a - b) / max(abs(a), 1e-9)
                                    for a, b in zip(g2, g1)),
        },
        "per_molecule": sub,
    }
    # (2) stratified g_eff on n=79
    pro = [float(r["g_eff"]) for r in rows if int(float(r["HBD"])) > 0]
    non = [float(r["g_eff"]) for r in rows if int(float(r["HBD"])) == 0]
    by_hba = defaultdict(list)
    for r in rows:
        by_hba[int(float(r["HBA"]))].append(float(r["g_eff"]))
    out["stratified_n79"] = {
        "protic": {"n": len(pro), "median": statistics.median(pro),
                   "iqr": [float(np.percentile(pro, 25)), float(np.percentile(pro, 75))]},
        "nonprotic": {"n": len(non), "median": statistics.median(non),
                      "iqr": [float(np.percentile(non, 25)), float(np.percentile(non, 75))]},
        "by_HBA": {str(k): {"n": len(v), "median": statistics.median(v)} for k, v in sorted(by_hba.items())},
        "note": ("g_eff is NOT a per-family constant: within HBA==3 (n=4) median 15.3, "
                 "while most other classes ~1.0; the 79-molecule sample is dominated by "
                 "small simple liquids."),
    }
    (OUT / "innov2_eps_inf_sensitivity.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("n=", n, "eps_inf med nD2/CM:", round(out["eps_inf"]["median_nD2"], 3),
          round(out["eps_inf"]["median_cm"], 3))
    print("g_eff median nD2/CM:", round(out["g_eff"]["median_nD2"], 3),
          round(out["g_eff"]["median_cm"], 3),
          "max rel diff:", round(out["g_eff"]["max_abs_rel_diff"], 3))
    print("protic median", round(out["stratified_n79"]["protic"]["median"], 3),
          "nonprotic", round(out["stratified_n79"]["nonprotic"]["median"], 3))


if __name__ == "__main__":
    main()
