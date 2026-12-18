#!/usr/bin/env python
"""Where does CRAFT-epsilon's advantage come from?  A 2x2 decomposition.

CRAFT-epsilon's epsilon comes from the SAME Onsager-Kirkwood-Frohlich relation
we use, with two differences: (a) it uses its conformer-ensemble effective
dipole mu_eff (fragment scaling + Boltzmann mean square) instead of our DFT
gas-phase dipole, and (b) it uses eps_inf from xTB atomic polarizabilities
(Clausius-Mossotti) instead of the measured n_D^2.

We plug the four combinations into the same equation on the 77 common
molecules and report MAE, so the advantage can be attributed.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov2"
M3 = OUT / "innov2_m3_craft_epsilon.csv"
EXP = OUT / "innov2_expanded_g_eff.csv"
NA = 6.02214076e23
EPS0 = 8.8541878128e-12
KB = 1.380649e-23
DEB = 3.33564e-30


def eps_g1(mu_D, rho, mw_g, T, einf):
    mu = mu_D * DEB
    N = NA * rho / (mw_g / 1000.0)
    A = N * mu * mu / (9 * EPS0 * KB * T)
    b = einf + A * (einf + 2) ** 2
    return (b + math.sqrt(b * b + 8 * einf * einf)) / 4.0


def main():
    m3 = list(csv.DictReader(open(M3, encoding="utf-8")))
    exp = {r["name"]: r for r in csv.DictReader(open(EXP, encoding="utf-8"))}
    rows = []
    for r in m3:
        if not r["M3_eps"]:
            continue
        e = exp[r["name"]]
        rows.append({
            "name": r["name"], "eps_exp": float(e["epsilon"]),
            "mu_dft": float(e["mu_D_dft"]), "mu_eff": float(r["M3_mu_eff_D"]),
            "einf_nD": float(e["eps_inf"]), "einf_xtb": float(r["M3_eps_inf"]),
            "rho": float(e["density_kg_m3"]), "mw": float(e["mw_g_mol"]),
            "T": float(e["T_K"]), "M3": float(r["M3_eps"]),
        })
    out = {"schema": "innov2.m3_advantage_2x2/v1", "n": len(rows), "cells": {}}
    for mu_name in ("mu_dft", "mu_eff"):
        for einf_name in ("einf_nD", "einf_xtb"):
            p = [eps_g1(r[mu_name], r["rho"], r["mw"], r["T"], r[einf_name]) for r in rows]
            e = np.array(p) - np.array([r["eps_exp"] for r in rows])
            out["cells"]["%s|%s" % (mu_name, einf_name)] = {
                "MAE": float(np.mean(np.abs(e))), "RMSE": float(np.sqrt(np.mean(e ** 2))),
                "bias": float(np.mean(e))}
    out["reference_M3"] = float(np.mean([abs(r["M3"] - r["eps_exp"]) for r in rows]))
    (OUT / "innov2_m3_advantage_2x2.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    for k, v in out["cells"].items():
        print("%-24s MAE=%.4f" % (k, v["MAE"]))
    print("M3 reference:", round(out["reference_M3"], 4))


if __name__ == "__main__":
    main()
