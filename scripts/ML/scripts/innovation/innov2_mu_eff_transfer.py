#!/usr/bin/env python
"""INNOVATION-2 round 3c: does replacing the DFT gas-phase dipole with the
xTB conformer-ensemble effective dipole close the gap to CRAFT-epsilon?

On the 77 common molecules:
  M1'  structure + mu_eff(+gap) -> eps (ridge, LOOCV)
  M4'  predict log g_eff(mu_eff) from structure + mu_eff + gap, then invert
       Kirkwood-Frohlich with mu_eff and eps_inf = n_D^2 (our epsilon_inf)
  M4'' same but eps_inf = xTB (CRAFT) -- shows which epsilon_inf matters
  reference: M1 (DFT mu), M4 (DFT mu), M3 (CRAFT)
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import epsilon_from_g  # noqa: E402
from innov2_m3_common77 import ridge_loocv, met, pdelta, rdkit_desc  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
M3 = OUT / "innov2_m3_craft_epsilon.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    m3 = pd.read_csv(M3)
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    d = exp.merge(m3[["name", "M3_eps", "M3_eps_inf", "M3_mu_eff_D", "M3_class"]],
                  on="name", how="left")
    d = d[d.M3_eps.notna()].reset_index(drop=True)
    n = len(d)

    Xs = rdkit_desc(d.smiles.tolist())
    T = d.T_K.to_numpy(float); y = d.epsilon.to_numpy(float)
    mu = d.mu_D_dft.to_numpy(float); mu_eff = d.M3_mu_eff_D.to_numpy(float)
    gap = d.gap.to_numpy(float); rho = d.density_kg_m3.to_numpy(float)
    mw = d.mw_g_mol.to_numpy(float); einf = d.eps_inf.to_numpy(float)
    einf_xtb = d.M3_eps_inf.to_numpy(float)

    # g_eff with mu_eff and einf=n_D^2
    def inv_g(eps, muD, e_inf):
        mu_c = muD * 3.33564e-30
        N = 6.02214076e23 * rho / (mw / 1000.0)
        lhs = (eps - e_inf) * (2 * eps + e_inf) / (eps * (e_inf + 2) ** 2)
        return lhs * 9 * 8.8541878128e-12 * 1.380649e-23 * T / (N * mu_c * mu_c)

    g_eff_mudft = d.g_eff.to_numpy(float)
    g_eff_mueff = np.array([inv_g(y[i], mu_eff[i], einf[i]) for i in range(n)])

    X1 = np.hstack([Xs, T[:, None], mu[:, None], gap[:, None]])
    X1e = np.hstack([Xs, T[:, None], mu_eff[:, None], gap[:, None]])
    X0 = np.hstack([Xs, T[:, None]])

    p = {}
    p["M0"] = ridge_loocv(X0, y)
    p["M1_mu_dft"] = ridge_loocv(X1, y)
    p["M1_mu_eff"] = ridge_loocv(X1e, y)
    for tag, mu_use, g_use, einf_vec, Xg in (
        ("M4_mu_dft_nD2", mu, g_eff_mudft, einf, X1),
        ("M4_mu_eff_nD2", mu_eff, g_eff_mueff, einf, X1e),
    ):
        plog = ridge_loocv(Xg, np.log(np.maximum(g_use, 1e-9)), clip=True)
        p[tag] = np.array([epsilon_from_g(math.exp(plog[i]), mu_use[i], rho[i],
                                          mw[i] / 1000, T[i], einf_vec[i]) for i in range(n)])
    p["M3_CRAFT"] = d.M3_eps.to_numpy(float)

    res = {k: met(y, v) for k, v in p.items()}
    res["delta_mu_eff_M4_vs_M4_dft"] = pdelta(y, p["M4_mu_eff_nD2"], p["M4_mu_dft_nD2"])
    res["delta_M1_mu_eff_vs_mu_dft"] = pdelta(y, p["M1_mu_eff"], p["M1_mu_dft"])
    res["delta_M4_mu_eff_vs_M3"] = pdelta(y, p["M4_mu_eff_nD2"], p["M3_CRAFT"])
    out = {"schema": "innov2.mu_eff_transfer/v1", "n": n,
           "note": ("same 77 common molecules; mu_eff from CRAFT-epsilon xTB conformer "
                    "ensembles; g_eff re-inverted with mu_eff; n_D^2 epsilon_inf (ours)"),
           "g_eff_median_mu_dft": float(np.median(g_eff_mudft)),
           "g_eff_median_mu_eff": float(np.median(g_eff_mueff)),
           "models": res,
           "corr_mu_dft_vs_mu_eff": float(np.corrcoef(mu, mu_eff)[0, 1])}
    (OUT / "innov2_mu_eff_transfer.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    for k, v in p.items():
        print("%-18s MAE=%.4f" % (k, res[k]["MAE"]))
    print("delta M4(mu_eff) vs M4(mu_dft):", res["delta_mu_eff_M4_vs_M4_dft"])
    print("delta M4(mu_eff) vs M3:", res["delta_M4_mu_eff_vs_M3"])
    print("corr mu_dft vs mu_eff:", round(out["corr_mu_dft_vs_mu_eff"], 3))


if __name__ == "__main__":
    main()
