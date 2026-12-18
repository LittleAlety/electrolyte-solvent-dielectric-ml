#!/usr/bin/env python
"""INNOVATION-2 round 3b: fair comparison on the common 77 molecules where
CRAFT-epsilon is in domain (methanol and dichloromethane are excluded by the
model's own domain check, <2 carbons).

M3 (CRAFT-epsilon) is a pure-structure model (SMILES -> xtb conformers), so it
competes with M0/M1 (deployment scenario) rather than M2/M4 (conditional, which
use experimental density and refractive index).  We report both comparisons.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import epsilon_from_g  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
M3 = OUT / "innov2_m3_craft_epsilon.csv"


def rdkit_desc(smiles):
    names = ["MolWt", "TPSA", "HBD", "HBA", "RotB", "Rings", "AromRings",
             "Fsp3", "LogP", "HeavyAtoms"]
    X = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        X.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                  rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                  rdMolDescriptors.CalcNumRotatableBonds(m),
                  rdMolDescriptors.CalcNumRings(m),
                  rdMolDescriptors.CalcNumAromaticRings(m),
                  rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                  m.GetNumHeavyAtoms()])
    return np.array(X, float)


def ridge_loocv(X, y, alpha=1.0, clip=False):
    n = len(y)
    preds = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu, sd = Xt.mean(0), Xt.std(0); sd[sd == 0] = 1.0
        Z, Zi = (Xt - mu) / sd, (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        Ai = np.hstack([np.ones((1, 1)), Zi[None, :]])
        reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        p = float((Ai @ w).ravel()[0])
        preds[i] = min(max(p, yt.min()), yt.max()) if clip else p
    return preds


def met(y, p):
    e = np.asarray(p, float) - np.asarray(y, float)
    return {"n": int(len(y)), "MAE": float(np.mean(np.abs(e))),
            "RMSE": float(np.sqrt(np.mean(e ** 2))), "bias": float(np.mean(e))}


def pdelta(y, a, b):
    ea = np.abs(np.asarray(a) - y); eb = np.abs(np.asarray(b) - y)
    d = ea - eb
    rng = np.random.default_rng(20261216)
    draws = rng.choice(d, size=(4000, len(d)), replace=True).mean(1)
    return {"mean_delta": float(d.mean()),
            "ci95": [float(np.quantile(draws, .025)), float(np.quantile(draws, .975))],
            "n_better": int((d < 0).sum()), "n": int(len(d))}


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    m3 = pd.read_csv(M3)
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.merge(m3[["name", "M3_eps", "M3_eps_inf", "M3_mu_eff_D", "M3_class"]],
                    on="name", how="left")
    common = exp[exp.M3_eps.notna()].reset_index(drop=True)
    n = len(common)
    print("common n =", n, "excluded:", sorted(set(exp.name) - set(common.name)))

    Xs = rdkit_desc(common.smiles.tolist())
    T = common.T_K.to_numpy(float); y = common.epsilon.to_numpy(float)
    mu = common.mu_D_dft.to_numpy(float); gap = common.gap.to_numpy(float)
    rho = common.density_kg_m3.to_numpy(float); mw = common.mw_g_mol.to_numpy(float)
    einf = common.eps_inf.to_numpy(float); g = common.g_eff.to_numpy(float)

    X0 = np.hstack([Xs, T[:, None]])
    X1 = np.hstack([Xs, T[:, None], mu[:, None], gap[:, None]])
    p = {}
    p["M0"] = ridge_loocv(X0, y)
    p["M1"] = ridge_loocv(X1, y)
    p["M2"] = np.array([epsilon_from_g(1.0, mu[i], rho[i], mw[i] / 1000, T[i], einf[i])
                        for i in range(n)])
    logg = np.log(np.maximum(g, 1e-9))
    plog = ridge_loocv(X1, logg, clip=True)
    p["M4"] = np.array([epsilon_from_g(math.exp(plog[i]), mu[i], rho[i],
                                       mw[i] / 1000, T[i], einf[i]) for i in range(n)])
    p["M3_CRAFT"] = common.M3_eps.to_numpy(float)

    res = {k: met(y, v) for k, v in p.items()}
    res["delta_M3_vs_M0"] = pdelta(y, p["M3_CRAFT"], p["M0"])
    res["delta_M3_vs_M1"] = pdelta(y, p["M3_CRAFT"], p["M1"])
    res["delta_M3_vs_M2"] = pdelta(y, p["M3_CRAFT"], p["M2"])
    res["delta_M3_vs_M4"] = pdelta(y, p["M3_CRAFT"], p["M4"])
    res["delta_M0_vs_M3"] = pdelta(y, p["M0"], p["M3_CRAFT"])

    out = {"schema": "innov2.m3_common77/v1", "n": n,
           "excluded": sorted(set(exp.name) - set(common.name)),
           "scenario": "M3 is pure-structure (SMILES->xtb conformers); M0/M1 also structure-only; M2/M4 use experimental rho and n_D",
           "models": res,
           "m3_metrics": met(y, p["M3_CRAFT"])}
    (OUT / "innov2_m3_common77.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("delta")}, indent=1))
    print("delta M3-M0:", res["delta_M3_vs_M0"])
    print("delta M3-M1:", res["delta_M3_vs_M1"])
    print("delta M3-M2:", res["delta_M3_vs_M2"])
    print("delta M3-M4:", res["delta_M3_vs_M4"])


if __name__ == "__main__":
    main()
