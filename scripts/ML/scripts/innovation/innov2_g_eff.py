#!/usr/bin/env python3
"""INNOVATION-2: polarization decomposition and g_eff inversion (first pass).

Equations (Kirkwood-Frohlich / Onsager form, SI units):

    (eps - einf)(2 eps + einf) / [eps (einf + 2)^2] = N_A rho mu^2 g / (9 M eps0 k T)

with eps_inf = n_D^2 (matched-temperature experimental refractive index), mu the
DFT gas-phase dipole, rho the matched-temperature density, M the molar mass.
The algebraic solution for eps given (rho, mu, T, einf, g) is the positive root
of 2 eps^2 - [einf + C (einf + 2)^2] eps - einf^2 = 0, C = N_A rho mu^2 g / (9 M eps0 k T).

Models on the matched neutral set (all five quantities present; n = 22):
  M0  RDKit structure descriptors -> eps (ridge, LOOCV)
  M1  structure + DFT dipole + DFT polarizability (+ gap) -> eps (ridge, LOOCV)
  M2  physical model with g_eff = 1 (no orientation correlation)
  M4  predict g_eff from descriptors, then reconstruct eps via the equation (LOOCV)
  M3  CRAFT-epsilon: code present but requires xtb conformer records -> NOT RUN here
  M5  MD-enhanced: no matched neutral MD data available -> NOT RUN here

Scenario split:
  * structure/computed-descriptor deployment (M0, M1)
  * conditional deployment with known experimental density + refractive index (M2, M4)
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
THERMO = ROOT / "outputs/b740_expansion/thermodynamic_properties/liquid_thermodynamic_indices.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
OUT = ROOT / "outputs/innovation/innov2"
K_B = 1.380649e-23
EPS0 = 8.8541878128e-12
N_A = 6.02214076e23
DEBYE = 3.33564e-30


def num(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def epsilon_from_g(g, mu_D, rho_kg_m3, M_kg_mol, T, einf):
    """Solve the Kirkwood-Frohlich equation for eps (positive root)."""
    mu = mu_D * DEBYE
    N = N_A * rho_kg_m3 / M_kg_mol
    C = N * mu * mu * g / (9 * EPS0 * K_B * T)
    B = einf + C * (einf + 2) ** 2
    return (B + math.sqrt(B * B + 8 * einf * einf)) / 4.0


def invert_g(eps, mu_D, rho_kg_m3, M_kg_mol, T, einf):
    """Invert the Kirkwood-Frohlich relation for the effective correlation g."""
    mu = mu_D * DEBYE
    N = N_A * rho_kg_m3 / M_kg_mol
    lhs = (eps - einf) * (2 * eps + einf) / (eps * (einf + 2) ** 2)
    return lhs * 9 * EPS0 * K_B * T / (N * mu * mu)


def self_test():
    for g in (0.1, 1.0, 2.5):
        for mu_D in (0.5, 2.0, 3.5):
            for eps0 in (2.0, 30.0, 80.0):
                eps = epsilon_from_g(g, mu_D, 900.0, 0.09, 298.15, eps0)
                back = invert_g(eps, mu_D, 900.0, 0.09, 298.15, eps0)
                assert abs(back - g) < 1e-9 * max(1.0, abs(g)), (g, mu_D, eps0, back)


def load():
    thermo = {r["inchikey"]: r for r in csv.DictReader(open(THERMO, encoding="utf-8"))}
    dft = {r["inchikey"]: r for r in csv.DictReader(open(DFT, encoding="utf-8"))}
    smiles = {}
    for r in csv.DictReader(open(DIEL, encoding="utf-8")):
        if r.get("smiles"):
            smiles[r["inchikey"]] = r["smiles"]
    rows = []
    for ik, t in thermo.items():
        d = dft.get(ik)
        if d is None:
            continue
        rec = {
            "ik": ik, "name": t["name"], "T": num(t["matched_T_K"]),
            "eps": num(t["epsilon_at_matched_T"]), "n_D": num(t["n_D"]),
            "rho": num(t["density_kg_m3"]),
            "alpha_dft": num(t["dft_alpha_iso_A3"]),
            "mu_D": num(d.get("dft_dipole_D")),
            "gap": num(d.get("dft_homo_lumo_gap_ev")),
            "mw": num(t["mw_g_mol"]),
            "smiles": smiles.get(ik),
        }
        if all(rec[k] is not None for k in ("T", "eps", "n_D", "rho", "mu_D", "mw")):
            rows.append(rec)
    return rows


def polar_only(rows, mu_min=0.2):
    """g_eff is identifiable only when the molecule has a dipole (mu=0 -> 0/0)."""
    return [r for r in rows if abs(r["mu_D"]) >= mu_min]


def rdkit_descriptors(rows):
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
    names = ["MolWt", "TPSA", "HBD", "HBA", "RotB", "Rings", "AromRings",
             "Fsp3", "LogP", "HeavyAtoms"]
    X = []
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"]) if r.get("smiles") else None
        if m is None:
            raise SystemExit("missing smiles for %s" % r["name"])
        X.append([
            Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
            rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
            rdMolDescriptors.CalcNumRotatableBonds(m),
            rdMolDescriptors.CalcNumRings(m),
            rdMolDescriptors.CalcNumAromaticRings(m),
            rdMolDescriptors.CalcFractionCSP3(m),
            Crippen.MolLogP(m), m.GetNumHeavyAtoms(),
        ])
    return names, np.array(X, dtype=float)


def ridge_loocv(X, y, alpha=1.0):
    """Leave-one-out ridge predictions (standardized features, intercept)."""
    n, p = X.shape
    preds = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool)
        tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu = Xt.mean(0)
        sd = Xt.std(0)
        sd[sd == 0] = 1.0
        Z = (Xt - mu) / sd
        Zi = (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        Ai = np.hstack([np.ones((1, 1)), Zi[None, :]])
        reg = np.eye(A.shape[1]) * alpha
        reg[0, 0] = 0.0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        preds[i] = float((Ai @ w).ravel()[0])
    return preds


def metrics(y, pred):
    e = np.asarray(pred) - np.asarray(y)
    return {"n": int(len(y)), "MAE": float(np.mean(np.abs(e))),
            "RMSE": float(np.sqrt(np.mean(e ** 2))), "bias": float(np.mean(e))}


def ridge_loocv_clipped(X, y, alpha=1.0):
    """LOOCV ridge with predictions clipped to the training-target range."""
    n, p = X.shape
    preds = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool)
        tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu = Xt.mean(0)
        sd = Xt.std(0)
        sd[sd == 0] = 1.0
        Z = (Xt - mu) / sd
        Zi = (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        Ai = np.hstack([np.ones((1, 1)), Zi[None, :]])
        reg = np.eye(A.shape[1]) * alpha
        reg[0, 0] = 0.0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        p = float((Ai @ w).ravel()[0])
        preds[i] = min(max(p, yt.min()), yt.max())
    return preds


def main():
    self_test()
    rows_all = load()
    rows = polar_only(rows_all)
    names, Xstruct = rdkit_descriptors(rows)
    y = np.array([r["eps"] for r in rows])
    T = np.array([r["T"] for r in rows])
    mu = np.array([r["mu_D"] for r in rows])
    alpha = np.array([r["alpha_dft"] if r["alpha_dft"] is not None else 0.0 for r in rows])
    gap = np.array([r["gap"] if r["gap"] is not None else 0.0 for r in rows])
    rho = np.array([r["rho"] for r in rows])
    mw = np.array([r["mw"] for r in rows])
    nD = np.array([r["n_D"] for r in rows])
    einf = nD ** 2

    # g_eff inversion
    g = np.array([invert_g(y[i], mu[i], rho[i], mw[i] / 1000.0, T[i], einf[i])
                  for i in range(len(rows))])

    # M2: g = 1
    pred_g1 = np.array([epsilon_from_g(1.0, mu[i], rho[i], mw[i] / 1000.0, T[i], einf[i])
                        for i in range(len(rows))])

    # M0: structure only
    X0 = np.hstack([Xstruct, T[:, None]])
    pred_m0 = ridge_loocv(X0, y, alpha=1.0)
    # M1: structure + DFT dipole + polarizability + gap
    X1 = np.hstack([Xstruct, T[:, None], mu[:, None], alpha[:, None], gap[:, None]])
    pred_m1 = ridge_loocv(X1, y, alpha=1.0)
    # M4: predict log(g) (clipped to training range) then reconstruct eps
    Xg = X1
    gpos = np.maximum(g, 1e-9)
    logg = np.log(gpos)
    pred_logg = ridge_loocv_clipped(Xg, logg, alpha=1.0)
    pred_m4 = np.array([epsilon_from_g(math.exp(pred_logg[i]), mu[i], rho[i],
                                       mw[i] / 1000.0, T[i], einf[i])
                        for i in range(len(rows))])

    out = {
        "schema": "innov2_polarization/v1",
        "n_rows": len(rows),
        "n_rows_all_matched": len(rows_all),
        "note": ("polar matched neutral set (mu>=0.2 D; nonpolar have undefined g_eff), "
                 "eps, n_D, rho, DFT dipole, DFT polarizability; LOOCV for ridge models; "
                 "M3/M5 not run"),
        "g_eff": {"median": float(np.median(g)), "min": float(g.min()),
                  "max": float(g.max()),
                  "n_lt_1": int((g < 1).sum()), "n_gt_1": int((g > 1).sum())},
        "models": {
            "M0_structure_ridge": metrics(y, pred_m0),
            "M1_structure_dft_ridge": metrics(y, pred_m1),
            "M2_physical_g1": metrics(y, pred_g1),
            "M4_g_eff_ridge_reconstruct": metrics(y, pred_m4),
        },
        "scenario_note": {
            "structure_only": "M0 (structure+DFT for M1); no experimental density/refractive index",
            "conditional": "M2 and M4 use experimental density + refractive index",
        },
        "per_molecule": [
            {"name": r["name"], "T": r["T"], "eps_exp": r["eps"],
             "n_D": r["n_D"], "rho": r["rho"], "mu_D": r["mu_D"],
             "alpha_dft": r["alpha_dft"], "g_eff": float(g[i]),
             "M0_eps": float(pred_m0[i]), "M1_eps": float(pred_m1[i]),
             "M2_eps": float(pred_g1[i]), "M4_eps": float(pred_m4[i])}
            for i, r in enumerate(rows)
        ],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "innov2_polarization.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print("n=%d" % len(rows))
    print("g_eff median %.3f range [%.3f, %.3f] (<1: %d, >1: %d)"
          % (np.median(g), g.min(), g.max(), (g < 1).sum(), (g > 1).sum()))
    for k, v in out["models"].items():
        print("  %-30s MAE=%.4f RMSE=%.4f bias=%.4f"
              % (k, v["MAE"], v["RMSE"], v["bias"]))


if __name__ == "__main__":
    sys.exit(main())
