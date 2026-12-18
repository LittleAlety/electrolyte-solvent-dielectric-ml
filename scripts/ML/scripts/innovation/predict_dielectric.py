#!/usr/bin/env python
"""Callable predictor for static relative permittivity of neutral liquids.

Usage examples
--------------
  python scripts/innovation/predict_dielectric.py --smiles "CCOE" --mode structure
  python scripts/innovation/predict_dielectric.py --smiles "CCO" --mode conditional \
      --mu-d 1.63 --density 789 --n-d 1.361 --t 298.15

Modes
-----
  structure    (M0) RDKit descriptors + T -> epsilon, ridge trained on n=79
  conditional  (M2) Kirkwood-Frohlich with g=1: needs DFT dipole mu (D), density
               (kg/m3) and refractive index n_D, T.
  g-predicted  (M4) predicts log g_eff from structure + mu + gap, then inverts
               Kirkwood-Frohlich; needs mu, gap, density, n_D, T.

The model is a research prototype trained on n=79 neutral liquids (see
PREDICTIVE_MODEL_CARD.md); it is NOT a validated production model and its
training-set LOOCV error is ~11 (M0) / ~7 (M4) in epsilon units.
"""
from __future__ import annotations

import argparse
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

TRAIN = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"


def rdkit_desc(smiles: str) -> np.ndarray:
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError("invalid SMILES: %r" % smiles)
    return np.array([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                     rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                     rdMolDescriptors.CalcNumRotatableBonds(m),
                     rdMolDescriptors.CalcNumRings(m),
                     rdMolDescriptors.CalcNumAromaticRings(m),
                     rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                     m.GetNumHeavyAtoms()], float)


def load_train():
    exp = pd.read_csv(TRAIN)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    Xs = np.array([rdkit_desc(s) for s in exp.smiles])
    T = exp.T_K.to_numpy(float)[:, None]
    mu = exp.mu_D_dft.to_numpy(float)[:, None]
    gap = exp.gap.to_numpy(float)[:, None]
    y = exp.epsilon.to_numpy(float)
    g = exp.g_eff.to_numpy(float)
    X0 = np.hstack([Xs, T])
    X1 = np.hstack([Xs, T, mu, gap])
    return exp, X0, X1, y, g


def ridge_fit(X, y, alpha=1.0):
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    A = np.hstack([np.ones((len(X), 1)), (X - mu) / sd])
    reg = np.eye(A.shape[1]) * alpha
    reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ y)
    return {"mu": mu, "sd": sd, "w": w}


def ridge_apply(model, X):
    A = np.hstack([np.ones((len(X), 1)), (X - model["mu"]) / model["sd"]])
    return A @ model["w"]


def loocv_mae(X, y):
    n = len(y)
    p = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        m = ridge_fit(X[tr], y[tr])
        p[i] = float(ridge_apply(m, X[i:i + 1])[0])
    return float(np.mean(np.abs(p - y)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smiles", required=True)
    ap.add_argument("--mode", choices=["structure", "conditional", "g-predicted"],
                    default="structure")
    ap.add_argument("--t", type=float, default=298.15)
    ap.add_argument("--mu-d", type=float, default=None, help="DFT gas-phase dipole (D)")
    ap.add_argument("--gap", type=float, default=None, help="HOMO-LUMO gap (eV)")
    ap.add_argument("--density", type=float, default=None, help="kg/m3")
    ap.add_argument("--n-d", type=float, default=None, help="refractive index n_D")
    ap.add_argument("--mw", type=float, default=None)
    args = ap.parse_args()

    exp, X0, X1, y, g = load_train()
    xs = rdkit_desc(args.smiles)
    T = np.array([[args.t]])
    out = {"smiles": args.smiles, "mode": args.mode, "T_K": args.t}

    if args.mode == "structure":
        m = ridge_fit(X0, y)
        pred = float(ridge_apply(m, np.hstack([xs[None, :], T]))[0])
        out.update({"epsilon_hat": round(pred, 3),
                    "loocv_MAE": round(loocv_mae(X0, y), 3),
                    "note": "M0 structure-only; LOOCV MAE reported on the n=79 training set"})
    else:
        missing = [k for k, v in (("mu-d", args.mu_d), ("density", args.density),
                                   ("n-d", args.n_d)) if v is None]
        if missing:
            raise SystemExit("mode %s needs: %s" % (args.mode, ", ".join(missing)))
        einf = args.n_d ** 2
        mw = args.mw if args.mw else float(rdkit_desc(args.smiles)[0])
        if args.mode == "conditional":
            pred = epsilon_from_g(1.0, args.mu_d, args.density, mw / 1000.0, args.t, einf)
            p2 = [epsilon_from_g(1.0, exp.mu_D_dft.to_numpy(float)[i],
                                 exp.density_kg_m3.to_numpy(float)[i],
                                 exp.mw_g_mol.to_numpy(float)[i] / 1000.0,
                                 exp.T_K.to_numpy(float)[i],
                                 exp.eps_inf.to_numpy(float)[i])
                  for i in range(len(exp))]
            out.update({"epsilon_hat": round(pred, 3),
                        "loocv_MAE": round(float(np.mean(np.abs(np.array(p2) - y))), 3),
                        "note": "M2 physical g=1; needs experimental density and n_D"})
        else:
            if args.gap is None:
                raise SystemExit("mode g-predicted needs --gap")
            X1n = np.hstack([xs[None, :], T, [[args.mu_d]], [[args.gap]]])
            mg = ridge_fit(X1, np.log(np.maximum(g, 1e-9)))
            logg = float(ridge_apply(mg, X1n)[0])
            logg = min(max(logg, np.log(g).min()), np.log(g).max())
            pred = epsilon_from_g(math.exp(logg), args.mu_d, args.density,
                                  mw / 1000.0, args.t, einf)
            out.update({"epsilon_hat": round(pred, 3),
                        "log_g_hat": round(logg, 4),
                        "g_hat": round(math.exp(logg), 4),
                        "note": "M4 predicted log g_eff then Kirkwood-Frohlich inversion"})
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
