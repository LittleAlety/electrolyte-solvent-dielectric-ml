#!/usr/bin/env python
"""INNOVATION-2 round 2: M0/M1/M2/M4 baselines on the expanded g_eff set (n=79).

Uses outputs/innovation/innov2/innov2_expanded_g_eff.csv (built in round 2 from
dielectric_v04 + b100 DFT dipole + full-archive density/refractive index).

Models (same definitions as scripts/innovation/innov2_g_eff.py, adapted to n=79):
  M0  RDKit structure descriptors + T -> epsilon (ridge, LOOCV)
  M1  structure + DFT dipole + gap (+T) -> epsilon (ridge, LOOCV)
  M2  Kirkwood-Frohlich with g=1 -> epsilon (no orientation correlation)
  M4  predict log g_eff (ridge, LOOCV, clipped to train range) -> invert epsilon
  M4_oracle  use the measured g_eff to invert epsilon (upper bound sanity)

NOTE: the original n=18 M1 included DFT polarizability alpha (available for the 22
thermodynamic-index molecules only). The n=79 DFT table does not carry alpha, so the
n=79 M1 is "structure+mu+gap", which is a slightly weaker input set than n=18 M1;
this must not be compared directly as the same model.

Outputs: outputs/innovation/innov2/innov2_models_n79.json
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


def rdkit_descriptors(smiles):
    names = ["MolWt", "TPSA", "HBD", "HBA", "RotB", "Rings", "AromRings",
             "Fsp3", "LogP", "HeavyAtoms"]
    X = []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) and s else None
        if m is None:
            raise SystemExit("missing smiles")
        X.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                  rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                  rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                  rdMolDescriptors.CalcNumAromaticRings(m),
                  rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                  m.GetNumHeavyAtoms()])
    return names, np.array(X, float)


def ridge_loocv(X, y, alpha=1.0, clip_to_train=False):
    n, p = X.shape
    preds = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu = Xt.mean(0); sd = Xt.std(0); sd[sd == 0] = 1.0
        Z = (Xt - mu) / sd; Zi = (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        Ai = np.hstack([np.ones((1, 1)), Zi[None, :]])
        reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        pr = float((Ai @ w).ravel()[0])
        if clip_to_train:
            pr = min(max(pr, yt.min()), yt.max())
        preds[i] = pr
    return preds


def metrics(y, pred):
    e = np.asarray(pred, float) - np.asarray(y, float)
    n = len(y)
    rng = np.random.default_rng(20261216)
    bs = []
    for _ in range(2000):
        idx = rng.integers(n, size=n)
        bs.append(np.mean(np.abs(e[idx])))
    return {"n": int(n), "MAE": float(np.mean(np.abs(e))), "RMSE": float(np.sqrt(np.mean(e ** 2))),
            "bias": float(np.mean(e)), "MAE_ci95": [float(np.quantile(bs, 0.025)),
                                                    float(np.quantile(bs, 0.975))]}


def paired_delta_mae(y, a, b):
    ea = np.abs(np.asarray(a, float) - y); eb = np.abs(np.asarray(b, float) - y)
    d = ea - eb
    rng = np.random.default_rng(20261216)
    draws = rng.choice(d, size=(4000, len(d)), replace=True).mean(axis=1)
    return {"mean_delta": float(d.mean()), "ci95": [float(np.quantile(draws, 0.025)),
                                                    float(np.quantile(draws, 0.975))],
            "n_better": int((d < 0).sum()), "n": int(len(d))}


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    missing = exp[exp.smiles.isna() | exp.gap.isna()]
    if len(missing):
        print("dropping missing smiles/gap:", missing.name.tolist())
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    n = len(exp)

    _, Xs = rdkit_descriptors(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float)[:, None]
    mu = exp.mu_D_dft.to_numpy(float)[:, None]
    alpha = exp._get_numeric_data().get("alpha_dft")
    alpha_col = (exp["alpha_dft"].to_numpy(float)[:, None] if "alpha_dft" in exp.columns and
                 exp["alpha_dft"].notna().any() else None)
    gap = exp.gap.to_numpy(float)[:, None]
    y = exp.epsilon.to_numpy(float)
    rho = exp.density_kg_m3.to_numpy(float)
    mw = exp.mw_g_mol.to_numpy(float)
    einf = exp.eps_inf.to_numpy(float)
    g = exp.g_eff.to_numpy(float)
    T1 = T[:, 0]

    X0 = np.hstack([Xs, T])
    X1 = np.hstack([Xs, T, mu, gap])
    pred = {}
    pred["M0_structure_ridge"] = ridge_loocv(X0, y)
    pred["M1_structure_mu_gap_ridge"] = ridge_loocv(X1, y)
    pred["M2_physical_g1"] = np.array([epsilon_from_g(1.0, mu[i, 0], rho[i], mw[i] / 1000.0,
                                                      T1[i], einf[i]) for i in range(n)])
    logg = np.log(np.maximum(g, 1e-9))
    plog = ridge_loocv(X1, logg, alpha=1.0, clip_to_train=True)
    pred["M4_predict_logg_reconstruct"] = np.array(
        [epsilon_from_g(math.exp(plog[i]), mu[i, 0], rho[i], mw[i] / 1000.0, T1[i], einf[i])
         for i in range(n)])
    pred["M4_oracle_g_true"] = np.array(
        [epsilon_from_g(g[i], mu[i, 0], rho[i], mw[i] / 1000.0, T1[i], einf[i]) for i in range(n)])

    res = {k: metrics(y, v) for k, v in pred.items()}
    res["delta_M1_vs_M0"] = paired_delta_mae(y, pred["M1_structure_mu_gap_ridge"],
                                             pred["M0_structure_ridge"])
    res["delta_M4_vs_M1"] = paired_delta_mae(y, pred["M4_predict_logg_reconstruct"],
                                             pred["M1_structure_mu_gap_ridge"])
    res["delta_M4_vs_M2"] = paired_delta_mae(y, pred["M4_predict_logg_reconstruct"],
                                             pred["M2_physical_g1"])

    out = {
        "schema": "innov2.models_n79/v1",
        "n": int(n),
        "note": "n=79 expanded set; M1 lacks DFT polarizability (not in the n=79 DFT table) so it is "
                "structure+mu+gap; M4 predicts log g_eff and inverts Kirkwood-Frohlich.",
        "models": res,
        "prediction_examples": exp[["name", "epsilon", "g_eff"]].assign(
            M0=pred["M0_structure_ridge"], M1=pred["M1_structure_mu_gap_ridge"],
            M2=pred["M2_physical_g1"], M4=pred["M4_predict_logg_reconstruct"]).head(10).to_dict(orient="records"),
    }
    (OUT / "innov2_models_n79.json").write_text(json.dumps(out, indent=2, ensure_ascii=False),
                                                encoding="utf-8")
    print(json.dumps({k: (v if not isinstance(v, dict) else v) for k, v in res.items()},
                     indent=1, ensure_ascii=False)[:4000])


if __name__ == "__main__":
    main()
