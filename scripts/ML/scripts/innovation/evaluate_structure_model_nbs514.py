#!/usr/bin/env python
"""INNOVATION-1/5 first check: test the structure-only M0 model (trained on the
n=79 expanded set) on the 73-molecule compilation-disjoint NBS514 static-dielectric
benchmark (no DFT dipole available for these 73, so only M0 can be applied).

This is an independent-molecule test of the L0 (structure-only) model, not a test of
the physics-conditional models (M2/M4 need measured density and refractive index).

Outputs (outputs/innovation/innov1/):
  structure_model_on_nbs514.json
  structure_model_on_nbs514_predictions.csv
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov1"
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIE = ROOT / "data/dielectric_v04.csv"
BM = OUT / "nbs514_independent_benchmark_v1.csv"


def desc(smiles):
    names = ["MolWt", "TPSA", "HBD", "HBA", "RotB", "Rings", "AromRings",
             "Fsp3", "LogP", "HeavyAtoms"]
    rows = []
    bad = 0
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) and s else None
        if m is None:
            rows.append([np.nan] * 10); bad += 1; continue
        rows.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                     rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                     rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                     rdMolDescriptors.CalcNumAromaticRings(m),
                     rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                     m.GetNumHeavyAtoms()])
    return names, np.array(rows, float), bad


def fit_predict(Xtr, ytr, Xte, alpha=1.0):
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1.0
    Z = (Xtr - mu) / sd; Zt = (Xte - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    At = np.hstack([np.ones((len(Zt), 1)), Zt])
    reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ ytr)
    return At @ w


def main():
    exp = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"])
    bm = pd.read_csv(BM)

    _, Xs, _ = desc(exp.smiles.tolist())
    _, Xb, bad_b = desc(bm.smiles.tolist())
    valid = ~np.isnan(Xb).any(axis=1)
    bm = bm[valid].reset_index(drop=True); Xb = Xb[valid]

    Xtr = np.hstack([Xs, exp.T_K.to_numpy(float)[:, None]])
    Xte = np.hstack([Xb, bm.T_K.to_numpy(float)[:, None]])
    ytr = exp.epsilon.to_numpy(float)
    yte = bm.dielectric.to_numpy(float)
    pred = fit_predict(Xtr, ytr, Xte).ravel()
    err = pred - yte
    rng = np.random.default_rng(20261216)
    bs = [np.mean(np.abs(err[rng.integers(0, len(err), len(err))])) for _ in range(4000)]
    mean_base = np.mean(ytr)
    res = {
        "n_train": int(len(exp)), "n_test": int(len(bm)), "n_invalid_smiles": int(bad_b),
        "MAE": float(np.mean(np.abs(err))), "RMSE": float(np.sqrt(np.mean(err ** 2))),
        "bias": float(np.mean(err)), "MAE_ci95": [float(np.quantile(bs, 0.025)),
                                                  float(np.quantile(bs, 0.975))],
        "baseline_train_mean_MAE": float(np.mean(np.abs(mean_base - yte))),
        "train_LOOCV_M0_MAE_reference": 11.036,
        "train_eps_mean": float(mean_base), "test_eps_median": float(np.median(yte)),
        "worst_10_by_abs_err": [],
    }
    order = np.argsort(-np.abs(err))[:10]
    for i in order:
        res["worst_10_by_abs_err"].append({"name": bm.compound_name.iloc[i],
                                           "eps_meas": float(yte[i]),
                                           "pred": float(pred[i]),
                                           "abs_err": float(abs(err[i]))})
    out = bm[["inchikey", "compound_name", "smiles", "dielectric", "T_K", "source_id"]].copy()
    out["eps_pred_M0_train79"] = pred
    out["abs_err"] = np.abs(err)
    out.to_csv(OUT / "structure_model_on_nbs514_predictions.csv", index=False)
    (OUT / "structure_model_on_nbs514.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "worst_10_by_abs_err"}, indent=1))
    print("worst:", res["worst_10_by_abs_err"][:3])


if __name__ == "__main__":
    main()
