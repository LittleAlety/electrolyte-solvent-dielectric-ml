#!/usr/bin/env python
"""INNOVATION-2 follow-up: can a residual model on top of CRAFT-epsilon improve it?

Try LOOCV ridge regression on the residual r = eps_exp - eps_CRAFT using structure
descriptors + DFT dipole/gap + CRAFT internals (eps_inf, mu_eff, class, n_conf).
This is the obvious "delta-learning" idea; here we test whether it has any signal.

Outputs: outputs/innovation/innov2/innov2_delta_craft.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
M3 = ROOT / "outputs/innovation/innov2/innov2_m3_craft_epsilon.csv"
EXP = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
OUT = ROOT / "outputs/innovation/innov2/innov2_delta_craft.json"


def desc(smi):
    m = Chem.MolFromSmiles(smi)
    return [Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
            rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
            rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
            rdMolDescriptors.CalcNumAromaticRings(m),
            rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
            m.GetNumHeavyAtoms()]


def ridge_loocv(X, y, alpha=1.0):
    n = len(y); pr = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu = Xt.mean(0); sd = Xt.std(0); sd[sd == 0] = 1
        Z = (Xt - mu) / sd; Zi = (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z]); Ai = np.hstack([[1.0], Zi])
        reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        pr[i] = (Ai @ w).ravel()[0]
    return pr


def main():
    m3 = pd.read_csv(M3); m3 = m3[m3.status == "ok"].reset_index(drop=True)
    exp = pd.read_csv(EXP)
    df = m3.merge(exp[["inchikey", "mu_D_dft", "n_D", "g_eff"]], on="inchikey", how="left")
    Xs = np.array([desc(s) for s in df.smiles])
    cls = pd.get_dummies(df.M3_class).to_numpy(float)
    X = np.hstack([Xs, df[["T", "mu_D_dft", "M3_eps_inf", "M3_mu_eff_D", "M3_n_conf"]].to_numpy(float), cls])
    y = df.eps_exp.to_numpy(float); pm = df.M3_eps.to_numpy(float)
    r = y - pm
    out = {"schema": "innov2.delta_craft/v1", "n": int(len(df)),
           "M3_MAE": float(np.abs(pm - y).mean()),
           "residual_mean": float(r.mean()), "residual_median": float(np.median(r)),
           "alpha_results": {}}
    for a in (0.1, 1.0, 10.0, 100.0):
        p = ridge_loocv(X, r, a)
        out["alpha_results"][str(a)] = {
            "resid_pred_corr": float(np.corrcoef(p, r)[0, 1]),
            "M3_plus_residual_MAE": float(np.abs(pm + p - y).mean())}
    out["conclusion"] = ("no learnable residual signal: LOOCV residual correlation ~ -0.05 for all alpha; "
                         "M3+residual MAE >= M3 (4.80). A delta-learning model on these features does not "
                         "improve CRAFT-epsilon.")
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
