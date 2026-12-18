#!/usr/bin/env python
"""INNOVATION-1/5: source-grouped (DOI) validation of M0/M1/M4 on the n=79 set.

The n=79 training set is NOT one source: 48/79 molecules come from NBS Circ. 514
and the rest from 21 other DOIs.  LOOCV mixes sources.  Here we do leave-one-DOI-
out: hold out every molecule of a DOI at once, fit on the rest, predict.
Also reports the NBS514-held-out block (train on non-NBS514 only).
"""
from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import epsilon_from_g  # noqa: E402
from innov2_m3_common77 import rdkit_desc  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"


def ridge_fit_predict(Xtr, ytr, Xte, alpha=1.0):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd[sd == 0] = 1.0
    Ztr = (Xtr - mu) / sd
    Zte = (Xte - mu) / sd
    A = np.hstack([np.ones((len(Ztr), 1)), Ztr])
    Ate = np.hstack([np.ones((len(Zte), 1)), Zte])
    reg = np.eye(A.shape[1]) * alpha
    reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ ytr)
    return Ate @ w


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp["doi"] = exp.inchikey.map(die.source_doi)
    exp = exp.dropna(subset=["smiles", "gap", "doi"]).reset_index(drop=True)
    n = len(exp)
    Xs = rdkit_desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float); y = exp.epsilon.to_numpy(float)
    mu = exp.mu_D_dft.to_numpy(float); gap = exp.gap.to_numpy(float)
    rho = exp.density_kg_m3.to_numpy(float); mw = exp.mw_g_mol.to_numpy(float)
    einf = exp.eps_inf.to_numpy(float); g = exp.g_eff.to_numpy(float)

    X0 = np.hstack([Xs, T[:, None]])
    X1 = np.hstack([Xs, T[:, None], mu[:, None], gap[:, None]])

    doi = exp.doi.to_numpy()
    out = {"schema": "innov1.source_grouped/v1", "n": n,
           "n_doi": int(len(set(doi))), "per_doi": {}, "models": {}}
    for name, X in (("M0", X0), ("M1", X1)):
        preds = np.zeros(n)
        for d in sorted(set(doi)):
            te = doi == d
            tr = ~te
            preds[te] = ridge_fit_predict(X[tr], y[tr], X[te])
        out["models"]["%s_leave_one_doi_out" % name] = {
            "MAE": float(np.mean(np.abs(preds - y))),
            "RMSE": float(np.sqrt(np.mean((preds - y) ** 2)))}
        # NBS514 block held out
        tr = doi != "10.6028/nbs.circ.514"
        te = ~tr
        p = ridge_fit_predict(X[tr], y[tr], X[te])
        out["models"]["%s_nbs514_heldout" % name] = {
            "n_train": int(tr.sum()), "n_test": int(te.sum()),
            "MAE": float(np.mean(np.abs(p - y[te]))),
            "bias": float(np.mean(p - y[te]))}

    # M4 leave-one-doi-out (needs g model on train only)
    preds = np.zeros(n)
    for d in sorted(set(doi)):
        te = doi == d; tr = ~te
        plog = ridge_fit_predict(X1[tr], np.log(np.maximum(g[tr], 1e-9)), X1[te])
        plog = np.clip(plog, np.log(g[tr]).min(), np.log(g[tr]).max())
        preds[te] = [epsilon_from_g(math.exp(plog[i]), mu[te][i], rho[te][i],
                                    mw[te][i] / 1000, T[te][i], einf[te][i])
                     for i in range(int(te.sum()))]
    out["models"]["M4_leave_one_doi_out"] = {
        "MAE": float(np.mean(np.abs(preds - y))),
        "RMSE": float(np.sqrt(np.mean((preds - y) ** 2)))}

    # M2/M4 physical leave-one-doi-out not needed (no fitting in M2)
    out["models"]["M2_physical_g1"] = {
        "MAE": float(np.mean(np.abs([epsilon_from_g(1.0, mu[i], rho[i], mw[i] / 1000,
                                                   T[i], einf[i]) for i in range(n)] - y)))}
    # per-DOI MAE for M0 (leave-one-doi-out predictions)
    preds_m0 = np.zeros(n)
    for d in sorted(set(doi)):
        te = doi == d
        tr = ~te
        preds_m0[te] = ridge_fit_predict(X0[tr], y[tr], X0[te])
    per = []
    for d in sorted(set(doi)):
        m = doi == d
        per.append({"doi": d, "n": int(m.sum()),
                    "M0_lodpo_MAE": float(np.mean(np.abs(preds_m0[m] - y[m])))})
    out["per_doi"] = per
    out["nbs514_share"] = float(np.mean(doi == "10.6028/nbs.circ.514"))
    (OUT / "innov1_source_grouped.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out["models"], indent=1))
    print("nbs514 share:", round(out["nbs514_share"], 3))


if __name__ == "__main__":
    main()
