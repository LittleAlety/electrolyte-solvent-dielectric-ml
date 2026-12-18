#!/usr/bin/env python
"""INNOVATION-2 round 7b: once the dipole-definition artefact is removed
(g_tilde = g_eff*(mu_dft/mu_eff)^2), is the residual g_tilde predictable?

LOOCV on the 77 common molecules: constant median vs descriptors ridge vs
protic/nonprotic median vs chemistry-class median.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_chemclass import chemclass  # noqa: E402
from innov2_m3_common77 import rdkit_desc  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
M3 = OUT / "innov2_m3_craft_epsilon.csv"
DIEL = ROOT / "data/dielectric_v04.csv"


def ridge_loocv(X, y, alpha=1.0):
    n = len(y)
    p = np.zeros(n)
    for i in range(n):
        tr = np.ones(n, bool); tr[i] = False
        Xt, yt = X[tr], y[tr]
        mu, sd = Xt.mean(0), Xt.std(0); sd[sd == 0] = 1.0
        Z = (Xt - mu) / sd; Zi = (X[i] - mu) / sd
        A = np.hstack([np.ones((len(Z), 1)), Z])
        Ai = np.hstack([np.ones((1, 1)), Zi[None, :]])
        reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
        w = np.linalg.solve(A.T @ A + reg, A.T @ yt)
        p[i] = float((Ai @ w).ravel()[0])
    return p


def main():
    exp = pd.read_csv(EXP).set_index("name")
    m3 = pd.read_csv(M3)
    m3 = m3[m3.M3_eps.notna()].set_index("name")
    d = exp.join(m3[["M3_mu_eff_D"]], how="inner")
    g = d.g_eff.to_numpy(float)
    gt = g * (d.mu_D_dft.to_numpy(float) / d.M3_mu_eff_D.to_numpy(float)) ** 2
    y = np.log(gt)
    diel = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    smi = diel.smiles.reindex(d.inchikey).to_numpy()
    Xs = rdkit_desc(list(smi))
    hbd = d.HBD.to_numpy(int)
    cls = np.array([chemclass(s) for s in smi])

    out = {"schema": "innov2.g_tilde_predictability/v1", "n": len(d),
           "target": "log(g_tilde)"}
    out["constant_median"] = {"MAE": float(np.mean(np.abs(y - np.median(y))))}
    p_grp = np.zeros(len(y))
    for i in range(len(y)):
        same = [y[j] for j in range(len(y)) if j != i and hbd[j] == hbd[i]]
        p_grp[i] = np.median(same)
    out["protic_nonprotic_median"] = {"MAE": float(np.mean(np.abs(p_grp - y)))}
    p_cls = np.zeros(len(y))
    for i in range(len(y)):
        same = [y[j] for j in range(len(y)) if j != i and cls[j] == cls[i]]
        p_cls[i] = np.median(same) if same else np.median(y)
    out["chemclass_median"] = {"MAE": float(np.mean(np.abs(p_cls - y)))}
    p_ridge = ridge_loocv(Xs, y)
    out["ridge_descriptors"] = {"MAE": float(np.mean(np.abs(p_ridge - y)))}
    out["log_sd"] = float(np.std(y))
    (OUT / "innov2_g_tilde_predictability.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
