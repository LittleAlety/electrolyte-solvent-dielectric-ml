#!/usr/bin/env python
"""INNOVATION-2 round 4: H-bond class stratified M0/M1/M2/M4 (n=79 LOOCV).

All four levels on the same molecules; report per H-bond class (protic HBD>0 vs
nonprotic), plus family-level medians of |err|. Descriptive (n small per class).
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
from innov2_m3_common77 import ridge_loocv, rdkit_desc  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp["gap"] = exp.inchikey.map(dft.dft_homo_lumo_gap_ev)
    exp = exp.dropna(subset=["smiles", "gap"]).reset_index(drop=True)
    n = len(exp)
    Xs = rdkit_desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float); y = exp.epsilon.to_numpy(float)
    mu = exp.mu_D_dft.to_numpy(float); gap = exp.gap.to_numpy(float)
    rho = exp.density_kg_m3.to_numpy(float); mw = exp.mw_g_mol.to_numpy(float)
    einf = exp.eps_inf.to_numpy(float); g = exp.g_eff.to_numpy(float)

    p = {}
    p["M0"] = ridge_loocv(np.hstack([Xs, T[:, None]]), y)
    X1 = np.hstack([Xs, T[:, None], mu[:, None], gap[:, None]])
    p["M1"] = ridge_loocv(X1, y)
    p["M2"] = np.array([epsilon_from_g(1.0, mu[i], rho[i], mw[i] / 1000, T[i], einf[i])
                        for i in range(n)])
    plog = ridge_loocv(X1, np.log(np.maximum(g, 1e-9)), clip=True)
    p["M4"] = np.array([epsilon_from_g(math.exp(plog[i]), mu[i], rho[i], mw[i] / 1000,
                                       T[i], einf[i]) for i in range(n)])

    out = {"schema": "innov2.hbond_stratified/v1", "n": n, "strata": {}}
    for name, mask in (("protic", exp.HBD.to_numpy(int) > 0),
                       ("nonprotic", exp.HBD.to_numpy(int) == 0)):
        idx = np.where(mask)[0]
        out["strata"][name] = {"n": len(idx)}
        for k in p:
            e = p[k][idx] - y[idx]
            out["strata"][name][k] = {"MAE": float(np.mean(np.abs(e))),
                                      "bias": float(np.mean(e))}
    # HBA strata for M4 only (small)
    by_hba = defaultdict(list)
    for i in range(n):
        by_hba[int(exp.HBA.iloc[i])].append(abs(p["M4"][i] - y[i]))
    out["M4_abs_err_by_HBA"] = {str(k): {"n": len(v), "MAE": float(np.mean(v))}
                                for k, v in sorted(by_hba.items())}
    # per family from RDKit isn't stored; keep name-level worst 10
    err = abs(p["M4"] - y)
    order = np.argsort(-err)[:10]
    out["M4_worst10"] = [{"name": str(exp.name.iloc[i]), "eps_exp": float(y[i]),
                          "M4": float(p["M4"][i]), "abs_err": float(err[i]),
                          "HBD": int(exp.HBD.iloc[i])} for i in order]
    (OUT / "innov2_hbond_stratified.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    for name in ("protic", "nonprotic"):
        s = out["strata"][name]
        print(name, "n=", s["n"], {k: round(s[k]["MAE"], 2) for k in p})
    print("worst:", [(w["name"], round(w["abs_err"], 1)) for w in out["M4_worst10"][:5]])


if __name__ == "__main__":
    main()
