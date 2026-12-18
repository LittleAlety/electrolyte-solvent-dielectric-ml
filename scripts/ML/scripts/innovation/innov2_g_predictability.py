#!/usr/bin/env python
"""INNOVATION-2 round 5: is g_eff predictable, and is it predictable within
protic liquids (where the difficulty is concentrated)?

n=79 (LOOCV): predict log g_eff from RDKit descriptors + HBD/HBA/TPSA.
Baselines: global median, protic/nonprotic median, constant.
Also: correlation of log g with descriptors within protic (n=35).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_m3_common77 import ridge_loocv, rdkit_desc  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"


def metrics(pred, y):
    e = np.asarray(pred) - np.asarray(y)
    return {"n": int(len(y)), "MAE": float(np.mean(np.abs(e))),
            "RMSE": float(np.sqrt(np.mean(e ** 2))), "bias": float(np.mean(e))}


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"]).reset_index(drop=True)
    n = len(exp)
    Xs = rdkit_desc(exp.smiles.tolist())
    T = exp.T_K.to_numpy(float)
    y = np.log(exp.g_eff.to_numpy(float))
    HBD = exp.HBD.to_numpy(float)
    HBA = exp.HBA.to_numpy(float)
    X = np.hstack([Xs, T[:, None]])

    # baselines
    out = {"schema": "innov2.g_predictability/v1", "n": n,
           "target": "log(g_eff) prediction (LOOCV)"}
    med = np.median(y)
    out["constant_global_median"] = metrics(np.full(n, med), y)
    pred_grp = np.where(HBD > 0, np.median(y[HBD > 0]), np.median(y[HBD == 0]))
    out["protic_nonprotic_median"] = metrics(pred_grp, y)
    out["ridge_descriptors"] = metrics(ridge_loocv(X, y), y)

    # within-protic (n=35)
    m = HBD > 0
    yp = y[m]
    Xp = X[m]
    out["within_protic"] = {"n": int(m.sum()),
                            "constant_median": metrics(np.full(int(m.sum()), np.median(yp)), yp),
                            "ridge_descriptors": metrics(ridge_loocv(Xp, yp), yp)}
    # correlations within protic
    fd = rdkit_desc(exp.smiles[m].tolist())
    names = ["MolWt", "TPSA", "HBD", "HBA", "RotB", "Rings", "AromRings",
             "Fsp3", "LogP", "HeavyAtoms"]
    corr = {}
    for j, nm in enumerate(names):
        c = np.corrcoef(fd[:, j], yp)[0, 1]
        corr[nm] = round(float(c), 3) if np.isfinite(c) else None
    out["within_protic_corr_with_logg"] = corr
    # g_eff direct (not log) for reference
    out["within_protic_g_median"] = float(np.median(np.exp(yp)))
    out["within_protic_g_iqr"] = [float(np.percentile(np.exp(yp), 25)),
                                   float(np.percentile(np.exp(yp), 75))]
    (OUT / "innov2_g_predictability.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("within_protic_corr_with_logg",)},
                     indent=1))
    print("corr:", corr)


if __name__ == "__main__":
    main()
