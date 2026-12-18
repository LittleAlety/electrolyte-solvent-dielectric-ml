#!/usr/bin/env python
"""INNOVATION-2 round 6: functional-class stratification of g_eff and LOOCV test
of class-median prediction (acid / amine / alcohol / other).

Question: is protic g_eff explained by a finer chemical class (carboxylic acid
vs alcohol vs amine)?  The alcohol vs acid split is the only large effect.
"""
from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"

ACID = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
AMIDE = Chem.MolFromSmarts("C(=O)N")


def chemclass(smiles: str) -> str:
    m = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles else None
    if m is None:
        return "other"
    if m.HasSubstructMatch(ACID):
        return "carboxylic_acid"
    if m.HasSubstructMatch(AMIDE):
        return "amide"
    if any(a.GetSymbol() == "N" and a.GetTotalNumHs() > 0 for a in m.GetAtoms()):
        return "amine"
    if any(a.GetSymbol() == "O" and a.GetTotalNumHs() > 0 for a in m.GetAtoms()):
        return "alcohol"
    return "other"


def main():
    exp = pd.read_csv(EXP)
    die = pd.read_csv(DIEL).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"]).reset_index(drop=True)
    exp["chemclass"] = [chemclass(s) for s in exp.smiles]
    out = {"schema": "innov2.g_chemclass/v1", "n": len(exp), "classes": {}}
    for c, sub in exp.groupby("chemclass"):
        g = sub.g_eff.to_numpy(float)
        out["classes"][c] = {"n": int(len(sub)), "median": float(np.median(g)),
                             "min": float(g.min()), "max": float(g.max()),
                             "HBD_median": int(sub.HBD.median())}
    y = np.log(exp.g_eff.to_numpy(float))
    cl = exp.chemclass.to_numpy()
    pred = np.zeros(len(y))
    for i in range(len(y)):
        same = [y[j] for j in range(len(y)) if j != i and cl[j] == cl[i]]
        pool = [y[j] for j in range(len(y)) if j != i]
        pred[i] = np.median(same) if same else np.median(pool)
    out["loocv_class_median_logg_MAE"] = float(np.mean(np.abs(pred - y)))
    # protic/nonprotic baseline for reference
    hbd = exp.HBD.to_numpy(int)
    pred2 = np.zeros(len(y))
    for i in range(len(y)):
        same = [y[j] for j in range(len(y)) if j != i and hbd[j] == hbd[i]]
        pred2[i] = np.median(same)
    out["loocv_protic_nonprotic_median_logg_MAE"] = float(np.mean(np.abs(pred2 - y)))
    out["loocv_global_median_logg_MAE"] = float(np.mean(np.abs(y - np.median(y))))
    (OUT / "innov2_g_chemclass.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
