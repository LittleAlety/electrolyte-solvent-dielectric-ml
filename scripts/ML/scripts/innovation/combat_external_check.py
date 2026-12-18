#!/usr/bin/env python
"""INNOVATION-1/2: COMBAT dataset as a second external check of the L0 structure
model, and identification of new COMBAT dielectric molecules not in CORE.

COMBAT (data/external_raw/combat/data.csv, 56 solvents) carries a 'De' column which
is the relative permittivity (e.g. DMSO 46.5, cyclohexane 2.02, sulfolane 44) with
'DeT' its temperature (NaN for several rows).  21 COMBAT molecules overlap
dielectric_v04 and agree closely except NMA (3.97 vs 178.47) and ACN (22.23 vs 37.5).

Eight COMBAT molecules with De are NOT in dielectric_v04 and not in the NBS514
benchmark: DPS, EMS, DMI, DMT, EEE, DMS, MTBE, DMDS.

The M0 structure model (RDKit descriptors + T, ridge, trained on n=79) is applied.
Where DeT is missing we use 298.15 K and flag it.

Outputs (outputs/innovation/innov1/):
  combat_m0_external_check.json
  combat_m0_predictions.csv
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
COMBAT = ROOT / "data/external_raw/combat/data.csv"


def desc(smiles):
    rows = []
    for s in smiles:
        m = Chem.MolFromSmiles(s) if isinstance(s, str) and s else None
        if m is None:
            rows.append([np.nan] * 10); continue
        rows.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m),
                     rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m),
                     rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumRings(m),
                     rdMolDescriptors.CalcNumAromaticRings(m),
                     rdMolDescriptors.CalcFractionCSP3(m), Crippen.MolLogP(m),
                     m.GetNumHeavyAtoms()])
    return np.array(rows, float)


def fit_ridge(X, y, alpha=1.0):
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    reg = np.eye(A.shape[1]) * alpha; reg[0, 0] = 0.0
    w = np.linalg.solve(A.T @ A + reg, A.T @ y)
    return mu, sd, w


def main():
    exp = pd.read_csv(TR)
    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    exp["smiles"] = exp.inchikey.map(die.smiles)
    exp = exp.dropna(subset=["smiles"])
    Xtr = np.hstack([desc(exp.smiles.tolist()), exp.T_K.to_numpy(float)[:, None]])
    ytr = exp.epsilon.to_numpy(float)
    mu, sd, w = fit_ridge(Xtr, ytr)

    cb = pd.read_csv(COMBAT)
    cb["smiles"] = cb["CanonicalSMILES"]
    cb["T_used"] = cb["DeT"].astype(float).add(273.15).fillna(298.15)
    Xcb = np.hstack([desc(cb.smiles.tolist()), cb.T_used.to_numpy(float)[:, None]])
    Z = (Xcb - mu) / sd
    A = np.hstack([np.ones((len(Z), 1)), Z])
    cb["eps_pred_M0"] = A @ w
    cb["in_v04"] = cb["InChI Key"].isin(set(die.index))
    cb["in_nbs514_benchmark"] = cb["InChI Key"].isin(
        set(pd.read_csv(OUT / "nbs514_independent_benchmark_v1.csv").inchikey))

    has = cb["De"].notna()
    # compare measured De against M0 predictions
    e = cb.loc[has, "eps_pred_M0"].to_numpy() - cb.loc[has, "De"].to_numpy()
    abs_e = np.abs(e)
    newmask = has & (~cb["in_v04"])
    e_new = cb.loc[newmask, "eps_pred_M0"].to_numpy() - cb.loc[newmask, "De"].to_numpy()
    # overlapping molecules: compare De vs dielectric_v04 to flag data conflicts
    ov = cb[has & cb["in_v04"]].copy()
    ov["v04_eps"] = ov["InChI Key"].map(die.dielectric)
    ov["de_diff"] = ov.De - ov.v04_eps
    conflicts = ov.loc[ov.de_diff.abs() > 2, ["Abbreviation", "IUPACName", "De", "v04_eps", "de_diff", "DeT"]]

    out = cb[["Abbreviation", "IUPACName", "InChI Key", "smiles", "De", "DeT", "T_used",
              "Density", "Refraction", "Viscosity", "FlashPoint", "MeltingPoint", "BoilingPoint",
              "in_v04", "in_nbs514_benchmark", "eps_pred_M0"]].copy()
    out["abs_err_M0_vs_De"] = np.abs(out["eps_pred_M0"] - out["De"])
    out.to_csv(OUT / "combat_m0_predictions.csv", index=False)

    doc = {
        "schema": "innov1.combat_external_check/v1",
        "source": "data/external_raw/combat/data.csv (56 solvents; De = relative permittivity)",
        "n_combat_molecules": int(len(cb)),
        "n_with_De": int(has.sum()),
        "n_with_De_in_v04": int((has & cb.in_v04).sum()),
        "n_with_De_new_vs_v04": int(newmask.sum()),
        "n_new_also_in_nbs514": int((newmask & cb.in_nbs514_benchmark).sum()),
        "new_molecules_MAE_M0_vs_De": float(np.mean(np.abs(e_new))) if len(e_new) else None,
        "new_molecules_RMSE": float(np.sqrt(np.mean(e_new ** 2))) if len(e_new) else None,
        "new_molecules_bias": float(np.mean(e_new)) if len(e_new) else None,
        "new_molecules_rows": cb.loc[newmask, ["Abbreviation", "IUPACName", "De", "DeT", "T_used",
                                               "eps_pred_M0"]].to_dict(orient="records"),
        "n_negative_predictions_all": int((cb["eps_pred_M0"] < 0).sum()),
        "v04_overlap_MAE_M0_vs_De": float(np.abs(cb.loc[has & cb.in_v04, "eps_pred_M0"] -
                                                   cb.loc[has & cb.in_v04, "De"]).mean()),
        "v04_overlap_conflicts_abs_diff_gt_2": conflicts.to_dict(orient="records"),
        "caveat": "DeT is missing for several rows (T_used=298.15 assumed); De source year/conditions "
                  "not audited; COMBAT is a secondary compilation; NMA/ACN show large conflicts and "
                  "are excluded from any accuracy conclusion",
        "status": "EXTERNAL_CHECK_SECOND_SOURCE",
    }
    (OUT / "combat_m0_external_check.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in doc.items() if k not in ("new_molecules_rows",)}, indent=1,
                     ensure_ascii=False)[:2000])
    print(newmask.sum(), "new rows")


if __name__ == "__main__":
    main()
