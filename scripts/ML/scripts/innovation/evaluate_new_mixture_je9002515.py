#!/usr/bin/env python
"""INNOVATION-1 follow-up: evaluate classical mixture rules on the NEW independent
ThermoML system 10.1021/je9002515 (N-methylacetamide + N,N-dimethylethanamide).

Only temperatures where BOTH pure densities exist in data/density_v01.csv (within
0.6 K) are used; the pure molar volumes come from measured density and RDKit MW.

Outputs:
  outputs/innovation/innov1/je9002515_new_mixture_eval.csv
  outputs/innovation/innov1/je9002515_new_mixture_eval.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs/innovation/innov1"
CAND = INN1 / "termoml_binary_dielectric_candidates.csv"
DENS = ROOT / "data/density_v01.csv"
DOI = "10.1021/je9002515"
IK1, IK2 = "OHLUUHNLEMFGTQ-UHFFFAOYSA-N", "FXHOOIRPVKKKFG-UHFFFAOYSA-N"  # NMA, DMAc
TEMPS = [303.15, 313.15, 323.15]


def main():
    c = pd.read_csv(CAND)
    g = c[c.doi == DOI].copy()
    d = pd.read_csv(DENS)
    d = d[d.inchikey.isin([IK1, IK2])]
    sm = dict(zip(d.inchikey, d.smiles))
    mw = {k: Descriptors.MolWt(Chem.MolFromSmiles(sm[k])) for k in (IK1, IK2)}

    rows = []
    skipped = []
    for T in TEMPS:
        gt = g[(g.T_K - T).abs() < 0.01]
        if len(gt) != 11:
            skipped.append({"T": T, "reason": f"n_points={len(gt)}"})
            continue
        r1 = d[(d.inchikey == IK1) & ((d.T_K - T).abs() < 0.6)]
        r2 = d[(d.inchikey == IK2) & ((d.T_K - T).abs() < 0.6)]
        if len(r1) == 0 or len(r2) == 0:
            skipped.append({"T": T, "reason": "no matching density"})
            continue
        rho1 = float(r1.density_kg_m3.iloc[0]); rho2 = float(r2.density_kg_m3.iloc[0])
        V1 = mw[IK1] / rho1 * 1000.0  # cm3/mol
        V2 = mw[IK2] / rho2 * 1000.0
        e1 = float(gt.loc[gt.x1 >= 0.999, "epsilon"].iloc[0])
        e2 = float(gt.loc[gt.x1 <= 1e-9, "epsilon"].iloc[0])
        for _, rr in gt.iterrows():
            x = float(rr.x1)
            phi = x * V1 / (x * V1 + (1 - x) * V2)
            rows.append({"T_K": T, "x1": x, "phi1": phi, "epsilon_1_pure": e1,
                         "epsilon_2_pure": e2, "epsilon_meas": float(rr.epsilon)})
    z = pd.DataFrame(rows)

    def power(alpha):
        if abs(alpha) < 1e-12:
            return np.exp(z.phi1 * np.log(z.epsilon_1_pure) + (1 - z.phi1) * np.log(z.epsilon_2_pure))
        return (z.phi1 * z.epsilon_1_pure ** alpha + (1 - z.phi1) * z.epsilon_2_pure ** alpha) ** (1 / alpha)

    f = lambda e: (e - 1) / (e + 2)
    cmv = z.phi1 * f(z.epsilon_1_pure) + (1 - z.phi1) * f(z.epsilon_2_pure)
    z["mole_linear"] = z.x1 * z.epsilon_1_pure + (1 - z.x1) * z.epsilon_2_pure
    z["vol_linear"] = z.phi1 * z.epsilon_1_pure + (1 - z.phi1) * z.epsilon_2_pure
    z["lichtenecker"] = power(0.0)
    z["looyenga"] = power(1 / 3)
    z["power04"] = power(0.4)
    z["cm"] = (1 + 2 * cmv) / (1 - cmv)

    rules = ["lichtenecker", "looyenga", "power04", "cm", "vol_linear", "mole_linear"]
    res = {r: {"MAE": float(np.abs(z[r] - z.epsilon_meas).mean()),
               "RMSE": float(np.sqrt(((z[r] - z.epsilon_meas) ** 2).mean())),
               "bias": float((z[r] - z.epsilon_meas).mean())} for r in rules}
    by_T = {}
    for T, gt in z.groupby("T_K"):
        by_T[str(T)] = {r: float(np.abs(gt[r] - gt.epsilon_meas).mean()) for r in rules}

    z.to_csv(INN1 / "je9002515_new_mixture_eval.csv", index=False)
    doc = {"schema": "innov1.new_mixture_eval/v1", "doi": DOI,
           "system": "N-methylacetamide + N,N-dimethylethanamide",
           "ik1": IK1, "ik2": IK2,
           "n_points": int(len(z)), "temperatures": TEMPS, "skipped": skipped,
           "molar_volumes": {"V1_cm3_mol": [round(float(mw[IK1] / float(d[(d.inchikey == IK1) & ((d.T_K - T).abs() < 0.6)].density_kg_m3.iloc[0]) * 1000), 3)
                                              for T in TEMPS],
                             "V2_cm3_mol": [round(float(mw[IK2] / float(d[(d.inchikey == IK2) & ((d.T_K - T).abs() < 0.6)].density_kg_m3.iloc[0]) * 1000), 3)
                                              for T in TEMPS]},
           "metrics": res, "by_T_MAE": by_T,
           "note": "NEW independent DOI found in the full-archive scan; post-hoc check (not the "
                   "pre-registered external set). One system only.",
           "status": "NEW_INDEPENDENT_SYSTEM"}
    (INN1 / "je9002515_new_mixture_eval.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(doc["metrics"], indent=1))
    print(by_T)


if __name__ == "__main__":
    main()
