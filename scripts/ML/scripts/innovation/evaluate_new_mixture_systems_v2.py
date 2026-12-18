#!/usr/bin/env python
"""INNOVATION-3 (corrected scan) external evaluation: classical dielectric mixing
rules on NEW binary systems from the full ThermoML archive.

Context: the original archive scanner missed systems where temperature is encoded as
a ThermoML Constraint (not a Variable).  After fixing that, the full archive yields
85 binary static-dielectric pairs / 25 DOIs (vs 43/15 before); 49 pairs are new vs
the 36-pair development set.

This script evaluates the classical rules (mole-linear, volume-linear, Lichtenecker,
Clausius-Mossotti, Bruggeman, Looyenga, power-04) on the NEW systems that
  * are not in the development set
  * are not inorganic gases (CO2/argon, methane/propane)
  * have a temperature group with both pure endpoints (x=0 and x=1)
  * have both pure-liquid densities within 5 K in data/density_v01.csv
Conditional scenario: pure-component epsilon from the same DOI endpoints; V_m from
measured density (nearest T within 5 K).

Outputs (outputs/innovation/innov3_new_mixtures/):
  new_mixture_predictions.csv
  new_mixture_eval.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
CAND = ROOT / "outputs/innovation/innov1/termoml_binary_dielectric_candidates.csv"
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
DENS = ROOT / "data/density_v01.csv"
OUT = ROOT / "outputs/innovation/innov3_new_mixtures"
EXCLUDE_NAME = {"carbon dioxide", "argon", "methane", "propane"}
T_TOL = 5.0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = pd.read_csv(CAND)
    dev = pd.read_csv(DEV)
    dev_pairs = set(map(tuple, dev[["ik1", "ik2"]].drop_duplicates().values))
    c["pair"] = list(map(tuple, c[["ik1", "ik2"]].values))
    new = c[~c.pair.isin(dev_pairs)].copy()
    new = new[~new.name1.isin(EXCLUDE_NAME) & ~new.name2.isin(EXCLUDE_NAME)]

    den = pd.read_csv(DENS, usecols=["inchikey", "smiles", "T_K", "density_kg_m3"]).dropna(subset=["smiles"])
    den_by = {ik: g.reset_index(drop=True) for ik, g in den.groupby("inchikey")}
    smiles = {}
    for ik, g in den_by.items():
        smiles[ik] = g.smiles.iloc[0]

    def mw_of(ik):
        s = smiles.get(ik)
        m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
        return Descriptors.MolWt(m) if m is not None else None

    def dens_of(ik, T):
        g = den_by.get(ik)
        if g is None:
            return None
        d = (g.T_K - T).abs()
        if d.min() > T_TOL:
            return None
        return float(g.density_kg_m3.iloc[int(d.idxmin())])

    rows = []
    groups = []
    skipped = {"no_endpoints": 0, "no_density": 0, "no_mw": 0}
    for (doi, ik1, ik2, T), g in new.groupby(["doi", "ik1", "ik2", "T_K"]):
        if not ((g.x1 <= 1e-6).any() and (g.x1 >= 1 - 1e-6).any()):
            skipped["no_endpoints"] += 1
            continue
        r1, r2 = dens_of(ik1, T), dens_of(ik2, T)
        if r1 is None or r2 is None:
            skipped["no_density"] += 1
            continue
        m1, m2 = mw_of(ik1), mw_of(ik2)
        if m1 is None or m2 is None:
            skipped["no_mw"] += 1
            continue
        V1 = m1 / r1 * 1000.0  # cm3/mol
        V2 = m2 / r2 * 1000.0
        e1 = float(g.loc[g.x1 >= 1 - 1e-6, "epsilon"].iloc[0])
        e2 = float(g.loc[g.x1 <= 1e-6, "epsilon"].iloc[0])
        groups.append({"doi": doi, "pair": ik1 + "|" + ik2, "n1": g.name1.iloc[0],
                       "n2": g.name2.iloc[0], "T_K": T, "eps1": e1, "eps2": e2,
                       "V1": V1, "V2": V2, "n": len(g)})
        for _, r in g.iterrows():
            x = float(r.x1)
            phi = x * V1 / (x * V1 + (1 - x) * V2)
            rows.append({"doi": doi, "pair": ik1 + "|" + ik2, "T_K": T, "x1": x, "phi1": phi,
                         "eps1": e1, "eps2": e2, "epsilon_meas": float(r.epsilon),
                         "n1": g.name1.iloc[0], "n2": g.name2.iloc[0]})
    z = pd.DataFrame(rows)
    if z.empty:
        print("no evaluable new systems")
        return

    e1 = z.eps1.to_numpy(); e2 = z.eps2.to_numpy(); phi = z.phi1.to_numpy(); x = z.x1.to_numpy()
    y = z.epsilon_meas.to_numpy()

    def power(alpha):
        if abs(alpha) < 1e-12:
            return np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
        return (phi * e1 ** alpha + (1 - phi) * e2 ** alpha) ** (1 / alpha)

    f = lambda e: (e - 1) / (e + 2)
    cmg = phi * f(e1) + (1 - phi) * f(e2)
    # Bruggeman
    A = np.full_like(phi, -2.0)
    B = phi * (2 * e1 - e2) + (1 - phi) * (2 * e2 - e1)
    C = phi * e1 * e2 + (1 - phi) * e2 * e1
    disc = np.maximum(B * B - 4 * A * C, 0)
    r1_ = (-B - np.sqrt(disc)) / (2 * A); r2_ = (-B + np.sqrt(disc)) / (2 * A)
    brugg = np.where(r1_ > 0, r1_, r2_)

    z["mole_linear"] = x * e1 + (1 - x) * e2
    z["vol_linear"] = phi * e1 + (1 - phi) * e2
    z["lichtenecker"] = power(0.0)
    z["cm"] = (1 + 2 * cmg) / (1 - cmg)
    z["bruggeman"] = brugg
    z["looyenga"] = power(1 / 3)
    z["power04"] = power(0.4)

    rules = ["mole_linear", "vol_linear", "lichtenecker", "cm", "bruggeman", "looyenga", "power04"]
    z["group"] = z.doi + "|" + z.pair + "|" + z.T_K.astype(str)
    for r in rules:
        z["ae_" + r] = np.abs(z[r] - z.epsilon_meas)
    # system-level MAE: unit = (doi, pair, T) group; also (doi,pair) group over T
    res = {"schema": "innov3.new_mixture_eval/v1",
           "n_new_pairs_evaluated": int(z.pair.nunique()),
           "n_groups_doi_pair_T": int(z.group.nunique()),
           "n_points": int(len(z)),
           "rules_point_MAE": {r: float(z["ae_" + r].mean()) for r in rules},
           "rules_group_MAE": {r: float(z.groupby("group")["ae_" + r].mean().mean()) for r in rules},
           "rules_pair_MAE": {r: float(z.groupby("pair")["ae_" + r].mean().mean()) for r in rules},
           "groups": sorted(z.group.unique().tolist()),
           "skipped": skipped,
           "caveats": [
               "new vs the 36-pair development set, but all from the same ThermoML archive",
               "conditional scenario: pure-component epsilon from same-DOI endpoints; V_m from "
               "data/density_v01.csv nearest T within 5 K (measured density)",
               "inorganic gas mixtures and pairs without same-T endpoints/density were excluded",
               "same caveat as dev: volume fraction uses ideal (pure) molar volumes",
           ],
           "status": "NEW_EXTERNAL_SYSTEMS_V1"}
    z.to_csv(OUT / "new_mixture_predictions.csv", index=False)
    (OUT / "new_mixture_eval.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                               encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False)[:2500])
    print(pd.DataFrame(groups).to_string()[:2500])


if __name__ == "__main__":
    main()
