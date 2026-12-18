#!/usr/bin/env python
"""INNOVATION-2 extension: expand the Kirkwood-Frohlich g_eff inversion from the
v7.4 matched set (n=18) to all CORE dielectric molecules that now have matched
density + refractive index from the verified full ThermoML archive and a DFT
gas-phase dipole.

Inputs:
  data/dielectric_v04.csv                       (epsilon, T, SMILES, inchikey)
  outputs/b100/dft_descriptors_b100.csv         (DFT dipole, gap)
  outputs/innovation/innov2/archive_density_ri_records.csv  (full-archive density/RI)

Method (same equations as innov2_g_eff.py):
  eps_inf = n_D^2 ;  g_eff inverted from
  (eps - einf)(2eps + einf) / [eps (einf+2)^2] = N_A rho mu^2 g / (9 M eps0 k T)
  mu = DFT gas-phase dipole;  T/T match tolerance 5 K;  mu >= 0.2 D for identifiability.

Outputs (outputs/innovation/innov2/):
  innov2_expanded_g_eff.csv
  innov2_expanded_g_eff.json
"""

from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
from innov2_g_eff import invert_g, epsilon_from_g, DEBYE, K_B, EPS0, N_A  # noqa: E402

OUT = ROOT / "outputs/innovation/innov2"
DIEL = ROOT / "data/dielectric_v04.csv"
DFT = ROOT / "outputs/b100/dft_descriptors_b100.csv"
REC = OUT / "archive_density_ri_records.csv"
T_TOL = 5.0


def num(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    die = pd.read_csv(DIEL)
    # unique molecule: take the row with lowest temperature (tie: first)
    die = die.sort_values(["inchikey", "T_K"]).drop_duplicates("inchikey", keep="first")
    dft = pd.read_csv(DFT).drop_duplicates("inchikey").set_index("inchikey")

    rec = pd.read_csv(REC)
    # dedupe exact duplicates (inchikey, property, T) by median value
    rec = (rec.groupby(["inchikey", "property", "T_K"], as_index=False)
              .agg(value=("value", "median"), n=("value", "size")))

    rows = []
    skipped = defaultdict(int)
    for _, r in die.iterrows():
        ik = r["inchikey"]
        if ik not in dft.index:
            skipped["no_dft"] += 1
            continue
        mu = num(dft.at[ik, "dft_dipole_D"])
        if mu is None:
            skipped["no_dft_value"] += 1
            continue
        if abs(mu) < 0.2:
            skipped["mu_too_small_not_identifiable"] += 1
            continue
        T = num(r["T_K"]); eps = num(r["dielectric"])
        if T is None or eps is None:
            skipped["no_eps_T"] += 1
            continue
        g = rec[(rec.inchikey == ik)]
        picked = {}
        for prop in ("density", "refractive_index"):
            gq = g[g.property == prop].copy()
            if gq.empty:
                picked[prop] = None
                continue
            gq["dt"] = (gq["T_K"] - T).abs()
            best = gq.sort_values(["dt", "T_K"]).iloc[0]
            if best["dt"] > T_TOL:
                picked[prop] = None
                continue
            picked[prop] = (float(best["value"]), float(best["T_K"]), float(best["dt"]), int(best["n"]))
        if picked["density"] is None:
            skipped["no_density_within_5K"] += 1
            continue
        if picked["refractive_index"] is None:
            skipped["no_RI_within_5K"] += 1
            continue
        rho = picked["density"][0]; nD = picked["refractive_index"][0]
        smi = r.get("smiles")
        m = Chem.MolFromSmiles(smi) if isinstance(smi, str) and smi else None
        if m is None:
            skipped["no_smiles"] += 1
            continue
        mw = Descriptors.MolWt(m)
        einf = nD ** 2
        try:
            g_eff = invert_g(eps, mu, rho, mw / 1000.0, T, einf)
        except Exception:
            skipped["inversion_error"] += 1
            continue
        if not (math.isfinite(g_eff) and g_eff > 0):
            skipped["nonpositive_or_nonfinite_g"] += 1
            continue
        rows.append({
            "inchikey": ik, "name": r.get("name", ""), "T_K": T, "epsilon": eps,
            "mu_D_dft": mu, "density_kg_m3": rho, "density_T_K": picked["density"][1],
            "density_dT": picked["density"][2], "n_D": nD, "n_D_T_K": picked["refractive_index"][1],
            "n_D_dT": picked["refractive_index"][2], "mw_g_mol": mw,
            "eps_inf": einf, "g_eff": g_eff,
            "epsilon_g1_pred": epsilon_from_g(1.0, mu, rho, mw / 1000.0, T, einf),
        })

    z = pd.DataFrame(rows)
    # RDKit descriptors (HBD/HBA/TPSA/LogP) for interpretation
    from rdkit.Chem import rdMolDescriptors, Crippen
    smi_by_ik = die.set_index("inchikey").smiles.to_dict()
    hbd, hba, tpsa, logp = [], [], [], []
    for ik in z.inchikey:
        m = Chem.MolFromSmiles(smi_by_ik.get(ik, "")) if isinstance(smi_by_ik.get(ik), str) else None
        if m is None:
            hbd.append(np.nan); hba.append(np.nan); tpsa.append(np.nan); logp.append(np.nan)
        else:
            hbd.append(rdMolDescriptors.CalcNumHBD(m)); hba.append(rdMolDescriptors.CalcNumHBA(m))
            tpsa.append(rdMolDescriptors.CalcTPSA(m)); logp.append(Crippen.MolLogP(m))
    z["HBD"], z["HBA"], z["TPSA"], z["LogP"] = hbd, hba, tpsa, logp
    z.to_csv(OUT / "innov2_expanded_g_eff.csv", index=False)

    gvals = z.g_eff.to_numpy(float)
    # reference subset from the original v7.4-matched INNOV2 run (paper names) - for comparison
    ref = ROOT / "outputs/innovation/innov2/innov2_polarization.json"
    ref_by_name = {}
    if ref.exists():
        doc = json.loads(ref.read_text(encoding="utf-8"))
        for x in doc.get("per_molecule", []):
            if isinstance(x, dict) and x.get("name"):
                ref_by_name[x["name"]] = x
    matched = z[z.name.isin(ref_by_name)]
    rel_diffs = []
    for _, r in matched.iterrows():
        o = ref_by_name[r["name"]]
        og = num(o.get("g_eff"))
        if og:
            rel_diffs.append(abs(r["g_eff"] - og) / abs(og))
    in_ref = matched

    summary = {
        "schema": "innov2.expanded_g_eff/v1",
        "source": "dielectric_v04 + b100 DFT + full ThermoML archive density/RI",
        "T_tolerance_K": T_TOL,
        "n_molecules_expanded": int(len(z)),
        "n_original_per_molecule": int(len(ref_by_name)),
        "n_original_matched_by_name": int(len(matched)),
        "original_validation_median_rel_diff_g": (float(np.median(rel_diffs)) if rel_diffs else None),
        "g_eff": {"median": float(np.median(gvals)) if len(gvals) else None,
                  "p10": float(np.quantile(gvals, 0.1)) if len(gvals) else None,
                  "p90": float(np.quantile(gvals, 0.9)) if len(gvals) else None,
                  "min": float(gvals.min()) if len(gvals) else None,
                  "max": float(gvals.max()) if len(gvals) else None,
                  "n_gt_1": int((gvals > 1).sum()), "n_lt_1": int((gvals < 1).sum())},
        "epsilon_g1_pred_MAE": float(np.abs(z.epsilon_g1_pred - z.epsilon).mean()) if len(z) else None,
        "epsilon_g1_pred_bias": float((z.epsilon_g1_pred - z.epsilon).mean()) if len(z) else None,
        "g_eff_protic_HBD_gt0": {
            "n": int((z.HBD > 0).sum()),
            "median": float(z.loc[z.HBD > 0, "g_eff"].median()) if len(z) else None},
        "g_eff_nonprotic_HBD_eq0": {
            "n": int((z.HBD == 0).sum()),
            "median": float(z.loc[z.HBD == 0, "g_eff"].median()) if len(z) else None},
        "g_eff_corr": {c: (float(z.g_eff.corr(z[c])) if z[c].notna().sum() > 2 else None)
                       for c in ("HBD", "HBA", "TPSA", "LogP", "mu_D_dft", "n_D", "epsilon")},
        "skipped": dict(skipped),
        "caveats": ["g_eff is an effective correlation parameter in the Kirkwood-Frohlich frame with "
                    "eps_inf = n_D^2, using DFT GAS-PHASE dipole; it is not a true microscopic g",
                    "density/RI may come from a different DOI/temperature within 5 K",
                    "one aromatic/protic etc family balance not controlled"],
        "status": "EXPANDED_INVERSION",
    }
    (OUT / "innov2_expanded_g_eff.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    print(z.head(5).to_string())


if __name__ == "__main__":
    main()
