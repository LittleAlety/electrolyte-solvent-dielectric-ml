#!/usr/bin/env python
"""D01-A: freeze development mixture data and build the independent mixture test set.

Development (already used for model selection):
  dev 36 pairs / 13 DOI  (outputs/b750_completion/mixtures/mixture_cm_corrected.csv)
  new 20 pairs / 6 DOI   (outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv)

Independent candidate set (never used for model selection):
  all other mole-fraction binary static dielectric rows in the ThermoML archive
  (parsed_dielectric_rows.csv), with both endpoints available in the same (DOI,pair,T)
  group and non-ionic components.

Water / protic stratification:
  water     : either component is water
  protic    : contains an H-bond donor (HBD>0) but no water
  aprotic   : no HBD, no water

Outputs (outputs/design01/):
  independent_mixture_testset.csv
  independent_mixture_testset.json
  design01_dev_freeze.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"
PARSED = ROOT / "data/raw/thermoml_full/_work/parsed_dielectric_rows.csv"
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
NEW = ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv"
GAS = {"carbon dioxide", "argon", "methane", "propane", "carbon monoxide", "nitrogen",
       "oxygen", "hydrogen", "helium", "neon", "krypton", "xenon", "ethane", "ethene",
       "ethene", "butane", "isobutane"}


def hbd(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    return int(rdMolDescriptors.CalcNumHBD(m))


def parse_comp(s):
    try:
        v = json.loads(s)
    except Exception:
        return None
    for x in v:
        if x.get("kind") == "composition" or "Mole fraction" in str(x.get("name", "")):
            try:
                return float(x.get("value"))
            except Exception:
                return None
    return None


def parse_iks(s):
    try:
        v = json.loads(s)
        return [x.get("standard_inchi_key") for x in v]
    except Exception:
        return []


def parse_names(s):
    try:
        v = json.loads(s)
        return [x.get("common_name") for x in v]
    except Exception:
        return []


def main():
    dev = pd.read_csv(DEV)
    z = pd.read_csv(NEW)
    dev_dois = set(dev.doi.unique())
    used_dois = dev_dois | set(z.doi.unique())
    print("dev DOIs", len(dev_dois), "used DOIs", len(used_dois))

    p = pd.read_csv(PARSED)
    b = p[(p.component_count == 2) & (p.is_dielectric)].copy()
    b = b.rename(columns={"property_value": "epsilon"})
    b["has_mole"] = (b.variables_json.str.contains("Mole fraction", na=False) |
                     b.constraints_json.str.contains("Mole fraction", na=False))
    b = b[b.has_mole].copy()
    b["x"] = b.variables_json.map(parse_comp)
    b = b[b.x.notna()].copy()
    b["T"] = b.temperature_value.astype(float)
    b["eps"] = b.epsilon.astype(float)
    b["iks"] = b.components_json.map(parse_iks)
    b["names"] = b.components_json.map(parse_names)
    b = b[b.iks.map(len) == 2].copy()
    b["ik1"] = b.iks.map(lambda a: a[0])
    b["ik2"] = b.iks.map(lambda a: a[1])
    b["n1"] = b.names.map(lambda a: a[0])
    b["n2"] = b.names.map(lambda a: a[1])
    b = b[~b.doi.isin(used_dois)].copy()
    print("candidate rows", len(b), "DOIs", b.doi.nunique())

    # endpoint groups
    g = b.groupby(["doi", "ik1", "ik2", "T"]).agg(
        n=("x", "size"), xmin=("x", "min"), xmax=("x", "max")).reset_index()
    g["has_end"] = (g.xmin <= 0.02) & (g.xmax >= 0.98)
    keep = g[g.has_end].copy()
    b2 = b.merge(keep[["doi", "ik1", "ik2", "T"]], on=["doi", "ik1", "ik2", "T"])
    # exclude gases
    b2 = b2[~b2.n1.isin(GAS) & ~b2.n2.isin(GAS)].copy()
    # exclude inorganic / ceramic components (e.g. BaTiO3-CaTiO3 solid solutions)
    INORG = r"(barium|calcium|titanium|sodium|potassium|magnesium|aluminium|aluminum|iron|copper|zinc|oxide|chloride|nitrate|sulfate|carbonate\b)"
    bad = (b2.n1.str.contains(INORG, case=False, na=False) |
           b2.n2.str.contains(INORG, case=False, na=False))
    print("inorganic rows excluded", int(bad.sum()))
    b2 = b2[~bad].copy()

    # pure component properties from the same (DOI, pair, T) endpoints
    ends = b2[(b2.x <= 0.02) | (b2.x >= 0.98)].copy()
    # x is the mole fraction of component 1: x=0 is pure component 2, x=1 is pure component 1
    e1 = ends[ends.x >= 0.98].groupby(["doi", "ik1", "ik2", "T"]).eps.median().rename("eps1")
    e2 = ends[ends.x <= 0.02].groupby(["doi", "ik1", "ik2", "T"]).eps.median().rename("eps2")
    b2 = b2.merge(e1, on=["doi", "ik1", "ik2", "T"], how="left").merge(
        e2, on=["doi", "ik1", "ik2", "T"], how="left")
    b2 = b2[b2.eps1.notna() & b2.eps2.notna()].copy()

    # smiles for HBD classification: use resolved test-set endpoint SMILES
    # (outputs/design01/testset_endpoint_smiles.json, built from v04 + ThermoML InChI)
    smi = {}
    for path in (ROOT / "data/dielectric_v04.csv",):
        d = pd.read_csv(path)[["inchikey", "smiles"]].drop_duplicates("inchikey")
        smi.update(d.set_index("inchikey").smiles.to_dict())
    resolved = OUT / "testset_endpoint_smiles.json"
    if resolved.exists():
        smi.update(json.loads(resolved.read_text(encoding="utf-8")))
    b2["smiles1"] = b2.ik1.map(smi)
    b2["smiles2"] = b2.ik2.map(smi)
    b2["hbd1"] = b2.smiles1.map(lambda s: hbd(s) if isinstance(s, str) else None)
    b2["hbd2"] = b2.smiles2.map(lambda s: hbd(s) if isinstance(s, str) else None)
    b2["is_water"] = b2.n1.str.lower().eq("water") | b2.n2.str.lower().eq("water")
    b2["is_protic"] = ((b2.hbd1.fillna(0) > 0) | (b2.hbd2.fillna(0) > 0)) & (~b2.is_water)
    b2["is_aprotic"] = (~b2.is_protic) & (~b2.is_water)
    b2["stratum"] = np.where(b2.is_water, "water",
                             np.where(b2.is_protic, "protic", "aprotic"))

    # volumes / mole fractions: volume fraction from experimental density (<=5 K)
    # phi1 = x1*V1 / (x1*V1 + (1-x1)*V2), V_i = M_i / rho_i
    from rdkit.Chem import Descriptors
    mw = {k: float(Descriptors.MolWt(Chem.MolFromSmiles(v))) for k, v in smi.items() if isinstance(v, str)}
    dens = pd.read_csv(ROOT / "data/density_v01.csv")
    dens = dens[dens["inchikey"].notna() & dens["T_K"].notna() & dens["density_kg_m3"].notna()].copy()
    dens["T_K"] = dens["T_K"].astype(float); dens["density_kg_m3"] = dens["density_kg_m3"].astype(float)
    dg = dens.groupby("inchikey")

    def rho_match(ik, T):
        if ik not in dg.groups:
            return None, None
        sub = dg.get_group(ik)
        dd = (sub["T_K"] - T).abs()
        i = dd.idxmin()
        return float(sub.loc[i, "density_kg_m3"]), float(dd.loc[i])

    r1, r2, dt1, dt2 = [], [], [], []
    for _, row in b2.iterrows():
        a, da = rho_match(row.ik1, float(row["T"])); b, db = rho_match(row.ik2, float(row["T"]))
        r1.append(a); r2.append(b); dt1.append(da); dt2.append(db)
    b2["rho1"] = r1; b2["rho2"] = r2; b2["dT1"] = dt1; b2["dT2"] = dt2
    b2["mw1"] = b2.ik1.map(mw); b2["mw2"] = b2.ik2.map(mw)
    ok = b2.rho1.notna() & b2.rho2.notna() & (b2.dT1 <= 5) & (b2.dT2 <= 5) & b2.mw1.notna() & b2.mw2.notna()
    b2["phi_source"] = np.where(ok, "density", "mole_fraction_fallback")
    vm1 = b2.mw1 / b2.rho1; vm2 = b2.mw2 / b2.rho2
    phi_density = b2.x * vm1 / (b2.x * vm1 + (1 - b2.x) * vm2)
    b2["phi1"] = np.where(ok, phi_density, b2.x)
    b2["phi1_mole"] = b2.x
    print("phi from density rows", int(ok.sum()), "fallback", int((~ok).sum()))
    cols = ["doi", "ik1", "ik2", "n1", "n2", "T", "x", "phi1", "phi1_mole", "phi_source",
            "rho1", "rho2", "dT1", "dT2", "mw1", "mw2", "eps", "eps1", "eps2",
            "is_water", "is_protic", "is_aprotic", "stratum", "hbd1", "hbd2",
            "smiles1", "smiles2"]
    out = b2[cols].rename(columns={"x": "x1", "eps": "epsilon_meas"}).copy()
    out["pair"] = out.ik1 + "|" + out.ik2
    out.to_csv(OUT / "independent_mixture_testset.csv", index=False)

    summary = {
        "schema": "design01.independent_mixture_testset/v1",
        "rows": int(len(out)),
        "pairs": int(out.pair.nunique()),
        "dois": int(out.doi.nunique()),
        "groups_doi_pair_T": int(out.groupby(["doi", "ik1", "ik2", "T"]).ngroups),
        "by_stratum": out.stratum.value_counts().to_dict(),
        "by_stratum_pairs": out.groupby("stratum").pair.nunique().to_dict(),
        "doi_list": sorted(out.doi.unique().tolist()),
        "excluded": "development 36 pairs/13 DOI and innov3 new 20 pairs/6 DOI were excluded; "
                    "gas mixtures excluded; only same-(DOI,pair,T) endpoint groups with both x=0/1 kept",
        "caveat": "same ThermoML archive, new DOIs never used in model selection; "
                  "component pure epsilon taken from same-DOI endpoints (conditional scenario); "
                  "phi1 is the ideal-mixing volume fraction from experimental density (<=5K); "
                  "48 rows (one DOI, 313-333K) fall back to mole fraction (phi_source=mole_fraction_fallback); "
                  "NOTE: 54/59 endpoint molecules are in the CRAFT-epsilon training list (A class)",
        "phi_source": out.phi_source.value_counts().to_dict(),
    }
    (OUT / "independent_mixture_testset.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                          encoding="utf-8")

    freeze = {
        "schema": "design01.dev_freeze/v1",
        "frozen_at": "2026-12-17",
        "development": {"dev_pairs": 36, "dev_dois": sorted(dev_dois),
                        "innov3_new_pairs": 20, "innov3_new_dois": sorted(set(z.doi.unique())),
                        "source_files": ["outputs/b750_completion/mixtures/mixture_cm_corrected.csv",
                                         "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv"]},
        "policy": "development data remain frozen for development; independent test set uses only DOIs never used in any model selection; no re-tuning on the test set",
    }
    (OUT / "design01_dev_freeze.json").write_text(json.dumps(freeze, indent=2, ensure_ascii=False),
                                                 encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
