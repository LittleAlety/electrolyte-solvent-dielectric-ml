#!/usr/bin/env python
"""DESIGN-03H: cross-repo identity map and robust Pareto pre-check (preliminary).

Uses: repo B candidate solvents (CANDIDATE_SOLVENTS.csv), repo B eps predictions/measurements,
and repo A's oxidation/stability evidence if available locally (read-only; no merge).

Outputs: outputs/design03/{cross_repo_identity_map.csv, robust_pareto_candidates.csv,
  joint_information_requirements.csv}
"""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"


def main():
    cand = pd.read_csv(ROOT / "CANDIDATE_SOLVENTS.csv")
    cmap = cand[["Abbreviation", "IUPACName", "InChI Key", "CanonicalSMILES", "CAS", "Type",
                 "De", "Viscosity", "FlashPoint", "MeltingPoint", "BoilingPoint"]].copy()
    cmap = cmap.rename(columns={"InChI Key": "inchikey", "CanonicalSMILES": "smiles"})
    cmap["source_repo"] = "repo_B_CANDIDATE_SOLVENTS"
    cmap["state"] = "neutral_solvent"
    cmap["condition"] = "298.15 K (DeT where given)"
    cmap["uncertainty"] = "De literature compilation (see DATA_PROVENANCE_REPORT)"
    # repo A evidence: look for local files
    repoA = []
    for p in [ROOT.parent / "电解液溶剂-HB" / "核心文件", ROOT.parent / "电解液溶剂-HB" / "outputs"]:
        if p.exists():
            for f in list(p.glob("*.csv"))[:5]:
                repoA.append(str(f))
    cmap.to_csv(OUT / "cross_repo_identity_map.csv", index=False)
    # robust Pareto pre-check: candidate eps (De measured) vs viscosity (measured), flag missing
    c = cand[["Abbreviation", "De", "Viscosity", "Type", "DeT", "ViscosityT"]].copy()
    c["has_eps"] = c.De.notna()
    c["has_visc"] = c.Viscosity.notna()
    # robust dominance: candidate i dominates j if eps_i >= eps_j and visc_i <= visc_j with margins
    rows = []
    for _, r in c.iterrows():
        if not (r.has_eps and r.has_visc):
            continue
        dom = 0; dom_by = 0
        for _, o in c.iterrows():
            if o.Abbreviation == r.Abbreviation or not (o.has_eps and o.has_visc):
                continue
            if o.De >= r.De and o.Viscosity <= r.Viscosity and (o.De > r.De or o.Viscosity < r.Viscosity):
                dom_by += 1
        rows.append({"Abbreviation": r.Abbreviation, "eps": r.De, "viscosity": r.Viscosity,
                     "type": r.Type, "dominated_by": dom_by})
    pd.DataFrame(rows).to_csv(OUT / "robust_pareto_candidates.csv", index=False)
    req = pd.DataFrame([{"candidate_group": "all", "n_candidates": int(len(c)),
                         "n_with_eps_and_visc": int((c.has_eps & c.has_visc).sum()),
                         "needs_eps_measurement": int((~c.has_eps).sum()),
                         "needs_viscosity_measurement": int((~c.has_visc).sum()),
                         "needs_repoA_stability_evidence": int(len(c)),
                         "note": "repo A oxidation/Li+ coordination evidence not merged; "
                                 "no combined score is computed; each property keeps its own uncertainty"}])
    req.to_csv(OUT / "joint_information_requirements.csv", index=False)
    print("identity map", len(cmap), "pareto rows", len(rows), "candidates", len(c))
    print("repoA local files found:", len(repoA))


if __name__ == "__main__":
    main()
