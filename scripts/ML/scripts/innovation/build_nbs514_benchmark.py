#!/usr/bin/env python
"""INNOVATION-1: build a compilation-disjoint NBS Circular 514 static-dielectric
benchmark for neutral liquids, and check its internal consistency against CORE.

Source: data/processed/nbs514_structure_candidates.csv (215 structure-resolved
compounds from NBS Circ. 514; original scans data/interim/nbs514_organic_part1-4.csv).

Selection for the new benchmark:
  * InChIKey NOT in data/dielectric_v04.csv (compilation-disjoint from the CORE set)
  * frequency_dependent entries excluded (frequency_note present -> not static)
  * static (no frequency_note), resolved structure (SMILES + InChIKey), formula match
Chemistry exclusions from the electrolyte candidate pool (aliphatic halogen, nitro,
aldehyde...) are KEPT but recorded as flags: they restrict electrolyte use, not the
validity of the dielectric measurement.

Also quantifies the consistency of NBS514 vs CORE on the 121 overlapping molecules
(nearest temperature within 5 K).

Outputs (outputs/innovation/innov1/):
  nbs514_independent_benchmark_v1.csv
  nbs514_independent_benchmark_v1.json
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov1"
NB = ROOT / "data/processed/nbs514_structure_candidates.csv"
DIEL = ROOT / "data/dielectric_v04.csv"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    nb = pd.read_csv(NB)
    die = pd.read_csv(DIEL)

    nb["freq_dependent"] = nb["selection_exclusion"].fillna("").str.contains("frequency_dependent")
    nb["is_core"] = nb["inchikey"].isin(set(die["inchikey"]))

    # ---- benchmark = compilation-disjoint + static + resolved structure ----
    bm = nb[(~nb["is_core"]) & (~nb["freq_dependent"])].copy()
    bm = bm[bm["smiles"].notna() & bm["inchikey"].notna() & (bm["formula_match"] == True)]  # noqa: E712
    bm = bm.sort_values("inchikey").reset_index(drop=True)
    keep_cols = ["inchikey", "compound_name", "formula", "smiles", "dielectric", "t_C", "T_K",
                 "source_id", "source_page", "source_quality", "selection_exclusion",
                 "alpha_1e5", "alpha_kind", "valid_range_C", "references", "resolution_source"]
    for c in keep_cols:
        if c not in bm.columns:
            bm[c] = ""
    bm["provenance"] = "NBS Circular 514 (doi:10.6028/nbs.circ.514)"
    bm["independence"] = "compilation-disjoint vs dielectric_v04; primary-source independence unverified"
    bm[keep_cols + ["provenance", "independence"]].to_csv(
        OUT / "nbs514_independent_benchmark_v1.csv", index=False)

    # ---- consistency of NBS514 vs CORE on overlapping compounds (nearest T <= 5 K) ----
    ov = nb[nb["is_core"] & (~nb["freq_dependent"])].copy()
    rows = []
    for _, r in ov.iterrows():
        sub = die[die["inchikey"] == r["inchikey"]]
        if sub.empty:
            continue
        dt = (sub["T_K"] - r["T_K"]).abs()
        best = sub.loc[dt.idxmin()]
        if dt.min() <= 5.0:
            rows.append({"inchikey": r["inchikey"], "name": r["compound_name"],
                         "T_nbs": float(r["T_K"]), "eps_nbs": float(r["dielectric"]),
                         "T_core": float(best["T_K"]), "eps_core": float(best["dielectric"])})
    cons = pd.DataFrame(rows)
    cons_dict = {}
    if len(cons):
        dm = cons["eps_nbs"] - cons["eps_core"]
        cons_dict = {"n_matched_T_within_5K": int(len(cons)),
                     "pearson_r": float(np.corrcoef(cons["eps_nbs"], cons["eps_core"])[0, 1]),
                     "median_abs_diff": float(np.median(np.abs(dm))),
                     "max_abs_diff": float(np.max(np.abs(dm))),
                     "n_within_0p1": int((np.abs(dm) <= 0.1).sum()),
                     "n_within_0p5": int((np.abs(dm) <= 0.5).sum())}

    summary = {
        "schema": "innov1.nbs514_benchmark/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "nbs514_structure_candidates_total": int(len(nb)),
        "n_core_overlap": int(nb["is_core"].sum()),
        "n_freq_dependent_total": int(nb["freq_dependent"].sum()),
        "n_new_benchmark_molecules": int(len(bm)),
        "n_new_excluded_freq_dependent": int(((~nb["is_core"]) & nb["freq_dependent"]).sum()),
        "benchmark_T_K_range": [float(bm["T_K"].min()), float(bm["T_K"].max())] if len(bm) else None,
        "benchmark_epsilon_range": [float(bm["dielectric"].min()), float(bm["dielectric"].max())] if len(bm) else None,
        "benchmark_source_quality": bm["source_quality"].value_counts().to_dict(),
        "benchmark_chemistry_exclusion_flags": (
            bm["selection_exclusion"].fillna("").str.split("|").explode()
              .replace("", np.nan).dropna().value_counts().to_dict()),
        "consistency_vs_core": cons_dict,
        "caveats": [
            "NBS Circular 514 is an old secondary compilation; values are compilation-disjoint "
            "from dielectric_v04 but primary-source independence is NOT verified",
            "chemistry exclusion flags (aliphatic halogen/nitro/aldehyde...) mean these "
            "compounds were judged unsuitable as electrolyte candidates, not that their "
            "dielectric values are invalid",
            "frequency-dependent entries excluded; only static (no frequency note) kept",
            "NBS514 structure resolution came from PubChem/CACTUS name resolution; "
            "formula_match=True for all candidates",
        ],
        "status": "INDEPENDENT_BENCHMARK_V1",
    }
    (OUT / "nbs514_independent_benchmark_v1.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False)[:2500])


if __name__ == "__main__":
    main()
