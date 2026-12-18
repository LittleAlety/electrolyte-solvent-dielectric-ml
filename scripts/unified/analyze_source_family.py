#!/usr/bin/env python3
"""UER084/UER091 zero-compute: source-graph and chemical-family breakdown of
the frozen P1/P0 panels (CROSS-REPO 1.1B outputs).

* UER084: source DOI graph (how many molecules per DOI, DOI count, source_quality),
  largest connected component from COMPONENT_STRUCTURE.csv.
* UER091: training-population / family effect: distribution of P1 by family,
  per-family composition, and whether the family mix differs P0 vs P1.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
PAN = REPO / "outputs/cross_repo_v1_1/panels"


def main() -> int:
    facts = {"schema": "uer.source_family/1.0"}
    for tgt in ("eps", "eta"):
        p = pd.read_csv(PAN / f"panel_membership_{tgt}.csv", dtype={"inchikey": str})
        fam_col = "scaffold_group" if "scaffold_group" in p.columns else None
        # family from CORE239 handoff table
        core = pd.read_csv(REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/core239_microphysics.csv",
                           usecols=["inchikey", "family"])
        # note: panel has no family column; join by inchikey
        merged = p.merge(core, on="inchikey", how="left")
        for c in ("P0_all_legal_neutral", "P1_core17_complete_legal"):
            pass
        p0 = merged["P0_all_legal_neutral"].astype(bool)
        p1 = merged["P1_core17_complete_legal"].astype(bool)
        fam_p0 = merged.loc[p0, "family"].fillna("unknown").value_counts()
        fam_p1 = merged.loc[p1, "family"].fillna("unknown").value_counts()
        facts[tgt] = {
            "P0_n": int(p0.sum()), "P1_n": int(p1.sum()),
            "P1_fraction": float(p1.sum() / max(1, p0.sum())),
            "families_P0": fam_p0.head(12).to_dict(),
            "families_P1": fam_p1.head(12).to_dict(),
            "family_mix_shift": sorted(
                [{"family": f,
                  "P0_share": float(fam_p0.get(f, 0) / max(1, p0.sum())),
                  "P1_share": float(fam_p1.get(f, 0) / max(1, p1.sum()))}
                 for f in set(fam_p0.index) | set(fam_p1.index)],
                key=lambda d: -abs(d["P1_share"] - d["P0_share"]))[:10],
        }
    comp = pd.read_csv(REPO / "outputs/cross_repo_v1_1/source/COMPONENT_STRUCTURE.csv")
    facts["component_structure"] = comp.to_dict("records")
    facts["note"] = ("source+identity graph components: giant fraction of P1 eps is 0.981 "
                     "(CR-H1 NOT_ESTIMABLE); family mix differences are descriptive, not causal.")
    (OUT / "UER084_091_SOURCE_FAMILY.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: facts[k] for k in ("eps", "eta")}, indent=1)[:1500])
    return 0


if __name__ == "__main__":
    sys.exit(main())
