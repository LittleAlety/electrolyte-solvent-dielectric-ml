#!/usr/bin/env python
"""INNOVATION-6 update: use CRAFT-epsilon (M3) to estimate epsilon for COMBAT solvents
that lack a measured dielectric constant, and redo the screening with the epsilon
SOURCE clearly flagged.

- 29/56 COMBAT solvents have measured De (2 conflicts NMA/ACN excluded from stats).
- The other ~27 get a CRAFT-epsilon prediction (model-predicted; NOT measured).
- Screening criteria same as innov6_screen.py.

Outputs:
  outputs/innovation/innov6/innov6_screening_v2.json
  outputs/innovation/innov6/innov6_candidates_v2.csv
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov6"
COMBAT = ROOT / "data/external_raw/combat/data.csv"
CRAFT = OUT / "craft_epsilon_combat.json"
CONFLICTS = {"NMA", "ACN"}


def main():
    c = pd.read_csv(COMBAT)
    d = json.loads(CRAFT.read_text(encoding="utf-8"))["results"]
    c["craft_epsilon"] = c["InChI Key"].map(lambda k: d.get(k, {}).get("epsilon_craft"))
    c["craft_status"] = c["InChI Key"].map(lambda k: d.get(k, {}).get("status"))
    c["excluded_conflict"] = c.Abbreviation.isin(CONFLICTS)
    c["eps_used"] = c.De.where(c.De.notna(), c.craft_epsilon)
    c["eps_source"] = np.where(c.De.notna(), "measured_De", np.where(c.craft_epsilon.notna(), "CRAFT_predicted", "missing"))

    # accuracy of CRAFT where measured De exists (excluding NMA/ACN conflicts)
    m = c[c.De.notna() & (~c.excluded_conflict) & c.craft_epsilon.notna()]
    err = (m.craft_epsilon - m.De)
    acc = {"n": int(len(m)), "MAE": float(np.abs(err).mean()), "bias": float(err.mean()),
           "median_abs": float(np.abs(err).median())} if len(m) else {}

    # screening v2
    A = (c.eps_used.between(15, 50)) & (c.Viscosity <= 3) & (c.FlashPoint >= 60) & \
        (c.MeltingPoint <= 25) & (c.BoilingPoint >= 80)
    B = (c.eps_used <= 12) & (c.Viscosity <= 1.5) & (c.FlashPoint >= 30) & \
        (c.MeltingPoint <= 25) & (c.BoilingPoint >= 80)
    cand = c[A | B].copy()
    keep = ["Abbreviation", "IUPACName", "InChI Key", "CanonicalSMILES", "CAS", "Type",
            "De", "eps_used", "eps_source", "craft_epsilon", "Viscosity", "FlashPoint",
            "MeltingPoint", "BoilingPoint", "Density", "Refraction", "excluded_conflict"]
    cand[keep].to_csv(OUT / "innov6_candidates_v2.csv", index=False)

    res = {"schema": "innov6.screening_v2/v1",
           "CRAFT_vs_measured_De": acc,
           "n_high_eps_A": int(A.sum()), "n_diluent_B": int(B.sum()),
           "n_candidates": int(len(cand)),
           "candidate_sources": cand.eps_source.value_counts().to_dict(),
           "n_missing_eps_after": int(c.eps_used.isna().sum()),
           "criteria": {"high_eps": "15<=eps<=50, viscos<=3, flash>=60, mp<=25, bp>=80",
                        "diluent": "eps<=12, viscos<=1.5, flash>=30, mp<=25, bp>=80"},
           "caveats": ["CRAFT-epsilon is a model prediction for the 27 solvents without "
                       "measured De; marked eps_source=CRAFT_predicted; NOT experimental",
                       "CRAFT training-set overlap with COMBAT unknown",
                       "NMA/ACN measured De conflicts excluded from accuracy stats; they "
                       "have measured De (mis-valued) so eps_used is De for them (flagged)"]}
    (OUT / "innov6_screening_v2.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                 encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False))
    print(cand[["Abbreviation", "eps_used", "eps_source", "Viscosity", "FlashPoint"]].to_string())


if __name__ == "__main__":
    main()
