#!/usr/bin/env python
"""INNOVATION-6 first pass: preliminary solvent screening and binary mixture design
from the COMBAT measured-property compilation (56 solvents).

This is a SCREENING DEMONSTRATOR, not a validated design. It uses measured COMBAT
properties (De = static relative permittivity, Viscosity, FlashPoint, MeltingPoint,
BoilingPoint, Density, Refraction, DN, DFT binding energies) - no model-predicted
dielectric values are used as design inputs, except the mixture composition solve.

Screening rules (stated explicitly):
  high-eps co-solvent : 15 <= De <= 50, viscosity <= 3, flash >= 60 C, mp <= 25 C, bp >= 80 C
  low-visc dilatant   : De <= 12, viscosity <= 1.5, flash >= 30 C, mp <= 25 C, bp >= 80 C
  Pareto front        : among eligible liquids with all four properties present,
                        maximise De, maximise FlashPoint, minimise Viscosity
Conflicts NMA / ACN (COMBAT De vs dielectric_v04 differ by >15) are excluded from
screening and flagged.

Mixture design: for 5 (co-solvent, diluent) pairs, solve the mole fraction x of the
co-solvent so that Lichtenecker and Looyenga predict epsilon_target = 20 at 298 K
(using pure-component V_m from measured density and MW).

Outputs:
  CANDIDATE_SOLVENTS.csv            (at repo root, the required deliverable)
  outputs/innovation/innov6/innov6_candidates.csv
  outputs/innovation/innov6/innov6_mixture_design.csv
  outputs/innovation/innov6/innov6_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov6"
COMBAT = ROOT / "data/external_raw/combat/data.csv"
TARGET_EPS = 20.0
CONFLICTS = {"NMA", "ACN"}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = pd.read_csv(COMBAT)
    c["excluded_conflict"] = c.Abbreviation.isin(CONFLICTS)
    c["Vm_cm3_mol"] = c.MolecularWeight / c.Density  # density likely g/cm3
    d = c[~c.excluded_conflict].copy()

    # screening
    A = (d.De.between(15, 50)) & (d.Viscosity <= 3) & (d.FlashPoint >= 60) & \
        (d.MeltingPoint <= 25) & (d.BoilingPoint >= 80)
    B = (d.De <= 12) & (d.Viscosity <= 1.5) & (d.FlashPoint >= 30) & \
        (d.MeltingPoint <= 25) & (d.BoilingPoint >= 80)

    q = d[d.De.notna() & d.Viscosity.notna() & d.FlashPoint.notna() &
          d.MeltingPoint.notna() & d.BoilingPoint.notna()].copy()
    q = q[(q.MeltingPoint <= 25) & (q.BoilingPoint >= 80) & (q.Viscosity <= 20)]
    front_idx = []
    for i, r in q.iterrows():
        dom = ((q.De >= r.De) & (q.FlashPoint >= r.FlashPoint) & (q.Viscosity <= r.Viscosity) &
               ((q.De > r.De) | (q.FlashPoint > r.FlashPoint) | (q.Viscosity < r.Viscosity))).any()
        if not dom:
            front_idx.append(i)
    c["role_high_eps"] = A
    c["role_diluent"] = B
    c["in_pareto_front"] = c.index.isin(front_idx)
    cand = c[c.role_high_eps | c.role_diluent | c.in_pareto_front].copy()
    cand["criteria"] = [
        (";".join([k for k, v in (("high_eps", r.role_high_eps), ("diluent", r.role_diluent),
                                  ("pareto_front", r.in_pareto_front)) if v])) for _, r in cand.iterrows()]
    cand["validation_status"] = "SCREENING_ONLY; COMBAT measured compilation; no electrolyte cell validation"
    cand["data_source"] = "COMBAT (data/external_raw/combat/data.csv)"
    keep = ["Abbreviation", "IUPACName", "InChI Key", "CanonicalSMILES", "CAS", "Type",
            "De", "DeT", "Viscosity", "ViscosityT", "FlashPoint", "MeltingPoint",
            "BoilingPoint", "Density", "Refraction", "Vm_cm3_mol", "DN", "BE_Salt",
            "BE_PS", "Li - X (Solvent)", "Dissociation", "Bridging", "criteria",
            "in_pareto_front", "excluded_conflict", "validation_status", "data_source"]
    cand["Excluded_conflict"] = cand["excluded_conflict"]
    cand[keep].to_csv(OUT / "innov6_candidates.csv", index=False)
    cand[keep].to_csv(ROOT / "CANDIDATE_SOLVENTS.csv", index=False)

    # ---------- mixture design for 5 (co-solvent, diluent) pairs ----------
    by_ab = c.set_index("Abbreviation")
    pairs = [("DMI", "EEE"), ("DMSO", "DEGDME"), ("DMA", "EEE"),
             ("DMF", "DEGDME"), ("TMP", "EEE")]

    def phi_of_x(x, V1, V2):
        return x * V1 / (x * V1 + (1 - x) * V2)

    def eps_licht(x, e1, e2, V1, V2):
        ph = phi_of_x(x, V1, V2)
        return float(np.exp(ph * np.log(e1) + (1 - ph) * np.log(e2)))

    def eps_loo(x, e1, e2, V1, V2):
        ph = phi_of_x(x, V1, V2)
        return float((ph * e1 ** (1 / 3) + (1 - ph) * e2 ** (1 / 3)) ** 3)

    mixt = []
    for a, b in pairs:
        ra, rb = by_ab.loc[a], by_ab.loc[b]
        e1, e2 = float(ra.De), float(rb.De)
        V1, V2 = float(ra.Vm_cm3_mol), float(rb.Vm_cm3_mol)
        # find x solving each rule for target eps
        xs = {}
        for nm, fn in (("Lichtenecker", eps_licht), ("Looyenga", eps_loo)):
            f = lambda x: fn(x, e1, e2, V1, V2) - TARGET_EPS
            if f(0.0) * f(1.0) < 0:
                xs[nm] = float(brentq(f, 0.0, 1.0))
            else:
                xs[nm] = None
        # predicted eps of the other rule at the Lichtenecker x
        if xs["Lichtenecker"] is not None:
            xL = xs["Lichtenecker"]
            eps_loo_at_xL = eps_loo(xL, e1, e2, V1, V2)
        else:
            xL = None; eps_loo_at_xL = None
        if xs["Looyenga"] is not None:
            xO = xs["Looyenga"]
            eps_licht_at_xO = eps_licht(xO, e1, e2, V1, V2)
        else:
            xO = None; eps_licht_at_xO = None
        mixt.append({
            "cosolvent": a, "diluent": b, "eps_cosolv": e1, "eps_diluent": e2,
            "V_cosolv_cm3_mol": round(V1, 2), "V_diluent_cm3_mol": round(V2, 2),
            "target_eps": TARGET_EPS,
            "x_cosolv_Lichtenecker": round(xL, 3) if xL is not None else None,
            "eps_Licht_at_xL": TARGET_EPS if xL is not None else None,
            "eps_Looyenga_at_xL": round(eps_loo_at_xL, 2) if eps_loo_at_xL is not None else None,
            "x_cosolv_Looyenga": round(xO, 3) if xO is not None else None,
            "eps_Licht_at_xO": round(eps_licht_at_xO, 2) if eps_licht_at_xO is not None else None,
            "note": "non-ideal deviation unknown; INNOV3 external/internal tests do NOT "
                    "establish which mixing rule applies to these specific pairs",
        })
    md = pd.DataFrame(mixt)
    md.to_csv(OUT / "innov6_mixture_design.csv", index=False)

    summary = {
        "schema": "innov6.screen/v1",
        "source": "COMBAT measured properties (56 solvents; NMA/ACN De conflicts excluded)",
        "criteria": {"high_eps": "15<=De<=50, viscosity<=3, flash>=60C, mp<=25C, bp>=80C",
                     "diluent": "De<=12, viscosity<=1.5, flash>=30C, mp<=25C, bp>=80C",
                     "pareto": "max De, max FlashPoint, min Viscosity (eligible liquids)"},
        "n_screened_pool": int(len(d)),
        "n_high_eps": int(A.sum()), "n_diluent": int(B.sum()),
        "n_pareto_front": int(len(front_idx)),
        "n_candidate_rows": int(len(cand)),
        "note_target_10_20_not_met": "strict criteria produce only 5 high-eps + 2 diluent; "
        "we report the true count and do not pad with unverified predictions",
        "mixture_pairs": pairs, "epsilon_target": TARGET_EPS,
        "caveats": ["COMBAT is a secondary compilation with 2 known De conflicts (NMA, ACN)",
                    "measured pure-solvent properties do not equal electrolyte performance; "
                    "no salt/conductivity/cycle-life data",
                    "no new synthesis/original candidate claim - all molecules are known solvents",
                    "mixture predictions are conditional on pure-component epsilon at 298 K; "
                    "non-ideal deviation unknown"],
    }
    (OUT / "innov6_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                            encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    print(cand[["Abbreviation", "De", "Viscosity", "FlashPoint", "MeltingPoint", "criteria"]].to_string())
    print(md.to_string())


if __name__ == "__main__":
    main()
