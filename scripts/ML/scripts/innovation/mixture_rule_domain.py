#!/usr/bin/env python
"""INNOVATION-3: applicability-domain check for mixture-rule selection.

Can a simple composition/chemistry heuristic choose between Lichtenecker and
mole-fraction linear (or other rules) consistently on BOTH the 36-pair development
set and the 23 new (DOI,pair,T) groups?

Features tested: water present; |Delta eps| > 30 or 50; |ln(eps1/eps2)| > 1.
Also reports per-system best-rule counts and the correlation between contrast and
the Lichtenecker-minus-mole-linear MAE difference.

Outputs: outputs/innovation/innov3_new_mixtures/mixture_rule_domain.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DEVPRED = ROOT / "outputs/innov3_mixture/mixture_rules_lobo_predictions.csv"
DEVMAIN = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
NEWPRED = ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv"
OUT = ROOT / "outputs/innovation/innov3_new_mixtures/mixture_rule_domain.json"
RULES = ["mole_linear", "vol_linear", "lichtenecker", "cm", "bruggeman", "looyenga", "power04"]


def main():
    d = pd.read_csv(DEVPRED)
    d["pair"] = d.ik1 + "|" + d.ik2
    d["water"] = d.component_1.str.lower().eq("water") | d.component_2.str.lower().eq("water")
    for r in RULES:
        d["ae_" + r] = np.abs(d[r] - d.epsilon_meas)
    m = pd.read_csv(DEVMAIN); m["pair"] = m.ik1 + "|" + m.ik2
    pure = m.groupby("pair")[["epsilon_1_pure", "epsilon_2_pure"]].first()
    g = d.groupby("pair").agg(water=("water", "first"),
                              **{"ae_" + r: ("ae_" + r, "mean") for r in RULES}).join(pure)
    g["contrast"] = np.abs(np.log(g.epsilon_1_pure / g.epsilon_2_pure))
    g["deps"] = np.abs(g.epsilon_1_pure - g.epsilon_2_pure)

    z = pd.read_csv(NEWPRED)
    z["water"] = z.n1.str.lower().eq("water") | z.n2.str.lower().eq("water")
    z["key"] = z.doi + "|" + z.pair + "|" + z.T_K.astype(str)
    gn = z.groupby("key").agg(water=("water", "first"), eps1=("eps1", "first"), eps2=("eps2", "first"),
                              **{"ae_" + r: ("ae_" + r, "mean") for r in RULES})
    gn["contrast"] = np.abs(np.log(gn.eps1 / gn.eps2))
    gn["deps"] = np.abs(gn.eps1 - gn.eps2)

    def summarise(df, name):
        heur = {}
        for lab, cond in [("water->mole_linear else Licht", df.water),
                          ("deps>30->mole_linear else Licht", df.deps > 30),
                          ("deps>50->mole_linear else Licht", df.deps > 50),
                          ("contrast>1->mole_linear else Licht", df.contrast > 1)]:
            p = np.where(cond, df.ae_mole_linear, df.ae_lichtenecker)
            heur[lab] = round(float(p.mean()), 3)
        best = df[["ae_" + r for r in RULES]].idxmin(axis=1).str.replace("ae_", "")
        out = {"n": int(len(df)),
               "MAE_Lichtenecker": round(float(df.ae_lichtenecker.mean()), 3),
               "MAE_mole_linear": round(float(df.ae_mole_linear.mean()), 3),
               "heuristics": heur,
               "best_rule_counts": best.value_counts().to_dict(),
               "corr_contrast_vs_aeL_minus_aeM": round(float(df.contrast.corr(
                   df.ae_lichtenecker - df.ae_mole_linear)), 3),
               "corr_deps_vs_aeL_minus_aeM": round(float(df.deps.corr(
                   df.ae_lichtenecker - df.ae_mole_linear)), 3)}
        print(name, out)
        return out

    res = {"schema": "innov3.mixture_rule_domain/v1",
           "dev_pairs": summarise(g, "dev"),
           "new_groups": summarise(gn, "new"),
           "conclusion": "No simple heuristic (water / |Delta eps| / contrast thresholds) improves "
                         "both the dev and the new external sets; per-system best rule is heterogeneous. "
                         "Mixture-rule selection needs a richer family-based applicability model."}
    OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
