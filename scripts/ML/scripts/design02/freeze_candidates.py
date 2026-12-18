#!/usr/bin/env python
"""DESIGN-02D: freeze concrete candidate compositions for the best-validated aprotic
systems (S1 experimental endpoints + classical mixing rules), with predicted eps,
interval, applicability domain, required experiments and risk flags.

Candidates are compositions of KNOWN solvents (not new molecules); no salt/electrolyte
validation.  Viscosity constraint is only available for the 7 systems with same-DOI
viscosity data; for the others it is NOT_TESTABLE.

Outputs: outputs/design02/{design02d_candidates.csv, design02d_candidates.json}
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/design01"))
from mix_utils import rules  # noqa: E402

OUT = ROOT / "outputs/design02"
IN01 = ROOT / "outputs/design01"
TARGETS = [3.0, 5.0, 8.0, 10.0]
Q90_CRAFT = 7.46   # endpoint uncertainty scale (conformal q90 from benchmark v2)
Q90_S1 = 0.5       # empirical design tolerance at tier 0.5 (endpoint error <=0.5)


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["pair"] = t.ik1 + "|" + t.ik2
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    rows = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.stratum.iloc[0] != "aprotic":
            continue
        span = sub.epsilon_meas.max() - sub.epsilon_meas.min()
        if span < 3:
            continue
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        vm1 = float(sub.mw1.iloc[0] / sub.rho1.iloc[0]); vm2 = float(sub.mw2.iloc[0] / sub.rho2.iloc[0])
        xg = np.linspace(0.10, 0.90, 801)
        phig = xg * vm1 / (xg * vm1 + (1 - xg) * vm2)
        rr = rules(xg, phig, e1, e2)
        # choose the rule that is best on this stratum (Looyenga) but report all three
        for target in TARGETS:
            if not (sub.epsilon_meas.min() <= target <= sub.epsilon_meas.max()):
                continue
            rec = {}
            for rule in ("looyenga", "lichtenecker", "mole_linear"):
                arr = rr[rule]
                j = int(np.argmin(np.abs(arr - target)))
                rec[rule] = (float(xg[j]), float(arr[j]))
            x_loo, eps_loo = rec["looyenga"]
            x_lich, eps_lich = rec["lichtenecker"]
            x_mole, eps_mole = rec["mole_linear"]
            rows.append({
                "doi": sub.doi.iloc[0], "pair": sub.pair.iloc[0],
                "component1": sub.n1.iloc[0], "component2": sub.n2.iloc[0],
                "T_K": float(sub["T"].iloc[0]), "stratum": sub.stratum.iloc[0],
                "eps_target": target,
                "x_rec_looyenga": round(x_loo, 4), "eps_pred_looyenga": round(eps_loo, 3),
                "x_rec_lichtenecker": round(x_lich, 4), "eps_pred_lichtenecker": round(eps_lich, 3),
                "x_rec_mole_linear": round(x_mole, 4), "eps_pred_mole_linear": round(eps_mole, 3),
                "rule_spread_in_x": round(max(x_loo, x_lich, x_mole) - min(x_loo, x_lich, x_mole), 4),
                "eps_span_of_system": round(span, 3),
                "endpoint_eps1": round(e1, 3), "endpoint_eps2": round(e2, 3),
                "predicted_interval_lo": round(max(1.0, eps_loo - Q90_S1), 3),
                "predicted_interval_hi": round(eps_loo + Q90_S1, 3),
                "interval_source": "S1 design tolerance delta~0.5 (DESIGN-02A); NOT a statistical CI",
                "viscosity_constraint": "NOT_TESTABLE",
                "validation_status": "RETROSPECTIVE_BLIND_COMPOSITION (held-out DOI curve; no new experiment)",
                "required_experiments": "measure eps(x) at the recommended x and 2 neighbours; measure density/RI; "
                                        "measure viscosity if a viscosity target is imposed",
                "risk_flags": "known solvents; no salt/electrolyte validation; endpoint error must be <=~0.5-1 "
                              "for 80-90% hit (DESIGN-02A); CRAFT-eps endpoint MAE ~4.8 here (too high)",
            })
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "design02d_candidates.csv", index=False)
    summary = {"schema": "design02d.frozen_candidates/v1",
               "n_candidates": int(len(res)),
               "n_systems": int(res.groupby(["doi", "pair"]).ngroups),
               "n_pairs": int(res.pair.nunique()),
               "targets": TARGETS,
               "mean_rule_spread_in_x": float(res.rule_spread_in_x.mean()),
               "note": "compositions of known solvents; S1 endpoints from same-DOI measurements; "
                       "no new experiment; viscosity NOT_TESTABLE except 7 systems (separate DESIGN-02C)"}
    (OUT / "design02d_candidates.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                  encoding="utf-8")
    print(json.dumps(summary, indent=1))
    print(res.head(8)[["component1", "component2", "T_K", "eps_target", "x_rec_looyenga",
                       "eps_pred_looyenga", "rule_spread_in_x"]].to_string())


if __name__ == "__main__":
    main()
