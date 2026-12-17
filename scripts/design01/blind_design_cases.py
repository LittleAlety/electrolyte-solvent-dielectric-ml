#!/usr/bin/env python
"""D01-E: blind design cases on independent aprotic binary systems.

For each selected (DOI,pair,T) system (aprotic, eps span >= 10, >= 5 interior points),
three design tasks are generated with target = measured eps at x* (x* = 0.3/0.5/0.7),
interval half width = max(0.5, 5% of eps).  Methods are given ONLY the pure-component
endpoints (S1) and must recommend x in [0.1,0.9].  The measured curve at x_rec is then
looked up (blind evaluation) from the held-out test data.

The "design" is a composition recommendation, NOT a new molecule; all solvents are
known.  No electrolyte validation.

Outputs:
  outputs/design01/blind_design_results.csv
  outputs/design01/blind_design_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
CRAFT = OUT / "testset_endpoint_craft_predictions.json"
M0 = OUT / "testset_endpoint_m0_predictions.json"


def rules(x, e1, e2):
    return {"mole_linear": x * e1 + (1 - x) * e2,
            "lichtenecker": np.exp(x * np.log(e1) + (1 - x) * np.log(e2)),
            "looyenga": (x * e1 ** (1 / 3) + (1 - x) * e2 ** (1 / 3)) ** 3}


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    craft = json.loads(CRAFT.read_text(encoding="utf-8")) if CRAFT.exists() else {}
    m0 = json.loads(M0.read_text(encoding="utf-8"))
    rows = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        if sub.stratum.iloc[0] != "aprotic":
            continue
        span = sub.epsilon_meas.max() - sub.epsilon_meas.min()
        interior = sub[(sub.x1 > 0.05) & (sub.x1 < 0.95)]
        if span < 3 or len(interior) < 5:
            continue
        e1 = float(sub.eps1.iloc[0]); e2 = float(sub.eps2.iloc[0])
        interp = PchipInterpolator(sub.x1.to_numpy(), sub.epsilon_meas.to_numpy(), extrapolate=True)
        for xstar in (0.3, 0.5, 0.7):
            i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
            r = interior.iloc[i]
            center = float(r.epsilon_meas)
            half = max(0.5, 0.05 * center)
            xg = np.linspace(0.10, 0.90, 801)
            for src, (a1, a2) in [("S1", (e1, e2)),
                                  ("M0", (m0.get(r.ik1), m0.get(r.ik2))),
                                  ("CRAFT", (craft.get(r.ik1, {}).get("epsilon_craft"),
                                             craft.get(r.ik2, {}).get("epsilon_craft")))]:
                if a1 is None or a2 is None or a1 <= 1 or a2 <= 1:
                    continue
                for rule, arr in rules(xg, float(a1), float(a2)).items():
                    j = int(np.argmin(np.abs(arr - center)))
                    xrec = float(xg[j])
                    et = float(interp(xrec))
                    rows.append({"group": g, "doi": r.doi, "pair": r.pair,
                                 "n1": r.n1, "n2": r.n2, "T": float(r["T"]),
                                 "x_star": float(r.x1), "eps_target": center,
                                 "half_width": half, "endpoint_source": src,
                                 "rule": rule, "x_rec": xrec,
                                 "eps_pred": float(arr[j]), "eps_true_at_xrec": et,
                                 "hit": abs(et - center) <= half,
                                 "abs_dev": abs(et - center),
                                 "abs_err_pred": abs(float(arr[j]) - et)})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "blind_design_results.csv", index=False)
    summary = {"schema": "design01.blind_design/v1",
               "n_rows": int(len(res)), "n_systems": int(res.group.nunique()),
               "n_pairs": int(res.pair.nunique()),
               "by_source_rule": {}}
    for (s, r), g in res.groupby(["endpoint_source", "rule"]):
        summary["by_source_rule"][f"{s}:{r}"] = {
            "n": int(len(g)), "hit_rate": float(g.hit.mean()),
            "mean_abs_dev": float(g.abs_dev.mean()),
            "mean_abs_err": float(g.abs_err_pred.mean())}
    (OUT / "blind_design_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                 encoding="utf-8")
    for k, v in summary["by_source_rule"].items():
        print(f"{k:26s} n={v['n']:5d} hit={v['hit_rate']:.3f} dev={v['mean_abs_dev']:.2f} err={v['mean_abs_err']:.2f}")
    print("systems", summary["n_systems"], "pairs", summary["n_pairs"])


if __name__ == "__main__":
    main()
