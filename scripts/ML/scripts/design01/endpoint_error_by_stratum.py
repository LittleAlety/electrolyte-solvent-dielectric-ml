#!/usr/bin/env python
"""D01-B: endpoint error decomposition report numbers (all strata + aprotic focus).

Reads outputs/design01/endpoint_error_decomposition.json and the S2 calibration
predictions, and writes a stratified summary table (aprotic / protic / water).

Output: outputs/design01/endpoint_error_by_stratum.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"


def main():
    t = pd.read_csv(OUT / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    res = json.loads((OUT / "endpoint_error_decomposition.json").read_text(encoding="utf-8"))

    # rebuild S0/S1 predictions quickly for per-stratum
    m0 = json.loads((OUT / "testset_endpoint_m0_predictions.json").read_text(encoding="utf-8"))
    t["e1_m0"] = t.ik1.map(m0); t["e2_m0"] = t.ik2.map(m0)
    ok = t.e1_m0.notna() & t.e2_m0.notna() & (t.e1_m0 > 1) & (t.e2_m0 > 1)

    def rule(x, phi, e1, e2, name):
        if name == "mole_linear":
            return x * e1 + (1 - x) * e2
        if name == "lichtenecker":
            return np.exp(phi * np.log(e1) + (1 - phi) * np.log(e2))
        if name == "looyenga":
            return (phi * e1 ** (1 / 3) + (1 - phi) * e2 ** (1 / 3)) ** 3
        if name == "cm":
            c1 = (e1 - 1) / (e1 + 2); c2 = (e2 - 1) / (e2 + 2)
            c = phi * c1 + (1 - phi) * c2
            return (1 + 2 * c) / (1 - c)
        raise KeyError(name)

    out = {}
    for strat in ("aprotic", "protic", "water"):
        sub = t[t.stratum == strat]
        if len(sub) == 0:
            continue
        d = {"n_rows": int(len(sub)), "n_pairs": int(sub.pair.nunique()),
             "n_groups": int(sub.group.nunique()), "S0": {}, "S1": {}}
        for name in ("mole_linear", "lichtenecker", "looyenga", "cm"):
            s1 = rule(sub.x1, sub.phi1, sub.eps1, sub.eps2, name)
            d["S1"][name] = {"group_MAE": float(pd.Series(np.abs(s1 - sub.epsilon_meas))
                                                 .groupby(sub.group.values).mean().mean()),
                             "point_MAE": float(np.abs(s1 - sub.epsilon_meas).mean())}
            s0 = rule(sub.x1, sub.phi1, sub.e1_m0.fillna(sub.eps1), sub.e2_m0.fillna(sub.eps2), name)
            d["S0"][name] = {"group_MAE": float(pd.Series(np.abs(s0 - sub.epsilon_meas))
                                                 .groupby(sub.group.values).mean().mean()),
                             "point_MAE": float(np.abs(s0 - sub.epsilon_meas).mean())}
        out[strat] = d
    res["by_stratum"] = out
    (OUT / "endpoint_error_by_stratum.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                       encoding="utf-8")
    for s, d in out.items():
        print(s, "n", d["n_rows"], "pairs", d["n_pairs"])
        for c in ("S0", "S1"):
            print(" ", c, {k: round(v["group_MAE"], 2) for k, v in d[c].items()})


if __name__ == "__main__":
    main()
