#!/usr/bin/env python
"""DESIGN-03E: excess dielectric response and interaction classification (analysis).

Outputs: outputs/design03/{excess_dielectric_analysis.csv, interaction_classification.csv}
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design03"
IN01 = ROOT / "outputs/design01"


def main():
    t = pd.read_csv(IN01 / "independent_mixture_testset.csv")
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    # reference: Lichtenecker with density volume fraction
    t["eps_ref"] = np.exp(t.phi1 * np.log(t.eps1) + (1 - t.phi1) * np.log(t.eps2))
    t["excess"] = t.epsilon_meas - t.eps_ref
    rows = []
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        exc = sub.excess
        hbd = sub.hbd1.fillna(0).iloc[0] + sub.hbd2.fillna(0).iloc[0]
        cls = ("aprotic" if sub.stratum.iloc[0] == "aprotic" else
               "water" if sub.stratum.iloc[0] == "water" else
               f"protic_hbd{int(min(hbd,2))}")
        rows.append({"group": g, "doi": sub.doi.iloc[0], "pair": sub.pair.iloc[0],
                     "n1": sub.n1.iloc[0], "n2": sub.n2.iloc[0],
                     "stratum": sub.stratum.iloc[0], "interaction_class": cls,
                     "n": len(sub), "T": float(sub["T"].iloc[0]),
                     "exc_min": float(exc.min()), "exc_max": float(exc.max()),
                     "exc_mean": float(exc.mean()), "exc_abs_max": float(exc.abs().max()),
                     "eps_span": float(sub.epsilon_meas.max() - sub.epsilon_meas.min()),
                     "contrast_rel": float(abs(np.log(sub.eps1.iloc[0] / sub.eps2.iloc[0]))),
                     "hbd_sum": float(hbd)})
    e = pd.DataFrame(rows)
    e.to_csv(OUT / "excess_dielectric_analysis.csv", index=False)
    summary = e.groupby("stratum").agg(
        n_groups=("group", "size"), abs_max_median=("exc_abs_max", "median"),
        abs_max_p90=("exc_abs_max", lambda s: s.quantile(0.9)),
        mean_excess=("exc_mean", "mean")).round(3)
    summary.to_csv(OUT / "interaction_classification.csv")
    print(summary.to_string())
    print(e.sort_values("exc_abs_max", ascending=False).head(8)[
        ["n1", "n2", "stratum", "T", "exc_min", "exc_max", "eps_span"]].to_string())


if __name__ == "__main__":
    main()
