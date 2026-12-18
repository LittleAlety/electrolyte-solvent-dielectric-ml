#!/usr/bin/env python
"""INNOVATION-2 round 7: reconcile the two frameworks.

CRAFT-epsilon uses an effective dipole mu_eff (conformer ensemble, fragment
scaled) and NO explicit g.  We invert g_eff with the DFT gas-phase dipole mu_dft.
If CRAFT's mu_eff already absorbs part of the orientation correlation, then

    g_tilde = g_eff * (mu_dft / mu_eff)^2

should be closer to 1 and less class-dependent than g_eff.  We test that on the
77 common molecules (descriptive): distribution, by H-bond class, correlation
with the descriptors, and how much of g_eff's variance is "explained" by the
mu ratio alone.
"""
from __future__ import annotations

import json
import statistics
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov2"
EXP = OUT / "innov2_expanded_g_eff.csv"
M3 = OUT / "innov2_m3_craft_epsilon.csv"


def main():
    exp = pd.read_csv(EXP).set_index("name")
    m3 = pd.read_csv(M3)
    m3 = m3[m3.M3_eps.notna()].set_index("name")
    d = exp.join(m3[["M3_mu_eff_D", "M3_eps_inf", "M3_class", "M3_eps"]], how="inner")
    mu = d.mu_D_dft.to_numpy(float)
    mue = d.M3_mu_eff_D.to_numpy(float)
    g = d.g_eff.to_numpy(float)
    ratio = (mu / mue) ** 2
    gt = g * ratio
    hbd = d.HBD.to_numpy(int)
    out = {
        "schema": "innov2.framework_reconcile/v1", "n": len(d),
        "mu_ratio_sq": {"median": float(np.median(ratio)),
                        "p10": float(np.percentile(ratio, 10)),
                        "p90": float(np.percentile(ratio, 90))},
        "g_eff": {"median": float(np.median(g)), "iqr": [float(np.percentile(g, 25)),
                                                          float(np.percentile(g, 75))]},
        "g_tilde": {"median": float(np.median(gt)),
                    "iqr": [float(np.percentile(gt, 25)),
                            float(np.percentile(gt, 75))],
                    "frac_within_0.5_of_1": float(np.mean(np.abs(gt - 1) < 0.5))},
        "log_sd": {"g_eff": float(np.std(np.log(g))),
                   "g_tilde": float(np.std(np.log(gt)))},
        "by_class": {},
        "note": ("g_tilde = g_eff * (mu_dft/mu_eff)^2; if CRAFT's mu_eff absorbs part of the "
                 "orientation correlation, g_tilde should be closer to 1 than g_eff"),
    }
    for name, mask in (("protic", hbd > 0), ("nonprotic", hbd == 0)):
        out["by_class"][name] = {
            "n": int(mask.sum()),
            "g_eff_median": float(np.median(g[mask])),
            "g_tilde_median": float(np.median(gt[mask])),
        }
    out["spearman_mu_ratio_vs_g"] = float(np.corrcoef(
        np.argsort(np.argsort(ratio)), np.argsort(np.argsort(g)))[0, 1])
    # correlation of log g with log ratio: how much variance could the dipole be "explaining"
    out["pearson_logratio_vs_logg"] = float(np.corrcoef(np.log(ratio), np.log(g))[0, 1])
    (OUT / "innov2_framework_reconcile.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
