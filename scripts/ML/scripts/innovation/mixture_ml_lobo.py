#!/usr/bin/env python
"""INNOVATION-3: can a gradient-boosted model beat classical mixing rules on
leave-one-system-out evaluation, using all 56 evaluable binary systems?

Data:
  dev: 36 pairs (2,278 points), outputs/b750_completion/mixtures/mixture_cm_corrected.csv
  new: 23 (DOI,pair,T) groups (294 points), outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv
Combined 59 system units.

Task: predict eps_meas(x) from pure-component eps, composition and a water flag.
Baselines: Lichtenecker / mole-linear / Looyenga / etc. (system-equal MAE).
Models (LOO-system):
  A) HistGradientBoostingRegressor on [x1, phi1, e1, e2, ln e1, ln e2, water, contrast]
  B) GBM on the residual eps_meas - eps_Lichtenecker, then add back.
Report system-equal MAE (mean of per-unit MAE), and compare with baselines.

Outputs: outputs/innovation/innov3_new_mixtures/mixture_ml_lobo.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
NEW = ROOT / "outputs/innovation/innov3_new_mixtures/new_mixture_predictions.csv"
OUT = ROOT / "outputs/innovation/innov3_new_mixtures/mixture_ml_lobo.json"


def main():
    d = pd.read_csv(DEV).copy()
    d["unit"] = d.ik1 + "|" + d.ik2
    d["water"] = (d.component_1.str.lower() == "water") | (d.component_2.str.lower() == "water")
    d["contrast"] = np.abs(np.log(d.epsilon_1_pure / d.epsilon_2_pure))
    d = d.rename(columns={"epsilon_1_pure": "e1", "epsilon_2_pure": "e2"})

    z = pd.read_csv(NEW).copy()
    z["unit"] = "new|" + z.doi + "|" + z.pair
    z["water"] = (z.n1.str.lower() == "water") | (z.n2.str.lower() == "water")
    z["contrast"] = np.abs(np.log(z.eps1 / z.eps2))
    z = z.rename(columns={"eps1": "e1", "eps2": "e2", "epsilon_meas": "epsilon_meas",
                          "x1": "x1", "phi1": "phi1"})
    cols = ["unit", "x1", "phi1", "e1", "e2", "epsilon_meas", "water", "contrast"]
    all_ = pd.concat([d[cols].assign(src="dev"), z[cols].assign(src="new")], ignore_index=True)
    all_["eps_L"] = np.exp(all_.phi1 * np.log(all_.e1) + (1 - all_.phi1) * np.log(all_.e2))
    all_["eps_M"] = all_.x1 * all_.e1 + (1 - all_.x1) * all_.e2
    all_["eps_O"] = (all_.phi1 * all_.e1 ** (1 / 3) + (1 - all_.phi1) * all_.e2 ** (1 / 3)) ** 3

    fcols = ["x1", "phi1", "e1", "e2", "water", "contrast"]
    all_["ln_e1"] = np.log(all_.e1); all_["ln_e2"] = np.log(all_.e2)
    fcols2 = fcols + ["ln_e1", "ln_e2"]

    units = all_.unit.unique()
    predA = np.zeros(len(all_)); predB = np.zeros(len(all_))
    for u in units:
        te = (all_.unit == u).to_numpy(); tr = ~te
        mA = HistGradientBoostingRegressor(max_iter=200, random_state=0)
        mA.fit(all_.loc[tr, fcols2], all_.loc[tr, "epsilon_meas"])
        predA[te] = mA.predict(all_.loc[te, fcols2])
        resid = all_.loc[tr, "epsilon_meas"] - all_.loc[tr, "eps_L"]
        mB = HistGradientBoostingRegressor(max_iter=200, random_state=0)
        mB.fit(all_.loc[tr, fcols2], resid)
        predB[te] = all_.loc[te, "eps_L"] + mB.predict(all_.loc[te, fcols2])
    all_["predA"] = predA; all_["predB"] = predB
    for c in ["eps_L", "eps_M", "eps_O", "predA", "predB"]:
        pass
    names = {"eps_L": "Lichtenecker", "eps_M": "mole_linear", "eps_O": "Looyenga",
             "predA": "GBM_direct", "predB": "GBM_on_Licht_residual"}
    res = {"schema": "innov3.mixture_ml_lobo/v1",
           "n_units": int(len(units)), "n_points": int(len(all_)),
           "system_equal_MAE": {}}
    for c, nm in names.items():
        per = all_.assign(ae=np.abs(all_[c] - all_.epsilon_meas)).groupby("unit").ae.mean()
        res["system_equal_MAE"][nm] = {"mean": float(per.mean()),
                                        "median": float(per.median())}
    res["by_source"] = {}
    for src in ("dev", "new"):
        sub = all_[all_.src == src]
        res["by_source"][src] = {nm: float(sub.assign(ae=np.abs(sub[c] - sub.epsilon_meas)).groupby("unit").ae.mean().mean())
                                 for c, nm in names.items()}
    OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
