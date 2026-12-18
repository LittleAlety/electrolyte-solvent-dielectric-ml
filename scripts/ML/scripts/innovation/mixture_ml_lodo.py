#!/usr/bin/env python
"""INNOVATION-3: leave-one-source (DOI) out evaluation of the mixture GBM-on-
Lichtenecker residual model (stricter than leave-one-pair-out).

Data: dev 36 pairs + new 20 pairs = 56 binary systems (2,572 points), all from the
full ThermoML archive. Each system carries a DOI. LODO holds out ALL systems of a DOI
at once and trains the GBM on the remaining DOIs.

Outputs: outputs/innovation/innov3_new_mixtures/mixture_ml_lodo.json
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
OUT = ROOT / "outputs/innovation/innov3_new_mixtures/mixture_ml_lodo.json"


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
    z = z.rename(columns={"eps1": "e1", "eps2": "e2"})

    cols = ["doi", "unit", "x1", "phi1", "e1", "e2", "epsilon_meas", "water", "contrast"]
    a = pd.concat([d[cols].assign(src="dev"), z[cols].assign(src="new")], ignore_index=True)
    a["ln_e1"] = np.log(a.e1); a["ln_e2"] = np.log(a.e2)
    a["eps_L"] = np.exp(a.phi1 * np.log(a.e1) + (1 - a.phi1) * np.log(a.e2))
    a["eps_M"] = a.x1 * a.e1 + (1 - a.x1) * a.e2
    a["eps_O"] = (a.phi1 * a.e1 ** (1 / 3) + (1 - a.phi1) * a.e2 ** (1 / 3)) ** 3
    feats = ["x1", "phi1", "e1", "e2", "water", "contrast", "ln_e1", "ln_e2"]

    doilist = sorted(a.doi.unique())
    predA = np.zeros(len(a)); predB = np.zeros(len(a))
    for doi in doilist:
        te = (a.doi == doi).to_numpy(); tr = ~te
        if tr.sum() < 20:
            continue
        mA = HistGradientBoostingRegressor(max_iter=200, random_state=0)
        mA.fit(a.loc[tr, feats], a.loc[tr, "epsilon_meas"])
        predA[te] = mA.predict(a.loc[te, feats])
        mB = HistGradientBoostingRegressor(max_iter=200, random_state=0)
        mB.fit(a.loc[tr, feats], a.loc[tr, "epsilon_meas"] - a.loc[tr, "eps_L"])
        predB[te] = a.loc[te, "eps_L"] + mB.predict(a.loc[te, feats])
    a["predA"] = predA; a["predB"] = predB
    names = {"eps_L": "Lichtenecker", "eps_M": "mole_linear", "eps_O": "Looyenga",
             "predA": "GBM_direct", "predB": "GBM_on_Licht_residual"}
    res = {"schema": "innov3.mixture_ml_lodo/v1", "n_dois": int(len(doilist)),
           "n_units": int(a.unit.nunique()), "n_points": int(len(a)),
           "system_equal_MAE": {}, "by_doi_MAE": {}}
    for c, nm in names.items():
        per = a.assign(ae=np.abs(a[c] - a.epsilon_meas)).groupby("unit").ae.mean()
        res["system_equal_MAE"][nm] = {"mean": float(per.mean()), "median": float(per.median())}
        res["by_doi_MAE"][nm] = (a.assign(ae=np.abs(a[c] - a.epsilon_meas))
                                 .groupby("unit").agg(doi=("doi", "first"), ae=("ae", "mean"))
                                 .groupby("doi").ae.mean().round(3).to_dict())
    OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False)[:3000])


if __name__ == "__main__":
    main()
