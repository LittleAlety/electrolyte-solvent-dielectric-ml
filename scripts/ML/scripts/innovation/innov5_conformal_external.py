#!/usr/bin/env python
"""INNOVATION-5: split-conformal external coverage check for M0 and CRAFT-epsilon.

Calibration: n=79 LOOCV absolute residuals for M0 (from innov5_sufficiency_prototype)
and CRAFT-epsilon n=79 residuals (77 in-domain). Use the 90th percentile as the
interval half-width; measure coverage on the external benchmark v2 molecules.

Output: outputs/innovation/innov5/conformal_external_v2.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs/innovation/innov1"
INN2 = ROOT / "outputs/innovation/innov2"
INN5 = ROOT / "outputs/innovation/innov5"


def main():
    m0_internal = json.loads((INN5 / "innov5_sufficiency_prototype.json").read_text(encoding="utf-8"))
    q90_m0 = m0_internal["levels"]["M0"]["conformal_q90_halfwidth"]

    craft = json.loads((INN2 / "craft_epsilon_n79.json").read_text(encoding="utf-8"))["results"]
    tr = pd.read_csv(INN2 / "innov2_expanded_g_eff.csv").set_index("inchikey")
    e_c = np.array([abs(v["epsilon_craft"] - tr.at[k, "epsilon"])
                    for k, v in craft.items()
                    if v.get("status") == "OK" and k in tr.index and v.get("epsilon_craft") is not None])
    q90_craft = float(np.quantile(e_c, 0.9))

    # external benchmark v2: M0
    m0p = pd.read_csv(INN1 / "m0_on_benchmark_v2_predictions.csv")
    m0p = m0p[m0p.abs_err.notna()].copy()
    cov_m0 = float((m0p.abs_err <= q90_m0).mean())
    # CRAFT on benchmark v2
    c2 = json.loads((INN2 / "craft_epsilon_benchmark_v2.json").read_text(encoding="utf-8"))["results"]
    b = pd.read_csv(INN1 / "nbs514_open_benchmark_v2.csv").set_index("inchikey")
    e_v2 = np.array([abs(v["epsilon_craft"] - b.at[k, "epsilon"])
                     for k, v in c2.items()
                     if v.get("status") == "OK" and k in b.index and v.get("epsilon_craft") is not None])
    cov_craft = float((e_v2 <= q90_craft).mean())

    res = {
        "schema": "innov5.conformal_external_v2/v1",
        "M0": {"n_calibration": 79, "q90_halfwidth": q90_m0,
               "n_external": int(len(m0p)), "external_coverage": cov_m0},
        "CRAFT_epsilon": {"n_calibration": int(len(e_c)), "q90_halfwidth": q90_craft,
                          "n_external": int(len(e_v2)), "external_coverage": cov_craft,
                          "external_MAE": float(e_v2.mean())},
        "note": "external benchmark v2 is compilation-disjoint from CORE/v1 (but same "
                "compilations); M0 and CRAFT q90 are calibrated on n=79/n=77 residuals",
        "caveats": ["CRAFT training-set overlap with benchmark v2 unknown; coverage is "
                    "conditional on CRAFT calibration residuals",
                    "intervals are ±q90 (symmetric); 90% nominal",
                    "n=79/n=77 calibration residuals are not independent exchangeable with "
                    "external v2 molecules strictly, but coverage is measured empirically"],
    }
    (INN5 / "conformal_external_v2.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
