#!/usr/bin/env python
"""Evaluate the CRAFT-epsilon M3 baseline on the n=79 expanded neutral set.

Compares CRAFT-epsilon (GFN2-xTB/ALPB conformer ensemble, structure-only) with our
in-distribution LOOCV results (M0 structure, M1 structure+DFT, M2/M4 conditional).

Outputs:
  outputs/innovation/innov2/craft_epsilon_n79_eval.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
CRAFT = ROOT / "outputs/innovation/innov2/craft_epsilon_n79.json"
OUT = ROOT / "outputs/innovation/innov2/craft_epsilon_n79_eval.json"


def main():
    tr = pd.read_csv(TR).set_index("inchikey")
    d = json.loads(CRAFT.read_text(encoding="utf-8"))["results"]
    rows = []
    for ik, rec in d.items():
        if ik not in tr.index:
            continue
        if rec.get("epsilon_craft") is None or rec.get("status") != "OK":
            continue
        rows.append({"inchikey": ik, "name": tr.at[ik, "name"],
                     "epsilon_exp": float(tr.at[ik, "epsilon"]),
                     "epsilon_craft": float(rec["epsilon_craft"]),
                     "n_conformers": rec.get("n_conformers")})
    z = pd.DataFrame(rows)
    if z.empty:
        print("no CRAFT results yet")
        return
    e = z.epsilon_craft - z.epsilon_exp
    res = {
        "schema": "innov2.craft_epsilon_eval/v1",
        "n_total_n79": int(len(tr)),
        "n_with_craft_ok": int(len(z)),
        "n_failed_or_missing": int(len(tr) - len(z)),
        "MAE": float(np.abs(e).mean()), "RMSE": float(np.sqrt((e ** 2).mean())),
        "bias": float(e.mean()),
        "median_abs_err": float(np.abs(e).median()),
        "n_within_1": int((np.abs(e) <= 1).sum()),
        "n_within_3": int((np.abs(e) <= 3).sum()),
        "reference_LOOCV": {"M0_structure": 11.036, "M1_structure_dft": 9.525,
                            "M2_physical_g1": 7.521, "M4_predict_g": 6.963},
        "note": "CRAFT-epsilon is at 298.15 K only (per package docs); uses GFN2-xTB/ALPB "
                "conformer ensembles; structure-only (comparable to M0/M1, not to conditional M2/M4)",
        "worst_10": z.assign(abs_err=np.abs(e)).nlargest(10, "abs_err")[
            ["name", "epsilon_exp", "epsilon_craft", "abs_err"]].to_dict(orient="records"),
    }
    OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "worst_10"}, indent=1,
                     ensure_ascii=False))
    print("worst:", res["worst_10"][:3])


if __name__ == "__main__":
    main()
