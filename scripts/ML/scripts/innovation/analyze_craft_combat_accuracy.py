#!/usr/bin/env python
"""CRAFT-epsilon accuracy on COMBAT measured De molecules (incl. the 8 'new' ones).

Output: outputs/innovation/innov6/craft_epsilon_combat_accuracy.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs/innovation/innov1"
INN6 = ROOT / "outputs/innovation/innov6"
CONFLICTS = {"NMA", "ACN"}


def main():
    p = pd.read_csv(INN1 / "combat_m0_predictions.csv")
    c = json.loads((INN6 / "craft_epsilon_combat.json").read_text(encoding="utf-8"))["results"]
    p["craft"] = p["InChI Key"].map(lambda k: c.get(k, {}).get("epsilon_craft"))
    m = p[p.De.notna() & p.craft.notna()].copy()
    m["ae_c"] = (m.craft - m.De).abs()
    m["ae_m"] = (m.eps_pred_M0 - m.De).abs()
    new = m[(~m.in_v04) & (~m.in_nbs514_benchmark)]
    core = m[m.in_v04 | m.in_nbs514_benchmark]
    noconf = m[~m.Abbreviation.isin(CONFLICTS)]
    noconf_new = new[~new.Abbreviation.isin(CONFLICTS)]

    def stat(d):
        return {"n": int(len(d)), "CRAFT_MAE": float(d.ae_c.mean()),
                "CRAFT_median": float(d.ae_c.median()),
                "M0_MAE": float(d.ae_m.mean()) if d.ae_m.notna().any() else None,
                "CRAFT_better": int((d.ae_c < d.ae_m).sum()) if d.ae_m.notna().any() else None,
                "rows": d[["Abbreviation", "De", "eps_pred_M0", "craft", "ae_c", "ae_m"]]
                .round(2).to_dict(orient="records")}

    res = {"schema": "innov2.craft_combat_accuracy/v1",
           "all_measured": stat(m), "excluding_conflicts": stat(noconf),
           "new_8_measured": stat(new), "new_8_excluding_conflicts": stat(noconf_new),
           "core_overlap": stat(core),
           "note": "COMBAT measured De; 'new' = not in v04 and not in NBS514 benchmark. "
                   "NMA/ACN have conflicting literature De and are excluded in the 'excluding_conflicts' stats."}
    (INN6 / "craft_epsilon_combat_accuracy.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    for k in ("all_measured", "excluding_conflicts", "new_8_measured", "core_overlap"):
        d = res[k]
        print(k, {kk: d[kk] for kk in ("n", "CRAFT_MAE", "CRAFT_median", "M0_MAE", "CRAFT_better")})
    print(pd.DataFrame(res["new_8_measured"]["rows"]).to_string())


if __name__ == "__main__":
    main()
