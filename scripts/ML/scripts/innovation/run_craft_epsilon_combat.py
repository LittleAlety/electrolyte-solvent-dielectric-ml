#!/usr/bin/env python
"""INNOVATION-6/2: run CRAFT-epsilon (M3) on the 56 COMBAT solvents.

- 29 have measured De (used as validation of CRAFT on COMBAT)
- 27 lack De; CRAFT predictions can be used for screening ONLY if clearly flagged
  as model-predicted (never mixed with measured data).

Output: outputs/innovation/innov6/craft_epsilon_combat.json
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
COMBAT = ROOT / "data/external_raw/combat/data.csv"
OUT = ROOT / "outputs/innovation/innov6/craft_epsilon_combat.json"


def main():
    c = pd.read_csv(COMBAT)
    cache = {}
    if OUT.exists():
        try:
            cache = json.loads(OUT.read_text(encoding="utf-8")).get("results", {})
        except Exception:
            cache = {}
    from craft_epsilon import predict
    for i, r in c.iterrows():
        ik = r["InChI Key"]
        if ik in cache and cache[ik].get("epsilon_craft") is not None:
            continue
        t0 = time.time()
        rec = {"inchikey": ik, "abbreviation": r["Abbreviation"], "name": r["IUPACName"],
               "smiles": r["CanonicalSMILES"], "De_measured": None if pd.isna(r["De"]) else float(r["De"])}
        try:
            p = predict(r["CanonicalSMILES"])
            rec.update({"status": "OK", "epsilon_craft": p.get("epsilon"),
                        "n_conformers": p.get("n_conformers")})
        except Exception as e:
            rec.update({"status": "FAILED", "error": f"{type(e).__name__}: {str(e)[:300]}"})
        rec["wall_seconds"] = round(time.time() - t0, 1)
        cache[ik] = rec
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps({"results": cache}, indent=2, ensure_ascii=False), encoding="utf-8")
        print(i + 1, r["Abbreviation"], rec.get("status"), rec.get("epsilon_craft"), rec["wall_seconds"], flush=True)
    print("done", len(cache), "of", len(c))


if __name__ == "__main__":
    main()
