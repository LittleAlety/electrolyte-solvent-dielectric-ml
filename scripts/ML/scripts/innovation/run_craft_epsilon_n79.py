#!/usr/bin/env python
"""INNOVATION-2 M3 baseline: run CRAFT-epsilon on the n=79 expanded neutral set.

CRAFT-epsilon (installed package) predicts static relative permittivity at 298.15 K
from SMILES using GFN2-xTB/ALPB conformer ensembles.  Running it fills the previously
NOT-RUN M3 baseline.  Results are cached per InChIKey in the output JSON so the job
can be resumed.

Output: outputs/innovation/innov2/craft_epsilon_n79.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
TR = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIE = ROOT / "data/dielectric_v04.csv"
OUT = ROOT / "outputs/innovation/innov2/craft_epsilon_n79.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--alpha", type=int, default=None, help="(ignored; kept for symmetry)")
    args = ap.parse_args()

    die = pd.read_csv(DIE).drop_duplicates("inchikey").set_index("inchikey")
    tr = pd.read_csv(TR)
    tr["smiles"] = tr.inchikey.map(die.smiles)
    tr = tr.dropna(subset=["smiles"]).reset_index(drop=True)

    cache = {}
    if OUT.exists():
        try:
            cache = json.loads(OUT.read_text(encoding="utf-8")).get("results", {})
        except Exception:
            cache = {}
    from craft_epsilon import predict
    for i, r in tr.iterrows():
        ik = r["inchikey"]
        if ik in cache and cache[ik].get("epsilon_craft") is not None:
            continue
        if args.limit and len(cache) >= args.limit:
            break
        t0 = time.time()
        rec = {"inchikey": ik, "name": r["name"], "smiles": r["smiles"]}
        try:
            p = predict(r["smiles"])
            rec.update({"status": "OK", "epsilon_craft": p.get("epsilon"),
                        "n_conformers": p.get("n_conformers"),
                        "molar_volume_cm3_mol": p.get("molar_volume_298K_cm3_mol"),
                        "eps_inf": p.get("eps_inf")})
        except Exception as e:
            rec.update({"status": "FAILED", "error": f"{type(e).__name__}: {str(e)[:300]}"})
        rec["wall_seconds"] = round(time.time() - t0, 1)
        cache[ik] = rec
        print(i + 1, ik, rec.get("status"), rec.get("epsilon_craft"), rec["wall_seconds"], flush=True)
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps({"results": cache}, indent=2, ensure_ascii=False),
                       encoding="utf-8")
    print("done", len(cache), "of", len(tr))


if __name__ == "__main__":
    import pandas as pd
    main()
