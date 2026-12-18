#!/usr/bin/env python
"""INNOVATION-1/2: external test of the CRAFT-epsilon M3 baseline on the 188-molecule
benchmark v2 (167 NBS514 expansion + 10 PubChem + 7 open_data_1 + 4 open_data_2).

The benchmark v2 molecules are NOT in dielectric_v04 and not in the n=79 training set.
To keep runtime bounded we only run molecules with <= --max-heavy heavy atoms
(default 12; 150 of 188).  Results are cached per InChIKey and resumable.

Output: outputs/innovation/innov2/craft_epsilon_benchmark_v2.json
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BENCH = ROOT / "outputs/innovation/innov1/nbs514_open_benchmark_v2.csv"
OUT = ROOT / "outputs/innovation/innov2/craft_epsilon_benchmark_v2.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-heavy", type=int, default=12)
    args = ap.parse_args()
    b = pd.read_csv(BENCH)
    hev = []
    for s in b.smiles:
        m = Chem.MolFromSmiles(s)
        hev.append(m.GetNumHeavyAtoms() if m is not None else -1)
    b["heavy"] = hev
    b = b[b.heavy <= args.max_heavy].reset_index(drop=True)
    print("selected", len(b), "of benchmark v2 (max heavy", args.max_heavy, ")", flush=True)

    cache = {}
    if OUT.exists():
        try:
            cache = json.loads(OUT.read_text(encoding="utf-8")).get("results", {})
        except Exception:
            cache = {}
    from craft_epsilon import predict
    for i, r in b.iterrows():
        ik = r["inchikey"]
        if ik in cache and cache[ik].get("epsilon_craft") is not None:
            continue
        t0 = time.time()
        rec = {"inchikey": ik, "name": r["name"], "smiles": r["smiles"],
               "heavy": int(r["heavy"]), "T_K": r.get("t_k")}
        try:
            p = predict(r["smiles"])
            rec.update({"status": "OK", "epsilon_craft": p.get("epsilon"),
                        "n_conformers": p.get("n_conformers"),
                        "eps_inf": p.get("eps_inf")})
        except Exception as e:
            rec.update({"status": "FAILED", "error": f"{type(e).__name__}: {str(e)[:300]}"})
        rec["wall_seconds"] = round(time.time() - t0, 1)
        cache[ik] = rec
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps({"results": cache}, indent=2, ensure_ascii=False),
                       encoding="utf-8")
        print(i + 1, ik, rec.get("status"), rec.get("epsilon_craft"), rec["wall_seconds"], flush=True)
    print("done", len(cache), "of", len(b))


if __name__ == "__main__":
    main()
