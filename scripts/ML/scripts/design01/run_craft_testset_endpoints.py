#!/usr/bin/env python
"""Run CRAFT-epsilon on the test-set endpoint molecules (59 unique InChIKeys)."""
from __future__ import annotations
import json, time
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"
SMI = OUT / "testset_endpoint_smiles.json"
DEST = OUT / "testset_endpoint_craft_predictions.json"

def main():
    smi = json.loads(SMI.read_text(encoding="utf-8"))
    cache = {}
    if DEST.exists():
        try: cache = json.loads(DEST.read_text(encoding="utf-8"))
        except Exception: cache = {}
    from craft_epsilon import predict
    for i, (ik, s) in enumerate(smi.items()):
        if ik in cache and cache[ik].get("epsilon_craft") is not None:
            continue
        t0 = time.time()
        rec = {"inchikey": ik, "smiles": s}
        try:
            p = predict(s)
            rec.update({"status": "OK", "epsilon_craft": p.get("epsilon"),
                        "n_conformers": p.get("n_conformers"), "eps_inf": p.get("eps_inf")})
        except Exception as e:
            rec.update({"status": "FAILED", "error": f"{type(e).__name__}: {str(e)[:300]}"})
        rec["wall_seconds"] = round(time.time() - t0, 1)
        cache[ik] = rec
        DEST.write_text(json.dumps(cache, indent=1), encoding="utf-8")
        print(i + 1, ik, rec.get("status"), rec.get("epsilon_craft"), rec["wall_seconds"], flush=True)
    print("done", len(cache), "of", len(smi))

if __name__ == "__main__":
    main()
