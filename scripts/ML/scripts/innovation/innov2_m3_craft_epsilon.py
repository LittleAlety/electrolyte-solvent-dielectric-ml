#!/usr/bin/env python
"""INNOVATION-2 round 3: M3 = CRAFT-epsilon baseline on the n=79 matched set.

CRAFT-epsilon (Muller, conformer-resolved atom/fragment theory): runs GFN2-xTB
conformer ensembles; we use the public wheel + local xtb 6.7.1 binary.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
EXP = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
DIEL = ROOT / "data/dielectric_v04.csv"
OUT = ROOT / "outputs/innovation/innov2"
XTB = r"E:/orca_ascii_611/xtb-6.7.1pre/xtb.exe"


def main():
    import craft_epsilon as ce

    smi = {r["inchikey"]: r.get("smiles") for r in
           csv.DictReader(open(DIEL, encoding="utf-8"))}
    rows = list(csv.DictReader(open(EXP, encoding="utf-8")))
    out_rows = []
    for i, r in enumerate(rows):
        s = smi.get(r["inchikey"])
        rec = {"name": r["name"], "inchikey": r["inchikey"], "T": float(r["T_K"]),
               "eps_exp": float(r["epsilon"]), "smiles": s}
        t0 = time.time()
        try:
            res = ce.predict(s, xtb_binary=XTB)
            rec.update({"M3_eps": res["epsilon"], "M3_eps_inf": res["eps_inf"],
                        "M3_mu_eff_D": res["mu_eff_rms_D"], "M3_class": res["class"],
                        "M3_n_conf": res["n_conformers"], "status": "ok"})
        except Exception as e:  # noqa: BLE001
            rec.update({"M3_eps": None, "status": "ERROR: %s" % e})
        rec["seconds"] = round(time.time() - t0, 2)
        out_rows.append(rec)
        print("%d/%d %-26s %s" % (i + 1, len(rows), r["name"], rec["status"]), flush=True)

    ok = [r for r in out_rows if r["M3_eps"] is not None]
    import math
    def m(y, p):
        e = [a - b for a, b in zip(y, p)]
        return {"n": len(e), "MAE": sum(abs(x) for x in e) / len(e),
                "RMSE": math.sqrt(sum(x * x for x in e) / len(e)),
                "bias": sum(e) / len(e)}
    res = {
        "schema": "innov2.m3_craft_epsilon/v1",
        "n": len(out_rows), "n_ok": len(ok),
        "note": "CRAFT-epsilon public model, xtb 6.7.1; predicts at 298.15 K from SMILES",
        "M3_metrics": m([r["eps_exp"] for r in ok], [r["M3_eps"] for r in ok]),
        "rows": out_rows,
    }
    (OUT / "innov2_m3_craft_epsilon.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    with (OUT / "innov2_m3_craft_epsilon.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(out_rows)
    print(json.dumps(res["M3_metrics"]))


if __name__ == "__main__":
    sys.exit(main())
