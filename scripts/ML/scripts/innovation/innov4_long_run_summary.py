#!/usr/bin/env python
"""INNOVATION-4: long-run (2 ns methanol / 1 ns bromobenzene) summary vs short runs.

Reads all md_*.json result files in outputs/innovation/innov4/ and prints a
comparison table by system and production length, including n_eff and block SD.

Output: outputs/innovation/innov4/md_long_run_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"
OUT = INN4 / "md_long_run_summary.json"


def main():
    rows = []
    for f in sorted(INN4.glob("md_*.json")):
        try:
            d = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue
        res = d.get("results")
        if not isinstance(res, list):
            continue
        for r in res:
            if not isinstance(r, dict) or "epsilon_md" not in r:
                continue
            rows.append({"file": f.name, "system": r.get("system"),
                         "seed": r.get("seed"), "n_molecules": r.get("n_molecules"),
                         "production_ps": r.get("production_ps"),
                         "epsilon_md": r.get("epsilon_md"),
                         "epsilon_block_sd": r.get("epsilon_block_sd"),
                         "kirkwood_g": r.get("kirkwood_g"),
                         "tau_int_samples": r.get("tau_int_samples"),
                         "n_eff": r.get("n_eff"),
                         "epsilon_experimental": r.get("epsilon_experimental")})
    rows.sort(key=lambda x: (x["system"], x["production_ps"] or 0, x["seed"] or 0))
    out = {"schema": "innov4.long_run_summary/v1", "rows": rows,
           "note": "all MD runs (fixed-charge OpenFF/NAGL, 200 ps class preflight plus 600 ps "
                   "and long runs); not converged until n_eff is large and seeds agree"}
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    for x in rows:
        print(x)


if __name__ == "__main__":
    main()
