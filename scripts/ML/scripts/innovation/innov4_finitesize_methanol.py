#!/usr/bin/env python
"""INNOVATION-4: finite-size check of the methanol MD static permittivity.

Compares 60 / 120 / 240 methanol molecules at fixed experimental density, 200 ps
production (+ 30 ps equilibration), with seeds noted.

Inputs (outputs/innovation/innov4/):
  md_methanol_n60_200ps.json     (60 molecules, seed 20261219)
  md_pair_200ps.json             (120 molecules, seed 20261216; methanol row)
  md_pair_200ps_seed20261217.json(120 molecules, seed 20261217; methanol row)
  md_methanol_n240_200ps.json    (240 molecules, seed 20261219)

Output: md_finitesize_methanol.json
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"


def main():
    files = ["md_methanol_n60_200ps.json", "md_pair_200ps.json",
             "md_pair_200ps_seed20261217.json", "md_methanol_n240_200ps.json",
             "md_methanol_n120_seed20261219_200ps.json"]
    rows = []
    for f in files:
        d = json.loads((INN4 / f).read_text(encoding="utf-8"))
        for r in d.get("results", []):
            if r["system"] != "methanol":
                continue
            rows.append({"file": f, "n_molecules": r.get("n_molecules"),
                         "production_ps": r.get("production_ps"), "seed": r.get("seed"),
                         "epsilon_md": r.get("epsilon_md"),
                         "epsilon_block_sd": r.get("epsilon_block_sd"),
                         "kirkwood_g": r.get("kirkwood_g"),
                         "tau_int_samples": r.get("tau_int_samples"),
                         "n_eff": r.get("n_eff"), "wall_seconds": r.get("wall_seconds")})
    by_n = {}
    for r in rows:
        by_n.setdefault(str(r["n_molecules"]), []).append(r["epsilon_md"])
    out = {"schema": "innov4.finitesize_methanol/v1", "rows": rows,
           "epsilon_by_n": {k: {"n_runs": len(v), "values": v,
                                "mean": sum(v) / len(v)} for k, v in by_n.items()},
           "note": "N=60 and N=240 use seed 20261219; the N=120 runs use seeds 20261216/20261217/20261219. "
                   "All at same 200 ps production, 30 ps equilibration, experimental density. "
                   "Same-seed trend (20261219): N=60 12.523, N=120 13.5, N=240 17.057; N=120 across "
                   "3 seeds ranges 13.5-16.65."}
    (INN4 / "md_finitesize_methanol.json").write_text(json.dumps(out, indent=2, ensure_ascii=False),
                                                     encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
