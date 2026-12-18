#!/usr/bin/env python
"""INNOVATION-4: summarise time-convergence of the MD preflight (200 ps x 2 seeds
vs 600 ps x 1 seed) for methanol / bromobenzene.

Inputs:
  outputs/innovation/innov4/md_pair_200ps.json               (seed 20261216, 200 ps)
  outputs/innovation/innov4/md_pair_200ps_seed20261217.json  (seed 20261217, 200 ps)
  outputs/innovation/innov4/md_pair_600ps_seed20261218.json  (seed 20261218, 600 ps)

Outputs:
  outputs/innovation/innov4/md_time_convergence.json
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"
FILES = ["md_pair_200ps.json", "md_pair_200ps_seed20261217.json",
         "md_pair_600ps_seed20261218.json"]


def main():
    rows = []
    for f in FILES:
        d = json.loads((INN4 / f).read_text(encoding="utf-8"))
        for r in d.get("results", []):
            rows.append({"file": f, "system": r["system"], "seed": r.get("seed"),
                         "production_ps": r.get("production_ps"), "epsilon_md": r.get("epsilon_md"),
                         "epsilon_block_sd": r.get("epsilon_block_sd"),
                         "tau_int_samples": r.get("tau_int_samples"), "n_eff": r.get("n_eff"),
                         "kirkwood_g": r.get("kirkwood_g"),
                         "mu_single_D": r.get("mu_single_D"),
                         "epsilon_experimental": r.get("epsilon_experimental")})
    out = {"schema": "innov4.time_convergence/v1", "rows": rows}
    for s in ("methanol", "Bromobenzene"):
        sub = [r for r in rows if r["system"] == s]
        out[s] = {
            "n_runs": len(sub),
            "eps_values": [r["epsilon_md"] for r in sub],
            "n_eff_values": [r["n_eff"] for r in sub],
            "eps_exp": sub[0]["epsilon_experimental"] if sub else None,
            "run_to_run_range": (max(r["epsilon_md"] for r in sub) - min(r["epsilon_md"] for r in sub)) if sub else None,
        }
    (INN4 / "md_time_convergence.json").write_text(json.dumps(out, indent=2, ensure_ascii=False),
                                                  encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
