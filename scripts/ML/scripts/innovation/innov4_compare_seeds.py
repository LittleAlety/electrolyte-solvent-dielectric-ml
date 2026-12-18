#!/usr/bin/env python
"""INNOVATION-4: compare the two independent seeds of the 200 ps MD preflight pair.

Inputs:
  outputs/innovation/innov4/md_pair_200ps.json              (seed 20261216)
  outputs/innovation/innov4/md_pair_200ps_seed20261217.json (seed 20261217)

Outputs:
  outputs/innovation/innov4/md_pair_seed_comparison.json
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"


def load(path):
    rows = {}
    if not Path(path).exists():
        return rows
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    for r in d.get("results", []):
        rows[(r["system"], r["seed"])] = r
    return rows


def main():
    a = load(INN4 / "md_pair_200ps.json")
    b = load(INN4 / "md_pair_200ps_seed20261217.json")
    systems = sorted({k[0] for k in a} | {k[0] for k in b})
    out = {"schema": "innov4.seed_comparison/v1", "systems": {}}
    for s in systems:
        ra = [v for k, v in a.items() if k[0] == s]
        rb = [v for k, v in b.items() if k[0] == s]
        if not ra or not rb:
            out["systems"][s] = {"status": "missing_one_seed",
                                 "seed1": [r.get("epsilon_md") for r in ra],
                                 "seed2": [r.get("epsilon_md") for r in rb]}
            continue
        e1 = ra[0]["epsilon_md"]; e2 = rb[0]["epsilon_md"]
        out["systems"][s] = {
            "epsilon_seed1": e1, "epsilon_seed2": e2,
            "mean": round((e1 + e2) / 2, 3),
            "abs_diff": round(abs(e1 - e2), 3),
            "rel_diff_pct": round(abs(e1 - e2) / ((e1 + e2) / 2) * 100, 2),
            "n_eff_seed1": ra[0].get("n_eff"), "n_eff_seed2": rb[0].get("n_eff"),
            "tau_seed1": ra[0].get("tau_int_samples"), "tau_seed2": rb[0].get("tau_int_samples"),
            "g_seed1": ra[0].get("kirkwood_g"), "g_seed2": rb[0].get("kirkwood_g"),
            "epsilon_experimental": ra[0].get("epsilon_experimental"),
            "status": "TWO_SEEDS_PREFLIGHT",
        }
    (INN4 / "md_pair_seed_comparison.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
