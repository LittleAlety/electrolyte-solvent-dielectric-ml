#!/usr/bin/env python3
"""OR-P5 (exploratory): orbital-energy vs Gibbs free-energy coordination shift.

D_G   = D_coord (free energy, from the unified WP-A1 table)
D_orb = eps_HOMO(M) - eps_HOMO(LiM_plus)   (Koopmans oxidation analogue)

EXPLORATORY: this was computed before any pre-registration, so it is reported as
exploratory evidence, never as a confirmatory test.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a5_20261217"
UNIFIED = (REPO / "outputs" / "physics_completion" / "open_research"
           / "wp_a1_20261217" / "unified_physical_response.csv")


def main() -> int:
    with UNIFIED.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    def f(r, k):
        try:
            return float(r[k])
        except (TypeError, ValueError):
            return None

    recs = []
    for r in rows:
        m, lp = f(r, "HOMO_m_ev"), f(r, "HOMO_lim_plus_ev")
        mp, l2 = f(r, "HOMO_m_plus_ev"), f(r, "HOMO_lim_2plus_ev")
        dg = f(r, "D_coord_ev")
        if None in (m, lp, mp, l2, dg):
            continue
        recs.append({
            "molecule": r["molecule"], "cohort": r["cohort"],
            "D_G_ev": dg,
            "D_orb_ev": m - lp,
            "D_orb2_ev": (lp - l2) - (m - mp),
        })
    dg = np.array([x["D_G_ev"] for x in recs])
    do = np.array([x["D_orb_ev"] for x in recs])
    do2 = np.array([x["D_orb2_ev"] for x in recs])
    out = {
        "schema": "open_research.orp5.orbital_vs_free/v1",
        "status": "EXPLORATORY_NOT_PREREGISTERED",
        "n": len(recs),
        "D_G": {"mean": float(dg.mean()), "min": float(dg.min()), "max": float(dg.max())},
        "D_orb": {"mean": float(do.mean()), "min": float(do.min()), "max": float(do.max())},
        "ratio_orb_over_G": float(do.mean() / dg.mean()),
        "pearson_D_G_vs_D_orb": float(np.corrcoef(dg, do)[0, 1]),
        "mean_abs_diff_ev": float(np.mean(np.abs(do - dg))),
        "pearson_D_G_vs_D_orb2": float(np.corrcoef(dg, do2)[0, 1]),
        "sign_conflicts": [x["molecule"] for x in recs
                           if (x["D_G_ev"] > 0) != (x["D_orb_ev"] > 0)],
        "rows": recs,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "orp5_orbital_vs_free.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("n=%d  ratio=%.2f  r=%.3f  sign_conflicts=%s"
          % (out["n"], out["ratio_orb_over_G"], out["pearson_D_G_vs_D_orb"],
             out["sign_conflicts"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
