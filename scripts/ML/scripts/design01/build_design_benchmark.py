#!/usr/bin/env python
"""D01-C: build the inverse-design benchmark tasks (frozen before looking at labels).

Task generation (rule frozen in this script; deterministic seed 20261217):
  For each (DOI, pair, T) group in the independent mixture test set with at least
  5 interior points:
    - choose 3 target tasks (x* in {0.3, 0.5, 0.7} nearest measured point);
    - target interval = measured epsilon at x* +/- half-width (0.5, 1.0, 2.0 absolute
      or 5% relative, whichever larger; recorded);
    - allowed composition range [0.10, 0.90];
    - viscosity constraint: NOT_TESTABLE for most mixtures (no viscosity data in the
      mixture archive); recorded as constraint_available=False.
    - information budget: 0, 1, or 3 mixture measurements allowed (in addition to
      pure-component endpoints; for S0 endpoints come from the structure model).

Outputs:
  outputs/design01/inverse_design_tasks.csv
  outputs/design01/inverse_design_benchmark.json   (schema + frozen task stats + sha256)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"
TEST = OUT / "independent_mixture_testset.csv"
TARGET_XS = (0.30, 0.50, 0.70)
HALF_WIDTHS = (0.5, 1.0, 2.0)


def main():
    t = pd.read_csv(TEST)
    t["group"] = t.doi + "|" + t.pair + "|" + t["T"].astype(str)
    rows = []
    seen_targets = set()
    for g, sub in t.groupby("group"):
        sub = sub.sort_values("x1")
        interior = sub[(sub.x1 >= 0.05) & (sub.x1 <= 0.95)]
        if len(interior) < 5:
            continue
        for xstar in TARGET_XS:
            i = int(np.argmin(np.abs(interior.x1.to_numpy() - xstar)))
            r = interior.iloc[i]
            tkey = (g, round(float(r.x1), 4), round(float(r.epsilon_meas), 4))
            if tkey in seen_targets:
                continue  # two x* values mapped to the same measured target point
            seen_targets.add(tkey)
            eps_t = float(r.epsilon_meas)
            for tier in HALF_WIDTHS:
                half = max(tier, 0.05 * eps_t)
                rows.append({
                    "task_id": f"{g}|x*={r.x1:.4f}|tier={tier:.1f}",
                    "group": g, "doi": r.doi, "pair": r.pair,
                    "ik1": r.ik1, "ik2": r.ik2, "n1": r.n1, "n2": r.n2,
                    "T_K": float(r["T"]), "stratum": r.stratum,
                    "x_star": float(r.x1),
                    "eps_target_center": eps_t,
                    "eps_target_lo": eps_t - half, "eps_target_hi": eps_t + half,
                    "half_width": half, "half_width_tier": tier,
                    "allowed_x_min": 0.10, "allowed_x_max": 0.90,
                    "viscosity_constraint": "NOT_TESTABLE",
                    "constraint_available": False,
                    "budget_measurements": 0,
                })
    tasks = pd.DataFrame(rows)
    assert tasks.task_id.nunique() == len(tasks), "task_id must be unique per base task"
    # assign budget variants 0,1,3
    out = []
    for b in (0, 1, 3):
        d = tasks.copy(); d["budget_measurements"] = b
        out.append(d)
    allt = pd.concat(out, ignore_index=True)
    allt.to_csv(OUT / "inverse_design_tasks.csv", index=False)
    h = hashlib.sha256(allt.to_csv(index=False).encode()).hexdigest()
    summary = {
        "schema": "design01.inverse_design_tasks/v1",
        "frozen_at": "2026-12-17",
        "n_tasks": int(len(allt)), "n_base_tasks": int(len(tasks)),
        "n_groups": int(tasks.group.nunique()), "n_pairs": int(tasks.pair.nunique()),
        "n_dois": int(tasks.doi.nunique()),
        "target_xs": list(TARGET_XS), "half_width_tiers": list(HALF_WIDTHS),
        "half_width_rule": "max(tier, 5% of target eps)",
        "allowed_x_range": [0.10, 0.90],
        "budgets": [0, 1, 3],
        "strata": tasks.stratum.value_counts().to_dict(),
        "viscosity_constraint": "NOT_TESTABLE (no mixture viscosity data in the archive)",
        "task_sha256": h,
        "rule": "deterministic: nearest measured interior point to x* in {0.3,0.5,0.7} "
                "(deduplicated: two x* values mapping to the same measured point count once); "
                "target interval = measured eps(x*) +/- max(tier, 5% of eps); "
                "allowed x in [0.10,0.90]; no label-based tuning",
    }
    (OUT / "inverse_design_benchmark.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                      encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
