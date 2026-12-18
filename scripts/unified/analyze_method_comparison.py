#!/usr/bin/env python3
"""UER051/UER052 zero-compute: compare the four dipole methods and the
polarizability methods against the ORCA-opt reference on the frozen
CORE239 handoff table (core239_microphysics.csv, 239 neutrals).

Retrospective, frozen evidence only; no new quantum chemistry.  Reports MAE,
RMSE, median signed error, Spearman/Pearson correlation and top-10 rank
agreement for each cheaper method vs ORCA-opt.  Also flags molecules where the
methods disagree by more than 1 D (dipole) to identify failure-risk cases.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
SRC = REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/core239_microphysics.csv"

DIPOLE = {
    "gfn2": "gfn2_dipole_D",
    "b3lyp": "b3lyp_dipole_D",
    "orca_sp": "orca_sp_dipole_D",
    "orca_opt": "orca_opt_dipole_D",
}
POL = {
    "gfn2": "gfn2_polarizability_au",
    "orca_sp": "orca_sp_polarizability_au",
    "orca_opt": "orca_opt_polarizability_au",
}


def compare(df, methods, ref_key, name):
    ref = df[ref_key]
    rows = []
    for label, col in methods.items():
        if col == ref_key:
            continue
        m = df[col].notna() & ref.notna()
        x, y = df.loc[m, col].astype(float), ref[m].astype(float)
        d = x - y
        rho = spearmanr(x, y).statistic
        pear = np.corrcoef(x, y)[0, 1]
        # top-10 by value agreement
        top_x = set(x.nlargest(10).index)
        top_y = set(y.nlargest(10).index)
        rows.append({
            "quantity": name, "method": label, "n": int(m.sum()),
            "mae": float(np.mean(np.abs(d))),
            "rmse": float(np.sqrt(np.mean(d ** 2))),
            "median_signed_error": float(np.median(d)),
            "max_abs_error": float(np.max(np.abs(d))),
            "spearman": float(rho), "pearson": float(pear),
            "top10_overlap": len(top_x & top_y),
            "frac_within_0.5": float(np.mean(np.abs(d) <= 0.5)),
            "frac_within_1.0": float(np.mean(np.abs(d) <= 1.0)),
        })
    return rows


def main() -> int:
    df = pd.read_csv(SRC, dtype={"inchikey": str})
    rows = []
    rows += compare(df, DIPOLE, DIPOLE["orca_opt"], "dipole_D")
    rows += compare(df, POL, POL["orca_opt"], "polarizability_au")
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT / "UER051_052_METHOD_COMPARISON.csv", index=False)
    # failure-risk cases: dipole disagreement > 1 D vs orca_opt for any pair
    dip_cols = list(DIPOLE.values())
    spread = df[dip_cols].max(axis=1) - df[dip_cols].min(axis=1)
    risk = df.loc[spread > 1.0, ["inchikey", "name", "family"] + dip_cols].copy()
    risk["dipole_spread_D"] = spread[spread > 1.0]
    risk.to_csv(OUT / "UER051_DIPOLE_FAILURE_RISK.csv", index=False)
    summary = {
        "schema": "uer.method_comparison/1.0",
        "source": str(SRC.relative_to(REPO)),
        "reference": "orca_opt",
        "n_rows": int(len(df)),
        "dipole_complete_case_n": int(df[list(DIPOLE.values())].notna().all(axis=1).sum()),
        "polarizability_complete_case_n": int(df[list(POL.values())].notna().all(axis=1).sum()),
        "dipole_spread_gt_1D_n": int(len(risk)),
        "note": ("retrospective; ORCA-opt is an internal reference (not experiment); "
                 "rank/absolute accuracy separated; no cross-method averaging"),
    }
    (OUT / "UER051_052_METHOD_COMPARISON.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(tab.to_string(index=False))
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
