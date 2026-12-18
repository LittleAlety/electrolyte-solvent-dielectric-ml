#!/usr/bin/env python3
"""UER053/UER054 zero-compute: HOMO/LUMO reference dependence and gap
redundancy on CORE239 (frozen handoff table).

Checks:
* gap == LUMO - HOMO per method (definition consistency);
* absolute-value vs difference: cross-method differences of HOMO, LUMO and gap;
* redundancy: correlation of gap with HOMO/LUMO and collinearity (R^2 of gap on
  HOMO and LUMO separately and jointly);
* reference dependence: same molecule, different method/reference.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
SRC = REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/core239_microphysics.csv"

METHODS = {
    "gfn2": ("gfn2_homo_ev", "gfn2_lumo_ev", "gfn2_gap_ev"),
    "orca_sp": ("orca_sp_homo_ev", "orca_sp_lumo_ev", "orca_sp_gap_ev"),
    "orca_opt": ("orca_opt_homo_ev", "orca_opt_lumo_ev", "orca_opt_gap_ev"),
}


def r2(y, x):
    m = y.notna() & x.notna()
    if m.sum() < 3:
        return float("nan")
    return float(np.corrcoef(y[m], x[m])[0, 1] ** 2)


def main() -> int:
    df = pd.read_csv(SRC, dtype={"inchikey": str})
    out = {"schema": "uer.gap_analysis/1.0", "source": str(SRC.relative_to(REPO)),
           "methods": {}}
    for name, (h, l, g) in METHODS.items():
        sub = df[[h, l, g]].dropna()
        gap_calc = sub[l] - sub[h]
        resid = (sub[g] - gap_calc).abs()
        out["methods"][name] = {
            "n_complete": int(len(sub)),
            "gap_equals_lumo_minus_homo_max_abs": float(resid.max()),
            "gap_definition_consistent": bool(resid.max() < 1e-6),
            "mean_homo": float(sub[h].mean()), "mean_lumo": float(sub[l].mean()),
            "mean_gap": float(sub[g].mean()),
            "r2_gap_on_homo": r2(sub[g], sub[h]),
            "r2_gap_on_lumo": r2(sub[g], sub[l]),
        }
    # cross-method absolute vs difference
    pairs = [("gfn2", "orca_opt"), ("orca_sp", "orca_opt"), ("gfn2", "orca_sp")]
    out["cross_method"] = []
    for a, b in pairs:
        ha, la, ga = METHODS[a]
        hb, lb, gb = METHODS[b]
        for label, ca, cb in (("homo", ha, hb), ("lumo", la, lb), ("gap", ga, gb)):
            m = df[ca].notna() & df[cb].notna()
            d = df.loc[m, ca] - df.loc[m, cb]
            out["cross_method"].append({
                "a": a, "b": b, "quantity": label, "n": int(m.sum()),
                "mae": float(d.abs().mean()), "mean_signed": float(d.mean()),
                "max_abs": float(d.abs().max()),
                "corr": float(np.corrcoef(df.loc[m, ca], df.loc[m, cb])[0, 1]),
            })
    # joint collinearity: regress gap on homo+lumo (linear) -> R2
    sub = df[["gfn2_homo_ev", "gfn2_lumo_ev", "gfn2_gap_ev"]].dropna()
    X = np.column_stack([np.ones(len(sub)), sub["gfn2_homo_ev"], sub["gfn2_lumo_ev"]])
    beta, *_ = np.linalg.lstsq(X, sub["gfn2_gap_ev"].to_numpy(), rcond=None)
    pred = X @ beta
    ss = ((sub["gfn2_gap_ev"] - pred) ** 2).sum()
    st = ((sub["gfn2_gap_ev"] - sub["gfn2_gap_ev"].mean()) ** 2).sum()
    out["gfn2_gap_joint_r2_on_homo_lumo"] = float(1 - ss / st)
    out["gfn2_gap_linear_coef"] = {"const": float(beta[0]), "homo": float(beta[1]),
                                   "lumo": float(beta[2])}
    out["note"] = ("gap is a deterministic difference of HOMO/LUMO in the same "
                   "Hamiltonian; it is not an independent physical observable. "
                   "Retrospective frozen evidence only; no experiment.")
    (OUT / "UER053_054_GAP_ANALYSIS.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(out["methods"], indent=1))
    for row in out["cross_method"]:
        print(row)
    print("joint r2", out["gfn2_gap_joint_r2_on_homo_lumo"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
