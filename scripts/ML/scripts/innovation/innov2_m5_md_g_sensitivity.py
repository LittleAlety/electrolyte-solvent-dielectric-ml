#!/usr/bin/env python
"""INNOVATION-2 M5 sensitivity: evaluate M5 (MD g -> KF eps) across all MD runs.

Reads every outputs/innovation/innov4/md_*.json that has a 'results' list with
kirkwood_g, and computes M5 eps for methanol / bromobenzene using the M2/M5
Kirkwood-Frohlich setup (eps_inf = n_D^2, DFT mu, experimental density).

Output: outputs/innovation/innov2/m5_md_g_sensitivity.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs/innovation/innov4"
EXP = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
OUT = ROOT / "outputs/innovation/innov2/m5_md_g_sensitivity.json"
NA = 6.02214076e23; EPS0 = 8.8541878128e-12; KB = 1.380649e-23; DEB = 3.33564e-30


def eps_kf(g, mu_D, rho, mw_g, T, einf):
    mu = mu_D * DEB
    N = NA * rho / (mw_g / 1000.0)
    A = N * mu * mu * g / (9 * EPS0 * KB * T)
    b = einf + A * (einf + 2) ** 2
    return (b + math.sqrt(b * b + 8 * einf * einf)) / 4.0


def main():
    exp = pd.read_csv(EXP).set_index("name")
    rows = []
    for f in sorted(INN4.glob("md_*.json")):
        try:
            d = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue
        if "results" not in d or not isinstance(d["results"], list):
            continue
        for r in d["results"]:
            if not isinstance(r, dict) or "kirkwood_g" not in r:
                continue
            key = "methanol" if "methanol" in r.get("system", "").lower() else "Bromobenzene"
            if key not in exp.index:
                continue
            e = exp.loc[key]
            g = float(r["kirkwood_g"])
            mu = float(e["mu_D_dft"]); rho = float(e["density_kg_m3"])
            mw = float(e["mw_g_mol"]); T = float(e["T_K"]); einf = float(e["eps_inf"])
            rows.append({
                "file": f.name, "system": key, "production_ps": r.get("production_ps"),
                "seed": r.get("seed"), "n_molecules": r.get("n_molecules"),
                "g_MD": g, "n_eff": r.get("n_eff"),
                "eps_M5_gMD": round(eps_kf(g, mu, rho, mw, T, einf), 3),
                "eps_M2_g1": round(eps_kf(1.0, mu, rho, mw, T, einf), 3),
                "eps_exp": float(e["epsilon"]),
                "eps_MD_direct": r.get("epsilon_md"),
            })
    out = {"schema": "innov2.m5_md_g_sensitivity/v1", "rows": rows,
           "note": "every available MD run mapped through the M5 KF equation; the spread across runs "
                   "shows the sensitivity of M5 to the unconverged MD g"}
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    df = pd.DataFrame(rows)
    print(df.to_string() if len(df) else "no rows")


if __name__ == "__main__":
    main()
