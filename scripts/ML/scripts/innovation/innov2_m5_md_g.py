#!/usr/bin/env python
"""INNOVATION-2 M5 (first attempt): use MD-derived kirkwood_g (600 ps run) in the
Kirkwood-Frohlich equation, with our eps_inf=n_D^2 and DFT gas-phase mu.

Note: the MD run's own epsilon uses the plain Kirkwood relation
eps = 1 + N mu_md^2 g / (3 eps0 k T); plugging the same g into our KF equation
(with eps_inf and the (2eps+eps_inf) factor) is the M5 "MD-enhanced" path.
"""
from __future__ import annotations

import csv, json, math
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
NA = 6.02214076e23; EPS0 = 8.8541878128e-12; KB = 1.380649e-23; DEB = 3.33564e-30
EXP = ROOT / "outputs/innovation/innov2/innov2_expanded_g_eff.csv"
MD = ROOT / "outputs/innovation/innov4/md_pair_600ps_seed20261218.json"
OUT = ROOT / "outputs/innovation/innov2/m5_md_g.json"


def eps_kf(g, mu_D, rho, mw_g, T, einf):
    mu = mu_D * DEB
    N = NA * rho / (mw_g / 1000.0)
    A = N * mu * mu * g / (9 * EPS0 * KB * T)
    b = einf + A * (einf + 2) ** 2
    return (b + math.sqrt(b * b + 8 * einf * einf)) / 4.0


def main():
    exp = {r["name"]: r for r in csv.DictReader(open(EXP, encoding="utf-8"))}
    md = json.load(open(MD, encoding="utf-8"))["results"]
    rows = []
    for r in md:
        key = "methanol" if "methanol" in r["system"].lower() else "Bromobenzene"
        e = exp[key]
        rho, mw, T, einf = (float(e["density_kg_m3"]), float(e["mw_g_mol"]),
                            float(e["T_K"]), float(e["eps_inf"]))
        mu = float(e["mu_D_dft"])
        g_md = r["kirkwood_g"]
        rows.append({
            "system": key, "eps_exp": float(e["epsilon"]),
            "eps_M2_g1": round(eps_kf(1.0, mu, rho, mw, T, einf), 3),
            "eps_M5_gMD": round(eps_kf(g_md, mu, rho, mw, T, einf), 3),
            "eps_M4_geff": round(eps_kf(float(e["g_eff"]), mu, rho, mw, T, einf), 3),
            "eps_MD_direct": r["epsilon_md"], "g_MD": g_md,
            "g_eff_exp_inverted": round(float(e["g_eff"]), 3),
            "md_n_eff": r["n_eff"], "md_production_ps": r["production_ps"],
        })
    out = {"schema": "innov2.m5_md_g/v1", "n": len(rows),
           "note": "M5 first attempt: MD 600 ps kirkwood_g used in our KF equation (eps_inf=n_D^2, DFT mu)",
           "rows": rows}
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n",
                   encoding="utf-8", newline="\n")
    for x in rows:
        print(x)


if __name__ == "__main__":
    main()
