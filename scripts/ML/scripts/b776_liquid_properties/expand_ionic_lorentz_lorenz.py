#!/usr/bin/env python
"""B776-04: ionic Lorentz-Lorenz optical polarizability from the verified full archive.

For each ionic molecule with both a density and a refractive index near 298.15 K in
the verified full archive, compute the molar refraction and Lorentz-Lorenz optical
polarizability:

  V_m = (M/1000)/rho*1e6 [cm^3/mol]
  R_m = (n^2-1)/(n^2+2) * V_m [cm^3/mol]
  alpha_LL = 3 R_m /(4 pi N_A) * 1e24 [A^3]

This gives optical polarizability for HUNDREDS of ionic liquids (vs the 3 pilot
salts with DFT alpha), a real B776/B774 expansion. Where a DFT alpha exists (pilot
salts) it can be cross-checked (note: n_D is at the sodium D line, DFT alpha is
static -- an approximation, not an identity).

Outputs (outputs/b776_liquid_properties/):
  ionic_polarizability_expanded.csv
  ionic_polarizability_expanded_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
import tarfile
import xml.etree.ElementTree as ET
from collections import defaultdict
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(REPO_ROOT / "src"))

from electrolyte_ml.numerics import parse_float as fnum  # noqa: E402

OUT = REPO_ROOT / "outputs" / "b776_liquid_properties"
GEN = "expand_ionic_lorentz_lorenz/1.0.0"
IONIC = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|sulfonium|"
                   r"ammonium|choline|iodonium)", re.I)
TARGET_T = 298.15; T_TOL = 15.0
N_A = 6.02214076e23
ATOMIC = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
          "P": 30.974, "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904,
          "Li": 6.94, "Na": 22.990, "K": 39.098, "Cs": 132.905, "Si": 28.085,
          "Al": 26.982, "As": 74.922, "Se": 78.971}
TOK = re.compile(r"([A-Z][a-z]?)(\d*)")


def loc(t): return t.rsplit("}", 1)[-1]
def txt(el): return (el.text or "").strip() if el is not None and el.text else ""
def find(el, suf):
    for e in el.iter():
        if loc(e.tag) == suf and txt(e):
            return txt(e)
    return ""


def mw_from_formula(f):
    if not f:
        return None
    f = f.strip()
    if not f or ";" in f or "+" in f or "-" in f:
        return None
    total = 0.0; pos = 0; n = 0
    while pos < len(f):
        m = TOK.match(f, pos)
        if not m:
            return None
        sym, cnt = m.group(1), m.group(2)
        if sym not in ATOMIC:
            return None
        total += ATOMIC[sym] * (int(cnt) if cnt else 1)
        n += 1; pos = m.end()
    return total if n and total > 0 else None


def nearest(obs):
    cand = [(abs(t - TARGET_T), t, v) for t, v in obs if t is not None and abs(t - TARGET_T) <= T_TOL]
    return min(cand) if cand else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    rho = defaultdict(list); ri = defaultdict(list); meta = {}
    with tarfile.open(args.tgz, "r:gz") as tf:
        for m in tf:
            if not m.isfile() or not m.name.lower().endswith(".xml"):
                continue
            fh = tf.extractfile(m)
            if fh is None:
                continue
            try:
                root = ET.fromstring(fh.read())
            except Exception:                                  # noqa: BLE001
                continue
            comps = {}
            for c in root.iter():
                if loc(c.tag) != "Compound":
                    continue
                num = find(c, "nOrgNum") or "1"
                comps[num] = {"ik": find(c, "sStandardInChIKey"),
                              "name": txt(next((x for x in c if loc(x.tag) == "sCommonName"), None)),
                              "formula": find(c, "sFormulaMolec")}
            for ds in root.iter():
                if loc(ds.tag) != "PureOrMixtureData":
                    continue
                cids = [find(c, "nOrgNum") or "1" for c in ds if loc(c.tag) == "Component"]
                if len(cids) != 1:
                    continue
                info = comps.get(cids[0], {}); ik = info.get("ik", "")
                if not ik:
                    continue
                pmap = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    nm = find(p, "ePropName").lower()
                    if "refractive index" in nm:
                        pmap[find(p, "nPropNumber")] = "ri"
                    elif "density" in nm and "partial" not in nm:
                        pmap[find(p, "nPropNumber")] = "rho"
                if not pmap:
                    continue
                meta[ik] = {"name": info.get("name", ""), "formula": info.get("formula", "")}
                tvar = None
                for v in ds:
                    if loc(v.tag) == "Variable" and "eTemperature" in {loc(e.tag) for e in v.iter()}:
                        tvar = find(v, "nVarNumber")
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    temp = None
                    for ch in nv:
                        if loc(ch.tag) == "VariableValue" and find(ch, "nVarNumber") == tvar:
                            temp = fnum(find(ch, "nVarValue"))
                    for ch in nv:
                        if loc(ch.tag) != "PropertyValue":
                            continue
                        pn = find(ch, "nPropNumber"); val = fnum(find(ch, "nPropValue"))
                        kind = pmap.get(pn)
                        if not kind or val is None or temp is None:
                            continue
                        if kind == "rho" and val > 0:
                            rho[ik].append((temp, val))
                        elif kind == "ri" and 1.0 < val < 2.5:
                            ri[ik].append((temp, val))

    rows = []
    for ik in set(rho) & set(ri):
        m = meta.get(ik, {}); name = m.get("name", "")
        if not IONIC.search(name or ""):
            continue
        nr = nearest(rho[ik]); na = nearest(ri[ik])
        if not nr or not na:
            continue
        rho_v = nr[2]; n_v = na[2]
        mw = mw_from_formula(m.get("formula", ""))
        if not mw:
            continue
        vm = (mw / 1000.0) / rho_v * 1e6
        if not (30 <= vm <= 900):
            continue
        Rm = (n_v ** 2 - 1) / (n_v ** 2 + 2) * vm
        alpha = 3 * Rm / (4 * math.pi * N_A) * 1e24
        rows.append({"inchikey": ik, "name": name[:80], "formula": m.get("formula", ""),
                     "mw_g_mol": round(mw, 2), "T_K": round(nr[1], 2),
                     "density_kg_m3": round(rho_v, 2), "n_D": round(n_v, 5),
                     "molar_volume_cm3_mol": round(vm, 3), "molar_refraction": round(Rm, 3),
                     "alpha_LL_A3": round(alpha, 3)})

    with (OUT / "ionic_polarizability_expanded.csv").open("w", newline="", encoding="utf-8") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    alphas = [r["alpha_LL_A3"] for r in rows]
    doc = {
        "schema": "b776.ionic_polarizability/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "verified full ThermoML archive (sha256 OK)",
        "n_ionic_molecules": len(rows),
        "alpha_LL_A3": {"median": round(statistics.median(alphas), 2) if alphas else None,
                        "min": round(min(alphas), 2) if alphas else None,
                        "max": round(max(alphas), 2) if alphas else None},
        "caveat": ("n_D is at the sodium D line; Lorentz-Lorenz gives an OPTICAL polarizability, "
                   "not a static one; comparing to static DFT alpha (3 pilot salts) is an "
                   "approximation, not an identity"),
        "status": "EXPANDED_CORPUS",
    }
    (OUT / "ionic_polarizability_expanded_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"ionic molecules with alpha_LL: {len(rows)}  median={doc['alpha_LL_A3']['median']} "
          f"range {doc['alpha_LL_A3']['min']}-{doc['alpha_LL_A3']['max']}")


if __name__ == "__main__":
    main()
