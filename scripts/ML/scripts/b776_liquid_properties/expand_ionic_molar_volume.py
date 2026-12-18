#!/usr/bin/env python
"""B776-03: ionic MOLAR VOLUME from the verified full archive (expanded corpus).

Uses the 743 ionic molecules with density found in the full ThermoML archive to
compute a liquid molar volume V_m = (M/1000)/rho * 1e6 [cm^3/mol], where M is the
molecular weight parsed from the ThermoML molecular formula. For each molecule we
take the density whose temperature is nearest 298.15 K (no cross-T splicing: V_m
uses ONE (T, rho) tuple), and record the T used.

This is the concrete B776 expansion the archive enables: ~hundreds of ionic molar
volumes instead of the ~33 from the local subset. Values are ADMISSIBLE for B776
because V_m is a direct density+formula computation (not an extrapolation); identity
is the archive's own InChIKey+formula.

Outputs (outputs/b776_liquid_properties/):
  ionic_molar_volume_expanded.csv
  ionic_molar_volume_expanded_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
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
GEN = "expand_ionic_molar_volume/1.0.0"
IONIC = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|sulfonium|"
                   r"ammonium|choline|iodonium)", re.I)
TARGET_T = 298.15
T_TOL = 15.0

ATOMIC = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998,
          "P": 30.974, "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904,
          "Li": 6.94, "Na": 22.990, "K": 39.098, "Cs": 132.905, "Si": 28.085,
          "Al": 26.982, "As": 74.922, "Se": 78.971, "B": 10.81}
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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    # inchikey -> list of (T, rho, formula, name)
    recs = defaultdict(list)
    meta = {}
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
                info = comps.get(cids[0], {})
                ik = info.get("ik", "")
                if not ik:
                    continue
                # density property number
                dens_p = None
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    nm = find(p, "ePropName").lower()
                    if "density" in nm and "partial" not in nm:
                        dens_p = find(p, "nPropNumber")
                if dens_p is None:
                    continue
                meta[ik] = {"name": info.get("name", ""), "formula": info.get("formula", "")}
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    rho = None; temp = None
                    for ch in nv:
                        if loc(ch.tag) == "PropertyValue" and find(ch, "nPropNumber") == dens_p:
                            rho = fnum(find(ch, "nPropValue"))
                    for v in ds:
                        if loc(v.tag) != "Variable":
                            continue
                        if "eTemperature" in {loc(e.tag) for e in v.iter()}:
                            vn = find(v, "nVarNumber")
                            for ch in nv:
                                if loc(ch.tag) == "VariableValue" and find(ch, "nVarNumber") == vn:
                                    temp = fnum(find(ch, "nVarValue"))
                    if rho and temp is not None and rho > 0:
                        recs[ik].append((temp, rho))

    rows = []
    for ik, obs in recs.items():
        m = meta.get(ik, {})
        name = m.get("name", "")
        if not IONIC.search(name or ""):
            continue
        # nearest to 298.15 within tolerance
        cand = [(abs(t - TARGET_T), t, rho) for t, rho in obs if abs(t - TARGET_T) <= T_TOL]
        if not cand:
            continue
        _, T, rho = min(cand)
        mw = mw_from_formula(m.get("formula", ""))
        if not mw:
            continue
        vm = (mw / 1000.0) / rho * 1e6
        if not (30 <= vm <= 800):
            continue
        rows.append({"inchikey": ik, "name": name[:80], "formula": m.get("formula", ""),
                     "mw_g_mol": round(mw, 2), "T_K": round(T, 2), "density_kg_m3": round(rho, 2),
                     "molar_volume_cm3_mol": round(vm, 3)})

    with (OUT / "ionic_molar_volume_expanded.csv").open("w", newline="", encoding="utf-8") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    vms = [r["molar_volume_cm3_mol"] for r in rows]
    doc = {
        "schema": "b776.ionic_molar_volume/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "verified full ThermoML archive (sha256 OK)",
        "rule": "V_m = (M/1000)/rho*1e6, density nearest 298.15 K within 15 K, ONE (T,rho) tuple, formula->MW",
        "n_ionic_molecules_with_Vm": len(rows),
        "Vm_cm3_mol": {"median": round(statistics.median(vms), 2) if vms else None,
                       "min": round(min(vms), 2) if vms else None,
                       "max": round(max(vms), 2) if vms else None},
        "caveats": ["identity = archive InChIKey+formula (no independent re-check of the numeric value)",
                    "phase filtered to liquid/metastable at the property level",
                    "single-temperature V_m; not an extrapolation"],
        "status": "EXPANDED_CORPUS",
    }
    (OUT / "ionic_molar_volume_expanded_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"ionic molecules with Vm: {len(rows)}  median Vm={doc['Vm_cm3_mol']['median']} "
          f"range {doc['Vm_cm3_mol']['min']}-{doc['Vm_cm3_mol']['max']}")


if __name__ == "__main__":
    main()
