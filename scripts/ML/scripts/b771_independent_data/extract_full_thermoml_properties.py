#!/usr/bin/env python
"""B771-07: extract ionic-liquid DENSITY + REFRACTIVE INDEX from the verified full archive.

The full-archive scan (B771-05/06) showed ionic static DIELECTRIC is essentially
absent beyond the already-used je101184s, but there are large density (5864) and
refractive-index (1691) records across 1215 new ionic DOIs. This is the ONLY ionic
data that can be scaled, so this is where B771/B776 expansion actually happens.

Streams the .tgz, parses each PureOrMixtureData with a SINGLE component, extracts
density (kg/m3) and refractive index values with temperature, restricts to LIQUID
phase where stated, and aggregates per InChIKey. It counts how many ionic molecules
are NEW relative to the local 242-doc subset.

This produces per-molecule COVERAGE (counts + T range + value range), not yet a
silver dataset: admitting values into B776 still needs per-value checks, but this is
the honest expansion step.

Outputs (outputs/b771_independent_data/):
  full_thermoml_properties_by_molecule.csv
  full_thermoml_properties_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(REPO_ROOT / "src"))

from electrolyte_ml.numerics import parse_float as fnum  # noqa: E402

OUT = REPO_ROOT / "outputs" / "b771_independent_data"
GEN = "extract_full_props/1.0.0"
IONIC = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|sulfonium|"
                   r"ammonium|choline|iodonium)", re.I)


def loc(t): return t.rsplit("}", 1)[-1]
def txt(el): return (el.text or "").strip() if el is not None and el.text else ""
def find(el, suf):
    for e in el.iter():
        if loc(e.tag) == suf and txt(e):
            return txt(e)
    return ""


def map_prop(name):
    low = (name or "").lower()
    if "refractive index" in low:
        return "refractive_index"
    if "density" in low and "partial" not in low:
        return "density"
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    permol = defaultdict(lambda: {"name": "", "density": [], "refractive_index": []})
    n_xml = 0
    with tarfile.open(args.tgz, "r:gz") as tf:
        for m in tf:
            if not m.isfile() or not m.name.lower().endswith(".xml"):
                continue
            n_xml += 1
            fh = tf.extractfile(m)
            if fh is None:
                continue
            try:
                root = ET.fromstring(fh.read())
            except Exception:                                  # noqa: BLE001
                continue
            doi = find(root, "sDOI")
            comps = {}
            for c in root.iter():
                if loc(c.tag) != "Compound":
                    continue
                num = find(c, "nOrgNum") or "1"
                comps[num] = {"ik": find(c, "sStandardInChIKey"),
                              "name": txt(next((x for x in c if loc(x.tag) == "sCommonName"), None))}
            for ds in root.iter():
                if loc(ds.tag) != "PureOrMixtureData":
                    continue
                cids = [find(c, "nOrgNum") or "1" for c in ds if loc(c.tag) == "Component"]
                if len(cids) != 1:
                    continue
                ik = comps.get(cids[0], {}).get("ik", "")
                nm = comps.get(cids[0], {}).get("name", "")
                if not ik:
                    continue
                props = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    props[find(p, "nPropNumber")] = {"mapped": map_prop(find(p, "ePropName")),
                                                     "phase": find(p, "ePropPhase")}
                if not any(v["mapped"] for v in props.values()):
                    continue
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    pvals = {}
                    temp = None
                    for ch in nv:
                        lt = loc(ch.tag)
                        if lt == "PropertyValue":
                            pvals[find(ch, "nPropNumber")] = find(ch, "nPropValue")
                        elif lt == "VariableValue":
                            pass
                    # temperature: look at Variable definitions
                    for v in ds:
                        if loc(v.tag) != "Variable":
                            continue
                        if "eTemperature" in {loc(e.tag) for e in v.iter()}:
                            vn = find(v, "nVarNumber")
                            for ch in nv:
                                if loc(ch.tag) == "VariableValue" and find(ch, "nVarNumber") == vn:
                                    temp = fnum(find(ch, "nVarValue"))
                    for pnum, payload in pvals.items():
                        pd = props.get(pnum, {})
                        mapped = pd.get("mapped")
                        if not mapped:
                            continue
                        val = fnum(payload)
                        if val is None:
                            continue
                        if pd.get("phase") not in ("", "Liquid", "Metastable liquid"):
                            continue
                        permol[ik]["name"] = nm
                        permol[ik][mapped].append((temp, val))

    rows = []
    for ik, d in permol.items():
        nm = d["name"]
        ionic = bool(IONIC.search(nm or ""))
        dv = [v for _, v in d["density"] if v]
        rv = [v for _, v in d["refractive_index"] if v]
        if not dv and not rv:
            continue
        rows.append({
            "inchikey": ik, "name": nm[:80], "is_ionic": "true" if ionic else "false",
            "n_density": len(dv),
            "density_min": round(min(dv), 2) if dv else "",
            "density_max": round(max(dv), 2) if dv else "",
            "n_refractive": len(rv),
            "ri_min": round(min(rv), 5) if rv else "",
            "ri_max": round(max(rv), 5) if rv else "",
        })

    with (OUT / "full_thermoml_properties_by_molecule.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    ionic_rows = [r for r in rows if r["is_ionic"] == "true"]
    with_dens = [r for r in ionic_rows if r["n_density"] > 0]
    with_ri = [r for r in ionic_rows if r["n_refractive"] > 0]

    # local ionic molecules for NEW comparison
    local_ions = set()
    for r in csv.DictReader(open(REPO_ROOT / "outputs/b740_expansion/thermoml/thermoml_local_scan.csv",
                                 encoding="utf-8", newline="")):
        nm = (r.get("name", "") or "").lower()
        if IONIC.search(nm):
            local_ions.add(r.get("inchikey", ""))
    new_dens = [r for r in with_dens if r["inchikey"] not in local_ions]
    new_ri = [r for r in with_ri if r["inchikey"] not in local_ions]

    doc = {
        "schema": "b771.full_props_extract/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_xml_scanned": n_xml,
        "n_molecules_with_property": len(rows),
        "n_ionic_molecules": len(ionic_rows),
        "n_ionic_with_density": len(with_dens),
        "n_ionic_with_refractive": len(with_ri),
        "n_new_ionic_with_density_vs_local": len(new_dens),
        "n_new_ionic_with_refractive_vs_local": len(new_ri),
        "total_ionic_density_records": sum(r["n_density"] for r in ionic_rows),
        "total_ionic_ri_records": sum(r["n_refractive"] for r in ionic_rows),
        "note": ("coverage/expansion counts from the verified full archive; admitting values "
                 "into B776 still needs per-value identity + T + phase checks"),
        "status": "REAL_EXPANSION_FROM_VERIFIED_ARCHIVE",
    }
    (OUT / "full_thermoml_properties_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"xml={n_xml} mols={len(rows)} ionic={len(ionic_rows)} "
          f"ionic_density={len(with_dens)} ionic_ri={len(with_ri)} "
          f"NEW_density={len(new_dens)} NEW_ri={len(new_ri)}")
    print(f"ionic density records={doc['total_ionic_density_records']} ri={doc['total_ionic_ri_records']}")


if __name__ == "__main__":
    main()
