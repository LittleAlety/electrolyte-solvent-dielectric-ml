#!/usr/bin/env python
"""INNOVATION-2: extract pure-liquid DENSITY and REFRACTIVE INDEX records from the
verified full ThermoML archive for the molecules of the CORE dielectric set.

The local v7.4 extract only parsed 242 ThermoML documents (n_D for 40 molecules).
The verified full archive has 11,923 XML; this scan checks whether density and
refractive index coverage can be expanded for the 247 CORE dielectric molecules
(so that Kirkwood-Frohlich g_eff can be inverted for more than n=18).

Outputs (outputs/innovation/innov2/):
  archive_density_ri_records.csv
  archive_density_ri_scan.json
"""

from __future__ import annotations

import argparse
import csv
import json
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov2"
DIE = ROOT / "data/dielectric_v04.csv"


def loc(t):
    return t.rsplit("}", 1)[-1]


def txt(el):
    return (el.text or "").strip() if el is not None and el.text else ""


def find(el, suf):
    for e in el.iter():
        if loc(e.tag) == suf and txt(e):
            return txt(e)
    return ""


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def prop_kind(name):
    low = (name or "").lower()
    if "refractive index" in low:
        return "refractive_index"
    if "density" in low and "partial" not in low:
        return "density"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    ap.add_argument("--targets", default=str(DIE))
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    targets = set()
    with open(args.targets, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("inchikey"):
                targets.add(r["inchikey"])
    targets.discard("")

    records = []
    covered = defaultdict(set)
    n_xml = 0
    skip = Counter()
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
            except Exception:
                skip["xml_parse_error"] += 1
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
                info = comps.get(cids[0], {})
                ik = info.get("ik", "")
                if ik not in targets:
                    continue
                props = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    nm = find(p, "ePropName")
                    k = prop_kind(nm)
                    if k:
                        props[find(p, "nPropNumber")] = k
                if not props:
                    continue
                tvar = None
                for v in ds:
                    if loc(v.tag) != "Variable":
                        continue
                    if "eTemperature" in {loc(e.tag) for e in v.iter()}:
                        tvar = find(v, "nVarNumber")
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    temp = None
                    pvals = {}
                    for ch in nv:
                        if loc(ch.tag) == "VariableValue" and find(ch, "nVarNumber") == tvar:
                            temp = fnum(find(ch, "nVarValue"))
                        elif loc(ch.tag) == "PropertyValue":
                            pn = find(ch, "nPropNumber")
                            if pn in props:
                                pvals[pn] = fnum(find(ch, "nPropValue"))
                    if temp is None:
                        skip["no_T"] += 1
                        continue
                    for pn, kind in props.items():
                        val = pvals.get(pn)
                        if val is None:
                            continue
                        if kind == "density" and val <= 0:
                            continue
                        if kind == "refractive_index" and not (1.0 < val < 2.5):
                            continue
                        records.append({"inchikey": ik, "name": info.get("name", ""),
                                        "property": kind, "T_K": round(temp, 3),
                                        "value": val, "doi": doi})
                        covered[kind].add(ik)

    with (OUT / "archive_density_ri_records.csv").open("w", newline="", encoding="utf-8") as fh:
        if records:
            w = csv.DictWriter(fh, fieldnames=list(records[0].keys()))
            w.writeheader(); w.writerows(records)

    summary = {
        "schema": "innov2.archive_density_ri/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": "verified full ThermoML archive",
        "n_xml_files": n_xml,
        "n_target_molecules": len(targets),
        "n_records": len(records),
        "n_molecules_with_density": len(covered["density"]),
        "n_molecules_with_refractive_index": len(covered["refractive_index"]),
        "n_molecules_with_both": len(covered["density"] & covered["refractive_index"]),
        "skip": dict(skip),
        "status": "CANDIDATE_SCAN",
    }
    (OUT / "archive_density_ri_scan.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
