#!/usr/bin/env python
"""DESIGN-02C: scan the full ThermoML archive for binary mixture viscosity data.

Streams Thermoml_full.tgz, extracts every 2-component PureOrMixtureData that has a
viscosity property (Viscosity Pa*s or Kinematic viscosity m2/s), a temperature and a
mole-fraction composition.  Outputs rows with DOI, InChIKeys, T, x1, viscosity (Pa*s).

Outputs: outputs/design02/binary_viscosity_candidates.csv, binary_viscosity_scan.json
"""
from __future__ import annotations

import argparse
import csv
import json
import tarfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import xml.etree.ElementTree as ET

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design02"
TEST = ROOT / "outputs/design01/independent_mixture_testset.csv"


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    target_dois = set()
    target_pairs = set()
    if TEST.exists():
        import pandas as pd
        t = pd.read_csv(TEST)
        target_dois = set(t.doi.unique())
        for p in t.pair.unique():
            a, b = p.split("|")
            target_pairs.add(tuple(sorted((a, b))))

    rows = []
    skip = Counter()
    n_xml = 0
    with tarfile.open(args.tgz, "r:gz") as tf:
        for m in tf:
            if not m.isfile() or not m.name.lower().endswith(".xml"):
                continue
            n_xml += 1
            try:
                root = ET.fromstring(tf.extractfile(m).read())
            except Exception:
                skip["xml_parse_error"] += 1
                continue
            doi = find(root, "sDOI")
            if not doi:
                skip["no_doi"] += 1
                continue
            comps = {}
            for c in root.iter():
                if loc(c.tag) != "Compound":
                    continue
                num = find(c, "nOrgNum") or "1"
                comps[num] = {
                    "ik": find(c, "sStandardInChIKey"),
                    "name": txt(next((x for x in c if loc(x.tag) == "sCommonName"), None)),
                }
            for ds in root.iter():
                if loc(ds.tag) != "PureOrMixtureData":
                    continue
                cids = [find(c, "nOrgNum") or "1" for c in ds if loc(c.tag) == "Component"]
                if len(cids) != 2:
                    continue
                props = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    props[find(p, "nPropNumber")] = find(p, "ePropName")
                visc_pn = next((n for n, nm in props.items() if "iscos" in (nm or "").lower()), None)
                if visc_pn is None:
                    continue
                vinfo = {}
                for v in ds:
                    if loc(v.tag) != "Variable":
                        continue
                    tags = {loc(e.tag) for e in v.iter()}
                    vn = find(v, "nVarNumber")
                    if "eTemperature" in tags:
                        vinfo[vn] = ("T", "", "")
                    elif "eComponentComposition" in tags:
                        vinfo[vn] = ("X", find(v, "eComponentComposition"), find(v, "nOrgNum"))
                    else:
                        vinfo[vn] = ("O", "", "")
                cinfo_T = None
                cinfo_X = []
                for c in ds:
                    if loc(c.tag) != "Constraint":
                        continue
                    tags = {loc(e.tag) for e in c.iter()}
                    if "eTemperature" in tags:
                        v = fnum(find(c, "nConstraintValue"))
                        if v is not None:
                            cinfo_T = v
                    elif "eComponentComposition" in tags:
                        cinfo_X.append((find(c, "eComponentComposition"),
                                        fnum(find(c, "nConstraintValue")), find(c, "nOrgNum")))
                has_mole = (any("mole" in (inf[1] or "").lower()
                                for inf in vinfo.values() if inf[0] == "X")
                            or any("mole" in (t or "").lower() for t, _, _ in cinfo_X))
                if not has_mole:
                    skip["binary_without_mole_fraction"] += 1
                    continue
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    vv, pv = {}, {}
                    for ch in nv:
                        tt = loc(ch.tag)
                        if tt == "VariableValue":
                            vv[find(ch, "nVarNumber")] = find(ch, "nVarValue")
                        elif tt == "PropertyValue":
                            pv[find(ch, "nPropNumber")] = find(ch, "nPropValue")
                    visc = fnum(pv.get(visc_pn))
                    if visc is None or not (0 < visc < 1e5):
                        skip["visc_out_of_range"] += 1
                        continue
                    temp = None
                    xparts = {}
                    for vn, inf in vinfo.items():
                        val = fnum(vv.get(vn))
                        if val is None:
                            continue
                        if inf[0] == "T":
                            temp = val
                        elif inf[0] == "X" and "mole" in (inf[1] or "").lower():
                            xparts[vn] = (val, inf[2] or "")
                    if temp is None:
                        temp = cinfo_T
                    if not xparts and cinfo_X:
                        for i, (ctext, cval, cnum) in enumerate(cinfo_X):
                            if cval is not None and "mole" in (ctext or "").lower():
                                xparts[f"c{i}"] = (cval, cnum or "")
                    if temp is None or not xparts:
                        skip["missing_T_or_x"] += 1
                        continue
                    if any(not (0 <= x[0] <= 1) for x in xparts.values()):
                        skip["bad_x"] += 1
                        continue
                    ik1 = comps.get(cids[0], {}).get("ik", "")
                    ik2 = comps.get(cids[1], {}).get("ik", "")
                    if not ik1 or not ik2 or ik1 == ik2:
                        skip["missing_or_same_identity"] += 1
                        continue
                    x1 = None
                    for vn, (val, org) in xparts.items():
                        if org == cids[0]:
                            x1 = val
                            break
                    if x1 is None:
                        x1 = xparts[sorted(xparts)[0]][0]
                    n1 = comps.get(cids[0], {}).get("name", "")
                    n2 = comps.get(cids[1], {}).get("name", "")
                    pair = tuple(sorted((ik1, ik2)))
                    rows.append({"doi": doi, "T_K": round(temp, 3), "ik1": ik1, "ik2": ik2,
                                 "name1": n1, "name2": n2, "x1": x1, "viscosity_Pa_s": visc,
                                 "prop_name": props[visc_pn], "in_test_doi": doi in target_dois,
                                 "in_test_pair": pair in target_pairs})
    with (OUT / "binary_viscosity_candidates.csv").open("w", newline="", encoding="utf-8") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    summary = {
        "schema": "design02.binary_viscosity_scan/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "n_xml_files": n_xml, "n_rows": len(rows),
        "n_pairs": len({tuple(sorted((r["ik1"], r["ik2"]))) for r in rows}),
        "n_dois": len({r["doi"] for r in rows}),
        "n_in_test_doi": sum(1 for r in rows if r["in_test_doi"]),
        "n_in_test_pair": sum(1 for r in rows if r["in_test_pair"]),
        "skip": dict(skip),
        "caveats": ["mole fraction only; kinematic viscosity (m2/s) kept as property name (no density conversion)",
                    "viscosity in Pa*s; values >=1e5 or <=0 excluded",
                    "component order verified via nOrgNum when present"],
    }
    (OUT / "binary_viscosity_scan.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                                   encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
