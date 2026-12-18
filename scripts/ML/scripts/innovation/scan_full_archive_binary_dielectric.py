#!/usr/bin/env python
"""INNOVATION-1: scan the verified full ThermoML archive for BINARY mixture static
dielectric data (new independent systems for INNOVATION-3).

Streams data/raw/thermoml_full_dl/Thermoml_full.tgz, extracts every binary
PureOrMixtureData with a zero-frequency relative-permittivity property, a
temperature and mole-fraction composition. Records DOI, InChIKeys, T, x1, epsilon,
and flags whether the pair or DOI is NEW relative to:
  - the 36-pair / 13-DOI development set (outputs/b750_completion/mixtures/mixture_cm_corrected.csv)
  - the frozen external DOI 10.1021/acs.jced.8b00755

Outputs (outputs/innovation/innov1/):
  termoml_binary_dielectric_candidates.csv
  termoml_binary_dielectric_scan.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov1"
DEV = ROOT / "outputs/b750_completion/mixtures/mixture_cm_corrected.csv"
EXT_DOI = "10.1021/acs.jced.8b00755"
IONIC = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|sulfonium|"
                   r"ammonium|choline|iodonium)", re.I)
EPS_MIN, EPS_MAX = 1.0, 300.0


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


def is_static_eps(name):
    low = (name or "").lower()
    return "permittivity" in low and ("zero frequency" in low or "0 frequency" in low)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    # existing development pairs / DOIs / molecules
    dev_pairs, dev_dois = set(), set()
    if DEV.exists():
        with DEV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                dev_pairs.add(tuple(sorted((r["ik1"], r["ik2"]))))
                dev_dois.add(r["doi"])
    dev_mols = set()
    for a, b in dev_pairs:
        dev_mols.add(a); dev_mols.add(b)

    rows = []
    pair_dois = defaultdict(set)
    doi_pairs = defaultdict(set)
    n_xml = 0
    skip = defaultdict(int)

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
            if not doi:
                skip["no_doi"] += 1
                continue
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
                if len(cids) != 2:
                    continue
                props = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    props[find(p, "nPropNumber")] = find(p, "ePropName")
                eps_pn = next((n for n, nm in props.items() if is_static_eps(nm)), None)
                if eps_pn is None:
                    skip["binary_without_static_eps"] += 1
                    continue
                # variables: T and composition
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
                    elif "ePressure" in tags:
                        vinfo[vn] = ("P", "", "")
                    else:
                        vinfo[vn] = ("O", "", "")
                # constraints: in many ThermoML v2020 files the temperature (and/or a
                # fixed composition) is a Constraint, not a Variable.  Handle both.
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
                comp_kinds = {k: inf[1] for k, inf in vinfo.items() if inf[0] == "X"}
                if not (any("mole" in (s or "").lower() for s in comp_kinds.values())
                        or any("mole" in (t or "").lower() for t, _, _ in cinfo_X)):
                    skip["binary_without_mole_fraction"] += 1
                    continue
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    vv, pv = {}, {}
                    for ch in nv:
                        t = loc(ch.tag)
                        if t == "VariableValue":
                            vv[find(ch, "nVarNumber")] = find(ch, "nVarValue")
                        elif t == "PropertyValue":
                            pv[find(ch, "nPropNumber")] = find(ch, "nPropValue")
                    eps = fnum(pv.get(eps_pn))
                    if eps is None or not (EPS_MIN < eps < EPS_MAX):
                        skip["eps_out_of_range"] += 1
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
                    if any(not (0.0 <= x[0] <= 1.0) for x in xparts.values()):
                        skip["bad_x"] += 1
                        continue
                    ik1 = comps.get(cids[0], {}).get("ik", "")
                    ik2 = comps.get(cids[1], {}).get("ik", "")
                    if not ik1 or not ik2 or ik1 == ik2:
                        skip["missing_or_same_identity"] += 1
                        continue
                    # match the composition variable to component 0 via nOrgNum when present
                    x1 = None
                    for vn, (val, org) in xparts.items():
                        if org == cids[0]:
                            x1 = val
                            break
                    if x1 is None:
                        x1 = xparts[sorted(xparts)[0]][0]
                    n1 = comps.get(cids[0], {}).get("name", "")
                    n2 = comps.get(cids[1], {}).get("name", "")
                    ionic = bool(IONIC.search(n1 or "") or IONIC.search(n2 or ""))
                    pair = tuple(sorted((ik1, ik2)))
                    pair_dois[pair].add(doi)
                    doi_pairs[doi].add(pair)
                    rows.append({"doi": doi, "T_K": round(temp, 3),
                                 "ik1": ik1, "ik2": ik2,
                                 "name1": n1, "name2": n2,
                                 "x1": x1, "epsilon": eps, "is_ionic": ionic,
                                 "pair_new_vs_dev": pair not in dev_pairs,
                                 "doi_new_vs_dev": doi not in dev_dois,
                                 "all_new": (pair not in dev_pairs) and (doi not in dev_dois)
                                 and doi != EXT_DOI})

    with (OUT / "termoml_binary_dielectric_candidates.csv").open("w", newline="", encoding="utf-8") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    new_pairs = sorted(p for p, ds in pair_dois.items() if p not in dev_pairs)
    new_dois = sorted(d for d, ps in doi_pairs.items() if any(p not in dev_pairs for p in ps))
    all_new_pairs = sorted(p for p, ds in pair_dois.items()
                           if p not in dev_pairs and all(d != EXT_DOI for d in ds))
    summary = {
        "schema": "innov1.full_archive_binary_dielectric/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": "verified full ThermoML archive (data/raw/thermoml_full_dl/Thermoml_full.tgz)",
        "n_xml_files": n_xml,
        "n_candidate_rows": len(rows),
        "n_binary_pairs_total": len(pair_dois),
        "n_doi_total": len(doi_pairs),
        "dev_set": {"n_pairs_36": len(dev_pairs), "n_doi_13": len(dev_dois),
                    "n_molecules": len(dev_mols)},
        "n_pairs_new_vs_dev": len(new_pairs),
        "n_dois_with_new_pair": len(new_dois),
        "n_pairs_not_in_dev_and_not_ext": len(all_new_pairs),
        "n_ionic_rows": int(sum(1 for r in rows if r["is_ionic"])),
        "skip_counts": dict(skip),
        "caveats": [
            "static = property name contains 'permittivity' and 'zero frequency'/'0 frequency'",
            "mole fraction only (mass/volume fraction systems skipped)",
            "x1 taken as the first (sorted) composition variable; component order should be verified per DOI",
            "identity from archive InChIKey; no value-level manual re-check yet",
        ],
        "status": "CANDIDATE_SCAN",
    }
    (OUT / "termoml_binary_dielectric_scan.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False)[:2500])


if __name__ == "__main__":
    main()
