#!/usr/bin/env python
"""INNOVATION-1: scan the verified full ThermoML archive for PURE-LIQUID static
dielectric data and check what is NEW relative to the local CORE dielectric set
(data/dielectric_v04.csv).

Also records the frequency of all property-name variants containing 'permitt'
or 'dielectric' (1- and 2-component systems) so that naming conventions can be
audited (we only admit zero-frequency values).

Outputs (outputs/innovation/innov1/):
  termoml_pure_dielectric_candidates.csv
  termoml_pure_dielectric_scan.json
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/innovation/innov1"
LOCAL = ROOT / "data/dielectric_v04.csv"
EPS_MIN, EPS_MAX = 1.0, 300.0
DIEL_RE = re.compile(r"permitt|dielectric", re.I)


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

    local_ik, local_doi = set(), set()
    if LOCAL.exists():
        with LOCAL.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                local_ik.add(r.get("inchikey", ""))
                local_doi.add(r.get("source_doi", ""))
    local_ik.discard(""); local_doi.discard("")

    rows = []
    mol_dois = defaultdict(set)
    prop_variants = Counter()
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
                props = {}
                for p in ds:
                    if loc(p.tag) != "Property":
                        continue
                    props[find(p, "nPropNumber")] = find(p, "ePropName")
                for nm in props.values():
                    if DIEL_RE.search(nm or ""):
                        prop_variants[f"{len(cids)}comp: {nm}"] += 1
                if len(cids) != 1:
                    continue
                eps_pn = next((n for n, nm in props.items() if is_static_eps(nm)), None)
                if eps_pn is None:
                    continue
                ik = comps.get(cids[0], {}).get("ik", "")
                name = comps.get(cids[0], {}).get("name", "")
                if not ik:
                    skip["pure_without_inchikey"] += 1
                    continue
                # temperature variable
                tvar = None
                for v in ds:
                    if loc(v.tag) != "Variable":
                        continue
                    if "eTemperature" in {loc(e.tag) for e in v.iter()}:
                        tvar = find(v, "nVarNumber")
                for nv in ds:
                    if loc(nv.tag) != "NumValues":
                        continue
                    eps = None; temp = None
                    for ch in nv:
                        if loc(ch.tag) == "PropertyValue":
                            if find(ch, "nPropNumber") == eps_pn:
                                eps = fnum(find(ch, "nPropValue"))
                        elif loc(ch.tag) == "VariableValue" and find(ch, "nVarNumber") == tvar:
                            temp = fnum(find(ch, "nVarValue"))
                    if eps is None or not (EPS_MIN < eps < EPS_MAX):
                        skip["eps_out_of_range"] += 1
                        continue
                    if temp is None:
                        skip["missing_T"] += 1
                        continue
                    mol_dois[ik].add(doi)
                    rows.append({"doi": doi, "T_K": round(temp, 3), "inchikey": ik,
                                 "name": name, "epsilon": eps,
                                 "molecule_new_vs_local": ik not in local_ik,
                                 "doi_new_vs_local": doi not in local_doi,
                                 "all_new": (ik not in local_ik) and (doi not in local_doi)})

    with (OUT / "termoml_pure_dielectric_candidates.csv").open("w", newline="", encoding="utf-8") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    new_mols = sorted(ik for ik in mol_dois if ik not in local_ik)
    new_dois = sorted({r["doi"] for r in rows if r["all_new"]})
    summary = {
        "schema": "innov1.full_archive_pure_dielectric/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": "verified full ThermoML archive",
        "n_xml_files": n_xml,
        "n_rows": len(rows),
        "n_molecules": len(mol_dois),
        "n_dois": len({r["doi"] for r in rows}),
        "local_reference": {"n_molecules": len(local_ik), "n_dois": len(local_doi)},
        "n_molecules_new_vs_local": len(new_mols),
        "n_dois_new_vs_local": len(new_dois),
        "n_all_new_rows": int(sum(1 for r in rows if r["all_new"])),
        "top_diel_property_names": dict(prop_variants.most_common(15)),
        "skip_counts": dict(skip),
        "status": "CANDIDATE_SCAN",
        "caveats": ["static = property name contains 'permittivity' and 'zero frequency'/'0 frequency'",
                    "identity from archive InChIKey; value-level checks still required",
                    "does not filter phase (pure-liquid phase metadata to be audited)"],
    }
    (OUT / "termoml_pure_dielectric_scan.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=1, ensure_ascii=False)[:2500])


if __name__ == "__main__":
    main()
