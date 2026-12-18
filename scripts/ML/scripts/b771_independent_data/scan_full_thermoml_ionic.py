#!/usr/bin/env python
"""B771-05: scan the FULL ThermoML archive for ionic-liquid dielectric records.

The local corpus used so far is a 242-document SUBSET. The full NIST ThermoML
archive (ThermoML.v2020-09-30.tgz, 189 MB, entries through 2019) may contain more
ionic-liquid static-dielectric / density / refractive-index entries. This scanner
streams the .tgz (no full extraction) and records every document that has an IONIC
compound plus a dielectric / refractive-index / density property.

It is a DISCOVERY scan: it lists candidate documents and their property counts; it
does NOT by itself admit new static-epsilon values (that needs per-value parsing and
identity checks, the same discipline as the local scan). Treat output as candidates.

Usage:
  python scripts/b771_independent_data/scan_full_thermoml_ionic.py --tgz <path>
Outputs (outputs/b771_independent_data/):
  full_thermoml_ionic_candidates.csv
  full_thermoml_ionic_summary.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = REPO_ROOT / "outputs" / "b771_independent_data"
GEN = "scan_full_thermoml_ionic/1.0.0"

IONIC = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|sulfonium|"
                   r"ammonium|choline|iodonium)", re.I)
DIEL = re.compile(r"permittivity|dielectric constant", re.I)
RI = re.compile(r"refractive index", re.I)
DENS = re.compile(r"density", re.I)


def loc(t):
    return t.rsplit("}", 1)[-1]


def txt(el):
    return (el.text or "").strip() if el is not None and el.text else ""


def find(el, suf):
    for e in el.iter():
        if loc(e.tag) == suf and txt(e):
            return txt(e)
    return ""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tgz", required=True)
    ap.add_argument("--max-docs", type=int, default=0, help="0 = no limit")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    tgz = Path(args.tgz)
    cand = []
    n_xml = 0
    n_ionic = 0
    counts = Counter()
    with tarfile.open(tgz, "r:gz") as tf:
        for m in tf:
            if not m.isfile() or not m.name.lower().endswith(".xml"):
                continue
            n_xml += 1
            if args.max_docs and n_xml > args.max_docs:
                break
            try:
                fh = tf.extractfile(m)
                if fh is None:
                    continue
                root = ET.fromstring(fh.read())
            except Exception:                                  # noqa: BLE001
                continue
            names, iks = [], []
            for c in root.iter():
                if loc(c.tag) != "Compound":
                    continue
                nm = txt(next((x for x in c if loc(x.tag) == "sCommonName"), None))
                if nm:
                    names.append(nm)
                ik = find(c, "sStandardInChIKey")
                if ik:
                    iks.append(ik)
            ionic_name = any(IONIC.search(n) for n in names)
            if not ionic_name:
                continue
            n_ionic += 1
            # property scan
            props = Counter()
            for p in root.iter():
                if loc(p.tag) != "Property":
                    continue
                nm = find(p, "ePropName")
                if DIEL.search(nm):
                    props["dielectric"] += 1
                elif RI.search(nm):
                    props["refractive_index"] += 1
                elif DENS.search(nm):
                    props["density"] += 1
            if props:
                doi = find(root, "sDOI") or m.name
                cand.append({"doi": doi, "file": m.name,
                             "ionic_compounds": ";".join(sorted(set(names)))[:200],
                             "n_inchikeys": len(set(iks)),
                             "n_dielectric": props.get("dielectric", 0),
                             "n_refractive": props.get("refractive_index", 0),
                             "n_density": props.get("density", 0)})
                for k, v in props.items():
                    counts[k] += v

    with (OUT / "full_thermoml_ionic_candidates.csv").open("w", newline="", encoding="utf-8") as fh:
        if cand:
            w = csv.DictWriter(fh, fieldnames=list(cand[0].keys()))
            w.writeheader(); w.writerows(cand)

    doc = {
        "schema": "b771.full_thermoml_ionic/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "archive": str(tgz.name),
        "n_xml_scanned": n_xml,
        "n_docs_with_ionic_compound": n_ionic,
        "n_candidate_docs_with_property": len(cand),
        "property_instance_counts": dict(counts),
        "n_docs_with_dielectric": sum(1 for c in cand if c["n_dielectric"] > 0),
        "note": ("candidate docs only; admitting values needs per-value parsing + identity "
                 "checks. Compare against the local 242-doc subset to see how much is NEW."),
        "status": "DISCOVERY_SCAN",
    }
    (OUT / "full_thermoml_ionic_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"xml scanned: {n_xml}  ionic docs: {n_ionic}  candidates: {len(cand)}")
    print("property counts:", dict(counts))


if __name__ == "__main__":
    main()
