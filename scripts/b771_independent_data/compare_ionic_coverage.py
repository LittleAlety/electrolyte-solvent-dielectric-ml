#!/usr/bin/env python
"""B771-06: compare full-archive ionic candidates vs the local 242-doc subset.

Once scan_full_thermoml_ionic.py has produced the full-archive candidate list, this
computes how much is genuinely NEW relative to the local subset the program already
uses, so the download translates into a concrete B771 finding (or an honest "no new").

Inputs:
  --full   full_thermoml_ionic_candidates.csv   (from the full-archive scan)
  --local  the local subset scan (thermoml_local_scan.csv), used to get the DOIs and
           ionic compounds already in use

Outputs (outputs/b771_independent_data/):
  ionic_coverage_delta.json
"""

from __future__ import annotations

import argparse
import csv
import io
import json
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
GEN = "ionic_coverage_delta/1.0.0"
IONIC = ("imidazolium", "pyrrolidinium", "pyridinium", "phosphonium", "sulfonium",
         "ammonium", "choline", "iodonium")


def load_csv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    raw = p.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc); break
        except UnicodeDecodeError:
            continue
    else:
        return []
    h = text.splitlines()[0] if text.splitlines() else ""
    d = ";" if h.count(";") > h.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=d))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", required=True)
    ap.add_argument("--local", required=True)
    ap.add_argument("--out", default=str(REPO_ROOT / "outputs" / "b771_independent_data"
                                         / "ionic_coverage_delta.json"))
    args = ap.parse_args()

    full = load_csv(Path(args.full))
    local = load_csv(Path(args.local))

    full_dois = {r.get("doi", "").strip().lower() for r in full if r.get("doi")}
    local_dois = {r.get("doi", "").strip().lower() for r in local if r.get("doi")}

    full_ionic_names = set()
    for r in full:
        for nm in (r.get("ionic_compounds", "") or "").split(";"):
            nm = nm.strip().lower()
            if nm and any(k in nm for k in IONIC):
                full_ionic_names.add(nm)
    local_ionic_names = set()
    for r in local:
        nm = (r.get("name", "") or "").strip().lower()
        if nm and any(k in nm for k in IONIC):
            local_ionic_names.add(nm)

    new_dois = sorted(full_dois - local_dois)
    new_names = sorted(full_ionic_names - local_ionic_names)

    doc = {
        "schema": "b771.coverage_delta/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_full_candidate_docs": len(full),
        "n_full_distinct_doi": len(full_dois),
        "n_local_distinct_doi": len(local_dois),
        "n_new_doi_in_full_not_local": len(new_dois),
        "n_new_ionic_names": len(new_names),
        "new_doi_sample": new_dois[:20],
        "new_ionic_names_sample": new_names[:20],
        "interpretation_rule": ("if n_new_doi_in_full_not_local is small, the local subset "
                                "already covered the archive's ionic dielectric entries and "
                                "the download yields NO new data (report that honestly). If "
                                "large, those DOIs are the extraction targets."),
        "caveat": "DOI-level difference only; per-value identity/endpoint checks still required before admitting any value",
        "status": "DELTA_READY",
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"full doc={len(full)} local doi={len(local_dois)} "
          f"new_doi={len(new_dois)} new_names={len(new_names)}")


if __name__ == "__main__":
    main()
