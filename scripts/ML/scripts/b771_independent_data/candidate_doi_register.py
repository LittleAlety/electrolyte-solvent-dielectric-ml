#!/usr/bin/env python
"""B771-02: candidate independent-ionic-DOI register via OpenAlex.

The program's binding data limit is 6 original DOIs. This script does step 1 of
B771's data expansion -- DISCOVERY (not extraction): query OpenAlex for
ionic-liquid dielectric / permittivity / relaxation papers, keep those whose title
is on-topic, mark which are already in the program, and flag open-access status so
future extraction targets the ones actually reachable.

It deliberately does NOT claim any measurement: a discovered DOI is a candidate,
not a captured value. Extraction of numbers from a paywalled PDF is a separate,
honestly-blocked step.

Outputs (outputs/b771_independent_data/):
  candidate_doi_register.csv
  b771_candidate_summary.json
"""

from __future__ import annotations

import csv
import io
import json
import re
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = REPO_ROOT / "outputs" / "b771_independent_data"
GEN = "candidate_doi_register/1.0.0"

EXISTING = {
    "10.1002/cphc.200800483", "10.1002/cphc.200900642", "10.1021/je101184s",
    "10.1021/jp502935t", "10.1021/jp800852z", "10.1021/jp9024574",
}
QUERIES = [
    "ionic liquid dielectric permittivity",
    "ionic liquid dielectric relaxation spectroscopy",
    "protic ionic liquid dielectric constant",
    "ionic liquid relative permittivity measurement",
]
ON_TOPIC = re.compile(r"(dielectric|permittivit|relaxation|microwave)", re.I)
IL = re.compile(r"(ionic liquid|imidazolium|pyrrolidinium|ammonium|phosphonium|pyridinium)", re.I)


def fetch(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "electrolyte-ml/0.0 research"})
    with urllib.request.urlopen(req, timeout=40) as fh:
        return json.loads(fh.read().decode("utf-8"))


def norm_doi(d):
    if not d:
        return None
    return d.replace("https://doi.org/", "").strip().lower()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    seen = {}
    for q in QUERIES:
        url = ("https://api.openalex.org/works?" +
               urllib.parse.urlencode({"search": q, "per-page": 50,
                                       "mailto": "research@example.org"}))
        try:
            data = fetch(url)
        except Exception as exc:                               # noqa: BLE001
            print("query failed:", q, exc)
            continue
        for it in data.get("results", []):
            doi = norm_doi(it.get("doi"))
            if not doi:
                continue
            title = (it.get("title") or "")
            if not (ON_TOPIC.search(title) and IL.search(title)):
                continue
            if doi in seen:
                continue
            seen[doi] = {
                "doi": doi,
                "title": title,
                "year": it.get("publication_year", ""),
                "cited_by": it.get("cited_by_count", 0),
                "is_oa": bool(it.get("open_access", {}).get("is_oa")),
                "oa_url": (it.get("open_access", {}) or {}).get("oa_url", ""),
                "venue": ((it.get("primary_location") or {}).get("source") or {}).get("display_name", ""),
                "in_program": "true" if doi in EXISTING else "false",
            }

    rows = sorted(seen.values(), key=lambda r: (-r["cited_by"]))
    with (OUT / "candidate_doi_register.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["doi", "title", "year", "cited_by", "is_oa",
                                           "oa_url", "venue", "in_program"])
        w.writeheader()
        w.writerows(rows)

    new_rows = [r for r in rows if r["in_program"] == "false"]
    new_oa = [r for r in new_rows if r["is_oa"]]
    doc = {
        "schema": "b771.candidate_register/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "source": "OpenAlex works search (title-filtered to ionic-liquid dielectric topics)",
        "queries": QUERIES,
        "n_candidates": len(rows),
        "n_new": len(new_rows),
        "n_new_open_access": len(new_oa),
        "n_in_program": sum(1 for r in rows if r["in_program"] == "true"),
        "top_new_candidates": [{"doi": r["doi"], "title": r["title"][:80],
                                "year": r["year"], "is_oa": r["is_oa"],
                                "cited_by": r["cited_by"]} for r in new_rows[:10]],
        "honesty_note": ("a discovered DOI is a CANDIDATE, not a captured measurement. "
                         "This register says which papers exist and which are open access; "
                         "no value is extracted here. Extraction from paywalled PDFs remains "
                         "blocked and is recorded as such."),
        "status": "DISCOVERY_ONLY",
    }
    (OUT / "b771_candidate_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"candidates: {len(rows)}  new: {len(new_rows)}  new OA: {len(new_oa)}")
    for r in new_rows[:8]:
        print(f"  {'OA' if r['is_oa'] else '  '} {r['doi']:38s} {r['title'][:56]}")


if __name__ == "__main__":
    main()
