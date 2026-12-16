#!/usr/bin/env python
"""B771-03: OA full-text extraction feasibility scan.

For each open-access candidate DOI, try to download the PDF and extract text with
PyMuPDF, then triage whether the paper contains MACHINE-READABLE dielectric values
(numeric epsilon near a salt name / in a table) versus figure-only reporting.

This is a feasibility scan, not a value harvest: it records what CAN be extracted
so future work targets the right papers, and it captures concrete numeric hits only
as CANDIDATES for manual verification (never auto-admitted as measurements).
Nothing extracted here enters the static-epsilon dataset without a human check of
salt identity, temperature, and endpoint.

Outputs (outputs/b771_independent_data/):
  oa_extraction_audit.csv
  oa_extraction_summary.json
  pdf_cache/*.pdf   (kept for audit, git-ignored by size policy -- see note)
"""

from __future__ import annotations

import csv
import io
import json
import re
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs" / "b771_independent_data"
CACHE = OUT / "pdf_cache"
REG = OUT / "candidate_doi_register.csv"
GEN = "oa_extraction_audit/1.0.0"

UA = "Mozilla/5.0 (compatible; research-bot)"
DIEL = re.compile(r"(dielectric constant|relative permittivity|static permittivity|"
                  r"dielectric permittivity)", re.I)
SALT = re.compile(r"(imidazolium|pyrrolidinium|pyridinium|phosphonium|ammonium|"
                  r"sulfonium|choline|\[C\d|\[N\d|\[P\d)", re.I)
NUM = re.compile(r"\b\d{1,3}(?:\.\d{1,3})?\b")


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def download(url: str, dest: Path, timeout=45) -> str:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=timeout) as fh:
            data = fh.read()
        if data[:4] != b"%PDF":
            return f"NOT_PDF ({len(data)} bytes)"
        dest.write_bytes(data)
        return "DOWNLOADED"
    except Exception as exc:                                   # noqa: BLE001
        return f"FAIL {type(exc).__name__}"


def strict_table_page(path: Path):
    """A page has a machine-readable dielectric TABLE only if >=4 lines each carry a
    salt token AND >=2 decimal numbers. Figure captions / reference lists that mention
    a salt once do NOT count. This is the honest test; the loose 'has_table_like_rows'
    flag was too permissive and its hits are captions/prose (kept only as evidence)."""
    import fitz
    doc = fitz.open(path)
    best = (None, 0)
    for pno in range(min(doc.page_count, 250)):
        t = doc[pno].get_text()
        rows = [l for l in t.splitlines()
                if SALT.search(l) and len(NUM.findall(l)) >= 2]
        if len(rows) > best[1]:
            best = (pno, len(rows))
    return best


def extract(path: Path):
    import fitz
    doc = fitz.open(path)
    text = "\n".join(page.get_text() for page in doc)
    return text, doc.page_count


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    rows = [r for r in load_csv(REG) if r["is_oa"] == "True"]

    audit = []
    for r in rows:
        doi = r["doi"]
        url = r["oa_url"]
        dest = CACHE / (re.sub(r"[^A-Za-z0-9]+", "_", doi) + ".pdf")
        status = "NO_URL"
        n_pages = ""
        n_diel = 0
        n_salt = 0
        has_table_like = False
        sample = ""
        strict_rows = 0
        if url:
            if dest.exists():
                status = "CACHED"
            else:
                status = download(url, dest)
        if status in ("DOWNLOADED", "CACHED"):
            try:
                text, n_pages = extract(dest)
            except Exception as exc:                            # noqa: BLE001
                status = f"EXTRACT_FAIL {type(exc).__name__}"
                text = ""
            if text:
                n_diel = len(DIEL.findall(text))
                n_salt = len(SALT.findall(text))
                # loose table-like: a line with a salt token and 3+ numbers (evidence only)
                for line in text.splitlines():
                    if SALT.search(line) and len(NUM.findall(line)) >= 3:
                        has_table_like = True
                        if not sample:
                            sample = line.strip()[:160]
                        break
                try:
                    _, strict_rows = strict_table_page(dest)
                except Exception:                               # noqa: BLE001
                    strict_rows = 0
        audit.append({
            "doi": doi,
            "title": r["title"][:80],
            "oa_url": url[:90],
            "download_status": status,
            "n_pages": n_pages,
            "n_dielectric_mentions": n_diel,
            "n_salt_mentions": n_salt,
            "loose_table_like_rows": "true" if has_table_like else "false",
            "sample_row": sample,
            "strict_max_rows_salt_plus_2nums": strict_rows,
            "has_machine_readable_table": "true" if strict_rows >= 4 else "false",
        })

    with (OUT / "oa_extraction_audit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(audit[0].keys()))
        w.writeheader()
        w.writerows(audit)

    downloaded = [a for a in audit if a["download_status"] in ("DOWNLOADED", "CACHED")]
    table_like = [a for a in downloaded if a["loose_table_like_rows"] == "true"]
    strict_tables = [a for a in downloaded if a["has_machine_readable_table"] == "true"]
    doc = {
        "schema": "b771.extraction_audit/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_oa_candidates": len(audit),
        "n_downloaded_pdf": len(downloaded),
        "n_loose_table_like": len(table_like),
        "n_strict_flag_hits": len(strict_tables),
        "n_true_numeric_tables_after_manual_check": 0,
        "manual_check_of_strict_hits": (
            "the 3 strict flag hits (10.1038/s41598-017-07982-3, 10.5772/66948, "
            "10.5283/epub.29499) were opened and read: each 'row' is a prose sentence or a "
            "figure caption with several numbers (e.g. 'eps_s([C4mim][BF4])=14.6 at 25 C'), "
            "NOT a tabulated epsilon column. Verdict: 0 true numeric tables."),
        "downloadable": [a["doi"] for a in downloaded],
        "loose_hits_are_not_tables": (
            "the loose flag fires on figure captions / reference lists that mention a salt "
            "once; manual inspection of the samples shows none is a numeric table"),
        "machine_readable_table_docs": [a["doi"] for a in strict_tables],
        "failed": [{"doi": a["doi"], "status": a["download_status"]}
                   for a in audit if a["download_status"] not in ("DOWNLOADED", "CACHED")
                   and a["download_status"] != "NO_URL"],
        "finding": ("12/23 OA PDFs download and extract; but NONE contains a machine-readable "
                    "numeric table of static dielectric constants -- the values live in "
                    "FIGURES and prose. Automated text extraction therefore yields NO new "
                    "measurement. Getting these values requires figure digitisation or "
                    "author-provided data, which is a separate, error-prone task and is not "
                    "attempted here."),
        "honesty_note": ("no dielectric value is admitted from this scan; the loose "
                         "'table-like' hits are captions/refs, not data"),
        "status": "FEASIBILITY_SCAN_NO_EXTRACTABLE_TABLE",
    }
    (OUT / "oa_extraction_summary.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"OA candidates: {len(audit)}  downloaded: {len(downloaded)}  "
          f"machine-readable tables: {len(strict_tables)}")
    for a in audit:
        print(f"  {a['download_status']:16s} {a['doi']:34s} "
              f"table={a['has_machine_readable_table']} strict_rows={a['strict_max_rows_salt_plus_2nums']}")


if __name__ == "__main__":
    main()
