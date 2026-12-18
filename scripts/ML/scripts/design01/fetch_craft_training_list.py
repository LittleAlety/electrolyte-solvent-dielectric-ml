#!/usr/bin/env python
"""D01-A: fetch the CRAFT-epsilon training-set molecule list from the Zenodo archive.

The Zenodo record 23485588 stores conformer_results_paper.zip (3.5 GB).  Instead of
downloading the whole archive we read the ZIP central directory (Range requests) and
then fetch only the first ~4 KB of the compressed stream of each entry to recover the
canonical SMILES from the JSON header.

The 'chcl3' column has exactly 1393 entries (the paper's 1393 liquids); the
'acetone' column has 1410 entries (1393 + 17 excluded).  Both are recovered.

Outputs (outputs/design01/):
  craft_training_1393.json      {inchikey: {smiles, entry_hash}}
  craft_excluded_17.json        {inchikey: smiles}
  craft_training_list_manifest.json
"""

from __future__ import annotations

import json
import re
import struct
import threading
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design01"
URL = "https://zenodo.org/api/records/23485588/files/conformer_results_paper.zip/content"
PAT = re.compile(r"conformer_results_paper/([0-9a-f]+)_(.+)\.json$")
PROXY = "http://127.0.0.1:10809"


def opener():
    h = urllib.request.ProxyHandler({"http": PROXY, "https": PROXY})
    return urllib.request.build_opener(h)


def fetch_head(op, e, nbytes=4096):
    lho = e["lho"]
    csize = e["csize"]
    req = urllib.request.Request(URL, headers={"Range": f"bytes={lho}-{lho + 199}"})
    hdr = op.open(req, timeout=60).read()
    fnl = struct.unpack("<H", hdr[26:28])[0]
    ds = lho + 30 + fnl
    n = min(csize, nbytes)
    req = urllib.request.Request(URL, headers={"Range": f"bytes={ds}-{ds + n - 1}"})
    comp = op.open(req, timeout=60).read()
    out = zlib.decompressobj(-15).decompress(comp)
    m = re.search(rb'"smiles"\s*:\s*"([^"]+)"', out)
    return m.group(1).decode() if m else None


def main():
    idx = json.load(open(OUT / "zenodo_cd_index.json", encoding="utf-8"))
    by = {}
    for e in idx:
        m = PAT.match(e["name"])
        if m:
            by.setdefault(m.group(2), {})[m.group(1)] = e
    ac = by["acetone"]
    ch = by["chcl3"]
    missing = sorted(set(ac) - set(ch))
    print("acetone", len(ac), "chcl3", len(ch), "missing", len(missing), flush=True)

    # 1. fetch the 17 excluded molecules
    op = opener()
    excluded = {}
    for h in missing:
        sm = fetch_head(op, ac[h])
        excluded[h] = sm
        print("excl", h, sm, flush=True)
    (OUT / "craft_excluded_17.json").write_text(json.dumps(excluded, indent=1), encoding="utf-8")

    # 2. fetch SMILES for all 1393 chcl3 entries (parallel, resumable)
    lock = threading.Lock()
    out = {}
    prev = OUT / "craft_training_1393_partial.json"
    if prev.exists():
        try:
            out = json.loads(prev.read_text(encoding="utf-8"))
        except Exception:
            out = {}
    print("resuming with", len(out), flush=True)
    errs = []

    def work(item):
        h, e = item
        if h in out:
            return
        for attempt in range(3):
            try:
                op2 = opener()
                sm = fetch_head(op2, e)
                if sm:
                    with lock:
                        out[h] = sm
                    return
            except Exception as ex:  # noqa: BLE001
                time.sleep(1.0 + attempt)
        with lock:
            errs.append(h)

    items = list(ch.items())
    done = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        for _ in ex.map(work, items):
            done += 1
            if done % 100 == 0:
                print("progress", done, "/", len(items), "have", len(out), flush=True)
                with lock:
                    prev.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("fetched", len(out), "errors", len(errs), flush=True)
    if errs:
        print("errors sample", errs[:10])
    (OUT / "craft_training_1393.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    (OUT / "craft_training_list_manifest.json").write_text(json.dumps({
        "source": "Zenodo 10.5281/zenodo.23485588 conformer_results_paper.zip",
        "archive_md5": "8373c733d5b2a041a827eb9998453105",
        "archive_size_bytes": 3503128687,
        "zip_entries": 33824,
        "chcl3_column_n": len(ch), "acetone_column_n": len(ac),
        "excluded_17_n": len(missing),
        "smiles_fetched": len(out), "fetch_errors": len(errs),
        "method": "ZIP central directory via Range request; per-entry first 4KB partial inflate to read 'smiles' header field",
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
