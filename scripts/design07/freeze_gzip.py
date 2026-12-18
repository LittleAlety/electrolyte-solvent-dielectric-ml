#!/usr/bin/env python
"""Rewrite D07 .csv.gz outputs with fixed gzip mtime (0), verify decompressed content unchanged."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design07"
files = sorted(OUT.rglob("*.csv.gz"))
rows = []
for p in files:
    before = gzip.decompress(p.read_bytes())
    hb = hashlib.sha256(before).hexdigest()
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0, filename="") as gz:
        gz.write(before)
    new = buf.getvalue()
    p.write_bytes(new)
    after = gzip.decompress(p.read_bytes())
    ha = hashlib.sha256(after).hexdigest()
    rows.append({"path": str(p.relative_to(ROOT)).replace("\\", "/"),
                 "content_sha256_before": hb, "content_sha256_after": ha,
                 "content_equal": hb == ha, "gzip_sha256_mtime0": hashlib.sha256(new).hexdigest(),
                 "gzip_mtime": 0, "bytes": len(new)})
assert all(r["content_equal"] for r in rows), "content changed on gzip freeze"
(OUT / "metrics/gzip_freeze.json").write_text(json.dumps({"schema": "design07.gzip_freeze/v1", "files": rows}, indent=2), encoding="utf-8")
print(json.dumps({"n_files": len(rows), "all_content_equal": all(r["content_equal"] for r in rows),
                  "total_bytes": sum(r["bytes"] for r in rows), "files": [r["path"] for r in rows]}, indent=2))
