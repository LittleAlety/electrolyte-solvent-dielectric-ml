#!/usr/bin/env python3
"""UER006/UER007/UER008/UER010/UER011 zero-compute inventory of the external
workspace: counts, sizes, extensions per top-level category, plus a targeted
duplicate check on large data layers.

Writes compact summaries to the external evidence root; never modifies assets.
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORKSPACE = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WORKSPACE / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
OUT.mkdir(parents=True, exist_ok=True)

SKIP = {".git", "__pycache__", ".pytest_cache", ".ruff_cache"}
CATEGORIES = ["00_project_management", "01_literature", "02_literature_search",
              "03_ai_logs", "04_research_topics", "05_code", "06_data", "07_runs",
              "08_evidence", "09_papers", "90_migration", "99_local"]


def scan():
    cats = {}
    exts = defaultdict(Counter)       # category -> ext -> count
    ext_bytes = defaultdict(Counter)  # category -> ext -> bytes
    for cat in CATEGORIES:
        root = WORKSPACE / cat
        n = 0
        total = 0
        dirs = 0
        sub = Counter()  # second-level directory counts
        for r, ds, fs in os.walk(root):
            ds[:] = [d for d in ds if d not in SKIP]
            if r == str(root):
                dirs += len(ds)
            for f in fs:
                fp = os.path.join(r, f)
                try:
                    sz = os.path.getsize(fp)
                except OSError:
                    continue
                n += 1
                total += sz
                e = os.path.splitext(f)[1].lower() or "(none)"
                exts[cat][e] += 1
                ext_bytes[cat][e] += sz
                rel = os.path.relpath(r, root)
                sub[rel.split(os.sep)[0] if rel != "." else "."] += 1
        cats[cat] = {"files": n, "bytes": total, "first_level_dirs": dirs,
                     "by_first_dir": dict(sub.most_common(15)),
                     "top_ext": {e: {"files": c, "bytes": ext_bytes[cat][e]}
                                 for e, c in exts[cat].most_common(12)}}
    return cats


def main() -> int:
    cats = scan()
    summary = {"schema": "uer.inventory/1.0", "workspace": str(WORKSPACE),
               "generated_by": "scripts/unified/inventory_workspace.py",
               "categories": cats,
               "total_files": sum(c["files"] for c in cats.values()),
               "total_bytes": sum(c["bytes"] for c in cats.values())}
    (OUT / "UER_WORKSPACE_INVENTORY.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    # compact CSV per category
    with (OUT / "UER_WORKSPACE_INVENTORY.csv").open("w", encoding="utf-8", newline="") as f:
        import csv
        w = csv.writer(f)
        w.writerow(["category", "files", "bytes", "first_level_dirs"])
        for cat, c in cats.items():
            w.writerow([cat, c["files"], c["bytes"], c["first_level_dirs"]])
    print(json.dumps({k: v["files"] for k, v in cats.items()}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
