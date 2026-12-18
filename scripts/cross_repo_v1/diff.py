#!/usr/bin/env python3
"""CROSS-REPO 1.0 (A side) export diff.

Usage:
    python -X utf8 scripts/cross_repo_v1/diff.py <old_pkg> <new_pkg> [--json] [--no-fail]

Compares every schema CSV by primary key (added / removed / changed rows),
header changes, and manifest/status metadata.  Exit 1 when differences exist.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


def _rows(p: Path):
    with p.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _header(p: Path):
    with p.open(encoding="utf-8", newline="") as fh:
        return next(csv.reader(fh))


def diff_packages(old: Path, new: Path, schema: dict | None = None,
                  ignore_manifest: bool = False) -> dict:
    old, new = Path(old), Path(new)
    schema = schema or common.load_schema()
    out = {"old": str(old), "new": str(new), "files": {}, "status": {}}
    for fname, spec in schema["files"].items():
        po, pn = old / fname, new / fname
        if not po.exists() and not pn.exists():
            continue
        d = {"old_exists": po.exists(), "new_exists": pn.exists()}
        if po.exists() and pn.exists():
            ho, hn = _header(po), _header(pn)
            d["header_added"] = [c for c in hn if c not in ho]
            d["header_removed"] = [c for c in ho if c not in hn]
            ro, rn = _rows(po), _rows(pn)
            pk = spec["primary_key"]
            ko = {tuple(r.get(k, "") for k in pk): r for r in ro}
            kn = {tuple(r.get(k, "") for k in pk): r for r in rn}
            added = [list(k) for k in kn if k not in ko]
            removed = [list(k) for k in ko if k not in kn]
            changed = []
            for k in kn:
                if k in ko:
                    a, b = ko[k], kn[k]
                    cols = sorted(set(a) | set(b))
                    diffs = [c for c in cols if a.get(c, "") != b.get(c, "")]
                    if diffs:
                        changed.append({"key": list(k), "columns": diffs})
            d.update({"old_rows": len(ro), "new_rows": len(rn),
                      "added": added[:50], "removed": removed[:50],
                      "changed": changed[:50], "n_added": len(added),
                      "n_removed": len(removed), "n_changed": len(changed)})
        out["files"][fname] = d
    for name in ("PACKAGE_STATUS.txt", "manifest.json"):
        po, pn = old / name, new / name
        out["status"][name] = {
            "old_sha256": common.sha256_file(po) if po.exists() else None,
            "new_sha256": common.sha256_file(pn) if pn.exists() else None,
        }
    out["identical"] = all(
        not d.get("added") and not d.get("removed") and not d.get("changed")
        and not d.get("header_added") and not d.get("header_removed")
        for d in out["files"].values()
    ) and all(
        v["old_sha256"] == v["new_sha256"]
        for k, v in out["status"].items()
        if not (ignore_manifest and k == "manifest.json")
    )
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("old_pkg")
    ap.add_argument("new_pkg")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--no-fail", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--ignore-manifest", action="store_true")
    args = ap.parse_args()
    res = diff_packages(Path(args.old_pkg), Path(args.new_pkg), ignore_manifest=args.ignore_manifest)
    text = json.dumps(res, ensure_ascii=False, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8", newline="\n")
    if args.json:
        print(text)
    else:
        print(f"DIFF {'IDENTICAL' if res['identical'] else 'DIFFERENT'} files={len(res['files'])}")
        for fname, d in res["files"].items():
            if d.get("n_added") or d.get("n_removed") or d.get("n_changed") or d.get("header_added") or d.get("header_removed") or not d.get("old_exists") or not d.get("new_exists"):
                print(f"  {fname}: +{d.get('n_added',0)} -{d.get('n_removed',0)} ~{d.get('n_changed',0)}")
    if res["identical"] or args.no_fail:
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
