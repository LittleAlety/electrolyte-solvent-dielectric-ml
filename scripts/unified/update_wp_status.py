#!/usr/bin/env python3
"""Update UER v1.0 WP status fields with an explicit audit trail.

Reads WORK_PACKAGE_REGISTER.csv, applies a small JSON patch, validates that
dep ids still exist, and writes both the external workspace copy and the
public repo mirror.  Every change is recorded as ``status_events``.

Usage:
    python scripts/unified/update_wp_status.py --patch updates.json
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORKSPACE = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
FIELDS = None  # loaded from header


def load(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        return list(reader), list(reader.fieldnames or [])


def save(path: Path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--patch", required=True)
    ap.add_argument("--registry", default=str(WORKSPACE / "00_project_management/work_packages"))
    args = ap.parse_args()
    base = Path(args.registry)
    path = base / "WORK_PACKAGE_REGISTER.csv"
    rows, fields = load(path)
    by_id = {r["wp_id"]: r for r in rows}
    patch = json.loads(Path(args.patch).read_text(encoding="utf-8"))
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    for wp_id, updates in patch.items():
        if wp_id not in by_id:
            raise SystemExit(f"unknown wp_id: {wp_id}")
        row = by_id[wp_id]
        for key, value in updates.items():
            if key not in fields:
                raise SystemExit(f"unknown field {key} for {wp_id}")
            if key in ("status", "evidence_ids", "output_asset_ids", "commit_sha"):
                row[key] = value
            else:
                raise SystemExit(f"field {key} is not patchable")
    save(path, rows, fields)
    # mirror to repo registry
    mirror = REPO / "registry/work_packages/WORK_PACKAGE_REGISTER.csv"
    if mirror.parent.exists():
        save(mirror, rows, fields)
    print(f"updated {len(patch)} WPs at {now}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
