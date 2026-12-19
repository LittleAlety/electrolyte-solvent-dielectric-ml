#!/usr/bin/env python3
"""Refresh the recorded content_sha256 of one or more registered assets after an
append-only log (e.g. EVIDENCE_REGISTER.csv) has changed.  Never changes the
asset bytes; only the registry row."""
from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
from uer.paths import workspace  # noqa: E402
from uer.registry import AssetRegistry, _sha256  # noqa: E402


def main(argv: list[str]) -> int:
    reg = AssetRegistry(REPO / "registry")
    ws = workspace()
    targets = argv[1:] or list(reg.assets)
    n = 0
    for aid in targets:
        row = reg.assets.get(aid)
        if row is None:
            print(f"unknown asset: {aid}")
            continue
        p = reg.resolve_path(row, ws)
        if not p.exists():
            print(f"missing file for {aid}: {p}")
            continue
        h = _sha256(p)
        if h != row["content_sha256"]:
            row["content_sha256"] = h
            n += 1
            print(f"refreshed {aid}")
    reg.save()
    print(f"refreshed {n} asset hash(es)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
