#!/usr/bin/env python3
"""Refresh an asset's canonical_path and content hash from a real file."""
from __future__ import annotations
import hashlib, os, sys
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
sys.path.insert(0, str(REPO / "src"))
from uer.registry import AssetRegistry

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

def main():
    aid, path = sys.argv[1], Path(sys.argv[2]).resolve()
    reg = AssetRegistry(REPO/"registry")
    if aid not in reg.assets: raise SystemExit(f"unknown asset {aid}")
    reg.assets[aid]['canonical_path'] = path.relative_to(WS).as_posix()
    reg.assets[aid]['content_sha256'] = sha(path)
    reg.save()
    print(f"{aid} -> {path.relative_to(WS).as_posix()} sha {sha(path)[:12]}")
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
