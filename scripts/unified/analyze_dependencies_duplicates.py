#!/usr/bin/env python3
"""UER007: dependency graph of the unified code (imports) from src packages
and script directories; plus UER008: duplicate-asset detection over the
authoritative asset registry (byte-identical content groups with different
asset ids) and the frozen CORE239 handoff (same InChIKey in multiple source
tables).

Zero compute; static analysis only.
"""
from __future__ import annotations

import ast
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"


def imports_of(path: Path) -> set[str]:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8", errors="ignore"))
    except SyntaxError:
        return set()
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                out.add(a.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            out.add(node.module.split(".")[0])
    return out


def main() -> int:
    src = REPO / "src"
    py_files = sorted(src.rglob("*.py"))
    internal = {p.stem for p in py_files}
    edges = []
    for p in py_files:
        for imp in sorted(imports_of(p)):
            if imp in internal:
                edges.append({"from": p.relative_to(REPO).as_posix(),
                              "to": imp, "kind": "internal"})
    # script roots: count external heavy deps per directory
    roots = defaultdict(Counter)
    for base in (REPO / "scripts").rglob("*.py"):
        rel = base.relative_to(REPO).as_posix()
        top = "/".join(rel.split("/")[:3])
        for imp in imports_of(base):
            roots[top][imp] += 1
    out = {"schema": "uer.dependency_graph/1.0",
           "src_modules": len(py_files),
           "internal_edges": edges,
           "internal_edge_count": len(edges),
           "script_dirs": len(roots),
           "script_top": {k: dict(v.most_common(12)) for k, v in
                          sorted(roots.items(), key=lambda kv: -sum(kv[1].values()))[:30]}}
    (OUT / "UER_DEPENDENCY_GRAPH.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # UER008: duplicate content groups in the asset registry
    reg_path = REPO / "registry" / "ASSET_REGISTRY.csv"
    rows = list(csv.DictReader(reg_path.open(encoding="utf-8")))
    by_sha = defaultdict(list)
    for r in rows:
        by_sha[r["content_sha256"]].append(r["asset_id"])
    dups = {h: ids for h, ids in by_sha.items() if len(ids) > 1}
    # CORE239 identity overlap with W21 handoff
    import pandas as pd
    core = pd.read_csv(REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/core239_microphysics.csv")
    w21 = pd.read_csv(REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/w21_246_microphysics.csv")
    inter = len(set(core.inchikey) & set(w21.inchikey))
    dup_facts = {
        "schema": "uer.duplicate_asset_report/1.0",
        "registry_assets": len(rows),
        "byte_identical_groups": len(dups),
        "examples": [{"sha256": h, "asset_ids": ids} for h, ids in list(dups.items())[:10]],
        "core239_rows": len(core), "w21_246_rows": len(w21),
        "core_w21_intersection": inter,
        "note": ("byte-identical registry rows are informational duplicates; distinct methods with "
                 "different content hashes are NOT duplicates. core/w21 overlap is expected identity "
                 "overlap (same molecules), not duplicate calculations."),
    }
    (OUT / "UER_DUPLICATE_ASSET_REPORT.json").write_text(
        json.dumps(dup_facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("deps edges", len(edges), "dups", len(dups), "core∩w21", inter)
    return 0


if __name__ == "__main__":
    sys.exit(main())
