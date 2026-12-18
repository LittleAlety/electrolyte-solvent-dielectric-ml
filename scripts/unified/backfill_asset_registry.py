#!/usr/bin/env python3
"""UER013/UER031: backfill the minimal UER asset registry with the authoritative
existing research assets (CROSS-REPO export packages + frozen tables + UER
evidence outputs).  Canonical paths are workspace-relative; content hashes are
computed from the real bytes.  No asset is modified.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
sys.path.insert(0, str(REPO / "src"))
from uer.registry import AssetRegistry  # noqa: E402

OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
REG = REPO / "registry"


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(p: Path) -> str:
    return p.resolve().relative_to(WS.resolve()).as_posix()


def main() -> int:
    reg = AssetRegistry(REG)
    n = 0

    def add(asset_id, path, domain, atype, level="QC-A", source="", scope="external",
            observer="", calc=""):
        nonlocal n
        if asset_id in reg.assets:
            return
        r = dict(asset_id=asset_id, asset_type=atype, scientific_domain=domain,
                 canonical_path=rel(path), storage_scope=scope,
                 content_sha256=sha(path), schema_version="1.0",
                 source_asset_ids=source, producer_commit="", calculation_id=calc,
                 observation_id=observer, qc_status="passed", evidence_level=level,
                 availability="present", license_status="see source",
                 supersedes_asset_id="")
        reg.register(r)
        n += 1

    # A v1.0 formal export (8 tables + manifest + contract)
    A10 = REPO / "outputs/cross_repo_v1/export"
    for f in sorted(A10.glob("*.csv")):
        add(f"ASSET-A10-{f.stem}", f, "molecular_identity" if "IDENTITY" in f.stem else "cross",
            "dataset", "QC-A")
    add("ASSET-A10-MANIFEST", A10 / "manifest.json", "cross", "registry", "QC-A")
    # A v1.1 increment
    A11 = REPO / "outputs/cross_repo_v1_1/import/a_1_1/export"
    for f in sorted(A11.glob("*.csv")):
        add(f"ASSET-A11-{f.stem}", f, "electronic_structure" if "OBSERV" in f.stem else "cross",
            "dataset", "QC-A", source="ASSET-A10-MANIFEST")
    add("ASSET-A11-MANIFEST", REPO / "outputs/cross_repo_v1_1/import/a_1_1/manifest.json",
        "cross", "registry", "QC-A", source="ASSET-A10-MANIFEST")
    # frozen handoff tables used by method comparison
    h = REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff"
    for f in ("core239_microphysics.csv", "w21_246_microphysics.csv",
              "cross_repo_identity_union.csv", "identity_conflicts.csv"):
        add(f"ASSET-FROZEN-{Path(f).stem}", h / f, "electronic_structure", "dataset", "QC-A")
    # UER evidence outputs (external)
    for f in sorted(OUT.glob("*")):
        if f.is_file():
            add(f"ASSET-UER-EV-{f.stem}", f, "cross", "evidence_report", "QC-B", scope="external")
    # WP links for the main scientific packages
    for wp, aid in [("UER024", "ASSET-A10-MOLECULE_IDENTITY_MASTER"),
                    ("UER025", "ASSET-A11-MANIFEST"),
                    ("UER051", "ASSET-FROZEN-core239_microphysics"),
                    ("UER052", "ASSET-FROZEN-core239_microphysics")]:
        if aid in reg.assets and not any(l["wp_id"] == wp and l["asset_id"] == aid for l in reg.links):
            reg.link_wp(wp, aid, "INPUT", acceptance_status="accepted")
    reg.save()
    print(f"registered {n} assets; total {len(reg.assets)}; history {len(reg.lineage)} links {len(reg.links)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
