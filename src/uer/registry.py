"""Minimal unified research-asset registry (UER v1.0 section 5).

Relation tables are CSV (exchange format), not one wide super-CSV.
The registry file itself is a small index; large payloads live at
``canonical_path`` resolved through the workspace configuration.
"""
from __future__ import annotations

import csv
import hashlib
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

from uer.classification import validate_asset_record, classify

ASSET_FIELDS = [
    "asset_id", "asset_type", "scientific_domain", "canonical_path",
    "storage_scope", "content_sha256", "schema_version", "source_asset_ids",
    "producer_commit", "calculation_id", "observation_id", "created_at",
    "qc_status", "evidence_level", "availability", "license_status",
    "supersedes_asset_id",
]
LINEAGE_FIELDS = ["asset_id", "parent_asset_id", "relation", "recorded_at"]
LINK_FIELDS = ["wp_id", "asset_id", "role", "expected_version",
               "required", "acceptance_status"]


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class AssetRegistry:
    """CSV-backed relational registry with a small in-memory index."""

    def __init__(self, root: Path | None = None):
        self.root = Path(root) if root else self._default_root()
        self.root.mkdir(parents=True, exist_ok=True)
        self.assets_path = self.root / "ASSET_REGISTRY.csv"
        self.lineage_path = self.root / "DATA_LINEAGE.csv"
        self.links_path = self.root / "WP_ASSET_LINKS.csv"
        self.assets: dict[str, dict] = {}
        self.lineage: list[dict] = []
        self.links: list[dict] = []
        self._load()

    @staticmethod
    def _default_root() -> Path:
        env = os.environ.get("UER_ASSET_REGISTRY_ROOT")
        if env:
            return Path(env)
        return Path(__file__).resolve().parents[2] / "registry"

    def _read(self, path: Path, fields: list[str]) -> list[dict]:
        if not path.exists():
            return []
        with path.open("r", encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))

    def _write(self, path: Path, fields: list[str], rows: Iterable[dict]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            for row in rows:
                w.writerow({k: row.get(k, "") for k in fields})

    def _load(self) -> None:
        self.assets = {r["asset_id"]: r for r in self._read(self.assets_path, ASSET_FIELDS)}
        self.lineage = self._read(self.lineage_path, LINEAGE_FIELDS)
        self.links = self._read(self.links_path, LINK_FIELDS)

    def save(self) -> None:
        self._write(self.assets_path, ASSET_FIELDS, self.assets.values())
        self._write(self.lineage_path, LINEAGE_FIELDS, self.lineage)
        self._write(self.links_path, LINK_FIELDS, self.links)

    def register(self, record: dict, *, strict: bool = True) -> dict:
        errors = validate_asset_record(record)
        if errors and strict:
            raise ValueError("invalid asset record: " + "; ".join(errors))
        asset_id = record["asset_id"]
        if asset_id in self.assets:
            raise ValueError(f"asset_id already registered: {asset_id}")
        row = {k: record.get(k, "") for k in ASSET_FIELDS}
        row.setdefault("created_at", "")
        if not row["created_at"]:
            row["created_at"] = _now()
        self.assets[asset_id] = row
        for parent in str(record.get("source_asset_ids") or "").split(";"):
            parent = parent.strip()
            if parent:
                self.lineage.append({"asset_id": asset_id, "parent_asset_id": parent,
                                     "relation": "derived_from", "recorded_at": _now()})
        return row

    def link_wp(self, wp_id: str, asset_id: str, role: str,
                expected_version: str = "", required: str = "true",
                acceptance_status: str = "pending") -> dict:
        row = {"wp_id": wp_id, "asset_id": asset_id, "role": role,
               "expected_version": expected_version, "required": required,
               "acceptance_status": acceptance_status}
        self.links.append(row)
        return row

    def resolve_path(self, record: dict, workspace_root: Path) -> Path:
        return (Path(workspace_root) / record["canonical_path"]).resolve()

    def verify_content(self, asset_id: str, workspace_root: Path) -> dict:
        row = self.assets[asset_id]
        path = self.resolve_path(row, workspace_root)
        if not path.exists():
            return {"asset_id": asset_id, "ok": False, "reason": "missing",
                    "path": str(path)}
        actual = _sha256(path)
        ok = actual == row["content_sha256"]
        return {"asset_id": asset_id, "ok": ok, "path": str(path),
                "sha256": actual,
                "reason": "" if ok else "content_sha256 mismatch"}

    def children(self, asset_id: str) -> list:
        return [r["asset_id"] for r in self.lineage if r["parent_asset_id"] == asset_id]

    def orphans(self) -> list:
        known = set(self.assets)
        return [r for r in self.lineage if r["parent_asset_id"] not in known]


def check_canonical_paths(assets: dict, workspace_root: Path) -> list:
    """Every registered asset must have a unique, workspace-resolvable path."""
    seen: dict[str, str] = {}
    errors = []
    for asset_id, row in assets.items():
        raw = row.get("canonical_path", "")
        if not raw:
            errors.append(f"{asset_id}: empty canonical_path")
            continue
        resolved = str((Path(workspace_root) / raw).resolve())
        if resolved in seen:
            errors.append(f"duplicate canonical_path: {resolved} ({seen[resolved]} vs {asset_id})")
        seen[resolved] = asset_id
        if not classify(raw).get("valid", True):
            errors.append(f"{asset_id}: invalid classification for {raw}")
    return errors
