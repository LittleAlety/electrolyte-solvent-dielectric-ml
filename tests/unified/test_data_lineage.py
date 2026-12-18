"""Section 6: data lineage — every derived asset has a valid parent and
upstream invalidation can be detected."""
from __future__ import annotations

from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.registry import AssetRegistry  # noqa: E402


def _rec(asset_id, path, **kw):
    base = dict(asset_id=asset_id, asset_type="dataset",
                scientific_domain="dielectric", canonical_path=path,
                storage_scope="external", content_sha256="0" * 64,
                schema_version="1.0")
    base.update(kw)
    return base


class TestDataLineage:
    def test_derived_has_valid_parent(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("P", "06_data/p.csv"))
            reg.register(_rec("C", "06_data/c.csv", source_asset_ids="P"))
            assert reg.orphans() == []

    def test_derived_without_parent_is_orphan(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("C", "06_data/c.csv", source_asset_ids="NOPE"))
            assert len(reg.orphans()) == 1

    def test_parent_content_change_marks_descendants_stale(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            parent = root / "06_data" / "p.csv"
            parent.parent.mkdir(parents=True)
            parent.write_text("v1", encoding="utf-8")
            import hashlib
            sha = hashlib.sha256(parent.read_bytes()).hexdigest()
            reg = AssetRegistry(root / "registry")
            rec = _rec("P", "06_data/p.csv", content_sha256=sha)
            reg.register(rec)
            reg.register(_rec("C", "06_data/c.csv", source_asset_ids="P"))
            # parent content changes -> verify no longer ok -> child flagged
            parent.write_text("v2", encoding="utf-8")
            res = reg.verify_content("P", root)
            assert res["ok"] is False
            stale = [r["asset_id"] for r in reg.lineage
                     if r["parent_asset_id"] == "P"
                     and reg.verify_content(r["parent_asset_id"], root)["ok"] is False]
            assert "C" in stale
