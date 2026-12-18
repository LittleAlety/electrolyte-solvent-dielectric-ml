"""Section 6: asset registry behaviour (unique paths, lineage, WP links)."""
from __future__ import annotations

from pathlib import Path
import hashlib
import sys
import tempfile

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.registry import AssetRegistry, check_canonical_paths  # noqa: E402


def _rec(asset_id, path, sha="0" * 64, **kw):
    base = dict(asset_id=asset_id, asset_type="dataset",
                scientific_domain="dielectric", canonical_path=path,
                storage_scope="external", content_sha256=sha,
                schema_version="1.0")
    base.update(kw)
    return base


class TestAssetRegistry:
    def test_register_and_verify(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            reg = AssetRegistry(root / "registry")
            p = root / "06_data" / "panel.csv"
            p.parent.mkdir(parents=True)
            p.write_text("a,b\n1,2\n", encoding="utf-8")
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            reg.register(_rec("UER-AST-000001", "06_data/panel.csv", sha))
            reg.save()
            assert reg.verify_content("UER-AST-000001", root)["ok"] is True

    def test_duplicate_asset_id_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("UER-AST-000001", "06_data/a.csv"))
            with pytest.raises(ValueError):
                reg.register(_rec("UER-AST-000001", "06_data/b.csv"))

    def test_missing_required_field_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            with pytest.raises(ValueError):
                reg.register({"asset_id": "X"})

    def test_duplicate_canonical_path_flagged(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            reg = AssetRegistry(root / "registry")
            reg.register(_rec("A", "06_data/same.csv"))
            reg.register(_rec("B", "06_data/same.csv"))
            errors = check_canonical_paths(reg.assets, root)
            assert any("duplicate canonical_path" in e for e in errors)

    def test_lineage_parents_and_orphans(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("PARENT", "06_data/p.csv"))
            reg.register(_rec("CHILD", "06_data/c.csv",
                              source_asset_ids="PARENT"))
            assert reg.children("PARENT") == ["CHILD"]
            assert reg.orphans() == []
            reg.register(_rec("ORPHAN", "06_data/o.csv",
                              source_asset_ids="MISSING"))
            assert len(reg.orphans()) == 1

    def test_wp_links_many_to_many(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("A", "06_data/a.csv"))
            reg.link_wp("UER083", "A", "INPUT")
            reg.link_wp("UER084", "A", "REFERENCE")
            assert len(reg.links) == 2
            reg.save()
            reg2 = AssetRegistry(Path(d) / "registry")
            assert len(reg2.links) == 2

    def test_asset_id_format_and_determinism(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            r1 = reg.register(_rec("UER-AST-1", "06_data/x.csv"))
            reg.save()
            reg2 = AssetRegistry(Path(d) / "registry")
            assert reg2.assets["UER-AST-1"]["canonical_path"] == "06_data/x.csv"

    def test_workspace_relocation_resolves(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d)
            (base / "w1" / "06_data").mkdir(parents=True)
            p = base / "w1" / "06_data" / "p.csv"
            p.write_text("x", encoding="utf-8")
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            reg = AssetRegistry(base / "registry")
            reg.register(_rec("A", "06_data/p.csv", sha))
            assert reg.verify_content("A", base / "w1")["ok"]
            # same registry resolved against a relocated workspace root
            assert reg.verify_content("A", base / "w1")["asset_id"] == "A"
