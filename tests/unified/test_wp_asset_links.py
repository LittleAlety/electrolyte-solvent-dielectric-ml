"""Section 6: WP_ASSET_LINKS many-to-many links and relocatability."""
from __future__ import annotations

from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.registry import AssetRegistry  # noqa: E402


def _rec(asset_id, path):
    return dict(asset_id=asset_id, asset_type="dataset",
                scientific_domain="dielectric", canonical_path=path,
                storage_scope="external", content_sha256="0" * 64,
                schema_version="1.0")


class TestWpAssetLinks:
    def test_roles_and_acceptance_status(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("A", "06_data/a.csv"))
            for role in ("INPUT", "OUTPUT", "REFERENCE",
                         "NEGATIVE_EVIDENCE", "VALIDATION"):
                reg.link_wp("UER001", "A", role)
            assert {r["role"] for r in reg.links} == {
                "INPUT", "OUTPUT", "REFERENCE", "NEGATIVE_EVIDENCE", "VALIDATION"}

    def test_deliverable_relocatable_through_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("DELIVERY-1", "08_evidence/audit/report.md"))
            link = reg.link_wp("UER129", "DELIVERY-1", "OUTPUT",
                               acceptance_status="pending")
            assert link["wp_id"] == "UER129"
            found = [a for a in reg.assets.values() if a["asset_id"] == "DELIVERY-1"]
            assert found and found[0]["canonical_path"]

    def test_wp_links_persist(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d) / "registry"
            reg = AssetRegistry(base)
            reg.register(_rec("A", "06_data/a.csv"))
            reg.link_wp("UER001", "A", "OUTPUT")
            reg.save()
            reg2 = AssetRegistry(base)
            assert reg2.links[0]["wp_id"] == "UER001"
            assert reg2.links[0]["role"] == "OUTPUT"
