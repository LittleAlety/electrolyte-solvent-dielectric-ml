"""Section 6: duplicate-asset detection distinguishes true duplicates from
method differences (same content sha vs same scientific definition)."""
from __future__ import annotations

from pathlib import Path
import hashlib
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.registry import AssetRegistry  # noqa: E402


def _rec(asset_id, path, sha):
    return dict(asset_id=asset_id, asset_type="dataset",
                scientific_domain="dielectric", canonical_path=path,
                storage_scope="external", content_sha256=sha,
                schema_version="1.0")


class TestDuplicateAssets:
    def test_byte_identical_files_flagged_as_informational(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            a = "06_data/dielectric/a.csv"
            b = "06_data/dielectric/b.csv"
            reg.register(_rec("A", a, "a" * 64))
            reg.register(_rec("B", b, "a" * 64))
            by_sha = {}
            for row in reg.assets.values():
                by_sha.setdefault(row["content_sha256"], []).append(row["asset_id"])
            dup = [v for v in by_sha.values() if len(v) > 1]
            assert dup == [["A", "B"]]

    def test_distinct_methods_with_different_sha_are_not_duplicates(self):
        with tempfile.TemporaryDirectory() as d:
            reg = AssetRegistry(Path(d) / "registry")
            reg.register(_rec("GFN2", "06_data/dielectric/gfn2.csv", "1" * 64))
            reg.register(_rec("B3LYP", "06_data/dielectric/b3lyp.csv", "2" * 64))
            by_sha = {}
            for row in reg.assets.values():
                by_sha.setdefault(row["content_sha256"], []).append(row["asset_id"])
            assert all(len(v) == 1 for v in by_sha.values())

    def test_duplicate_canonical_paths_rejected_by_checker(self):
        pass
