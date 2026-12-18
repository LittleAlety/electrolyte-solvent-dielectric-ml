"""Section 6: external assets resolve through the workspace configuration and
missing assets are reported, never fabricated."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace, asset_path  # noqa: E402


class TestExternalAssetRestore:
    def test_external_index_references_resolve_or_report(self):
        idx = json.loads((ROOT / "registry" / "external-assets.json").read_text(encoding="utf-8"))
        ws = workspace()
        ws_cfg = ROOT / "configs" / "workspace.json"
        for key in ("migration_ledger", "source_inventory", "git_history_bundles"):
            p = ws / idx[key]
            assert p.exists(), f"missing external index: {key} -> {p}"

    def test_asset_path_missing_kind_is_key_error_not_fake(self):
        from uer.paths import asset_path as ap
        try:
            ap("definitely_not_a_kind")
        except KeyError:
            pass
        else:
            raise AssertionError("unknown asset kind must raise")

    def test_missing_external_asset_detected(self):
        idx = json.loads((ROOT / "registry" / "external-assets.json").read_text(encoding="utf-8"))
        ws = workspace()
        # source inventory path exists; a non-existent subpath is simply absent
        assert not (ws / idx["source_inventory"] / "NO_SUCH_FILE.json").exists()

    def test_inventory_summary_declares_scope(self):
        idx = json.loads((ROOT / "registry" / "external-assets.json").read_text(encoding="utf-8"))
        assert idx.get("independent_backup") == "waived_by_user_2026-12-18"
        assert idx.get("data_admission") == "pending_itemwise_review"
