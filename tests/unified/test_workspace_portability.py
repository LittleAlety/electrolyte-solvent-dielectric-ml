"""Section 6: moving the workspace root keeps path resolution correct."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace, asset_path  # noqa: E402


class TestWorkspacePortability:
    def test_move_workspace_root_and_resolve(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d)
            orig = base / "src_ws"
            for sub in ("06_data", "07_runs", "08_evidence"):
                (orig / sub).mkdir(parents=True)
            (orig / "06_data" / "probe.txt").write_text("x", encoding="utf-8")
            moved = base / "moved_ws"
            shutil.move(str(orig), str(moved))
            cfg = moved / "cfg.json"
            cfg.write_text(json.dumps({"workspace_root": ".", "assets": {"data": "06_data"}}),
                           encoding="utf-8")
            with patch.dict(os.environ, {"UER_WORKSPACE_ROOT": str(moved)}):
                assert asset_path("data", cfg) == (moved / "06_data").resolve()
                assert (asset_path("data", cfg) / "probe.txt").exists()

    def test_config_relative_paths_not_absolute(self):
        cfgs = list((ROOT / "configs").rglob("*.json")) + list((ROOT / "configs").rglob("*.yaml"))
        for cf in cfgs:
            text = cf.read_text(encoding="utf-8", errors="ignore")
            assert "E:\\Claude Code" not in text, cf
            assert "/Users/" not in text, cf
