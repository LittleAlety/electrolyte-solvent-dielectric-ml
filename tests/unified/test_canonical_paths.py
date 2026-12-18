"""Section 6: canonical paths resolvable through workspace configuration."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace, asset_path, legacy_project_root  # noqa: E402


class TestCanonicalPaths:
    def test_workspace_config_categories_resolve(self):
        root = workspace()
        for kind in ("data", "runs", "evidence", "papers", "literature",
                     "sessions", "migration"):
            path = asset_path(kind)
            assert path.exists(), path
            assert str(path).startswith(str(root)), (kind, path)

    def test_workspace_root_is_external_not_repo(self):
        root = workspace()
        assert root.name == "electrolyte-solvent-workspace"
        assert root != ROOT

    def test_relocation_via_env_override(self):
        with tempfile.TemporaryDirectory() as d:
            relocated = Path(d) / "moved"
            relocated.mkdir()
            with patch.dict(os.environ, {"UER_WORKSPACE_ROOT": str(relocated)}):
                assert workspace() == relocated.resolve()

    def test_legacy_project_roots(self):
        for project in ("ML", "HB"):
            p = legacy_project_root(project)
            assert p.exists(), p

    def test_no_hardcoded_drive_in_production_code(self):
        src = ROOT / "src" / "uer"
        for f in src.glob("*.py"):
            text = f.read_text(encoding="utf-8")
            assert "E:\\" not in text, f
            assert "C:\\" not in text, f
            assert "Users\\" not in text, f
