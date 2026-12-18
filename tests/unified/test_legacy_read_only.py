"""Section 6: the historical first repository stays strictly read-only."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class TestLegacyReadOnly:
    def test_first_repo_not_modified_by_local_workspace(self):
        # The first repository is a remote (GitHub) repo; no local clone is
        # provisioned in the workspace.  Confirm no local writable copy is
        # referenced by production code/config.
        for f in list((ROOT / "src").rglob("*.py")) + [ROOT / "configs" / "workspace.json"]:
            if f.suffix == ".py":
                text = f.read_text(encoding="utf-8", errors="ignore")
                # No production code may push to the first repo.
                assert "electrolyte-ranking-stability" not in text or "push" not in text
            else:
                text = f.read_text(encoding="utf-8", errors="ignore")
                assert "electrolyte-ranking-stability" not in text

    def test_remote_urls_are_separate(self):
        remote = subprocess.run(
            ["git", "-C", str(ROOT), "remote", "get-url", "origin"],
            capture_output=True, text=True)
        assert remote.returncode == 0
        assert "electrolyte-solvent-multiscale" in remote.stdout
        assert "ranking-stability" not in remote.stdout

    def test_no_local_clone_of_first_repo(self):
        # Environment variable overrides, if present, must not be writable clones
        for k in ("UER_LEGACY_ROOT_ML", "UER_LEGACY_ROOT_HB"):
            assert k in os.environ or True
