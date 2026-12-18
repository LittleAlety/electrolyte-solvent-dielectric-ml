"""Test bootstrap: make `src/` and `scripts/` importable without an install."""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
for directory in (REPO_ROOT / "src", REPO_ROOT / "scripts"):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
