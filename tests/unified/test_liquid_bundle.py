"""UER067-UER082: liquid-state bundle must record BLOCKED MD honestly."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _f():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER067_082_LIQUID_BUNDLE.json")
                      .read_text(encoding="utf-8"))


class TestLiquidBundle:
    def test_no_new_md_runs(self):
        assert _f()["status_summary"]["new_MD_runs"] == 0

    def test_polarizable_md_blocked(self):
        pre = _f().get("polarizable_md_preflight", {})
        assert pre.get("status") == "BLOCKED"

    def test_md_capability_blocked(self):
        cap = _f().get("md_capability", {})
        assert cap.get("status") == "BLOCKED_ENVIRONMENT_INCOMPLETE"

    def test_theories_cover_67_82(self):
        th = _f()["theories"]
        assert "UER067" in th and "UER079-081" in th
