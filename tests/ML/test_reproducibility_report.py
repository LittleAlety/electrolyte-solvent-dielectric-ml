"""Checks for the reproducibility report deliverable (round 14)."""

from __future__ import annotations

from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def test_reproducibility_report_exists_and_names_key_assets():
    p = ROOT / "REPRODUCIBILITY_REPORT.md"
    assert p.exists()
    text = p.read_text(encoding="utf-8")
    assert len(text) > 2000
    for token in ("INNOVATION-1", "INNOVATION-2", "INNOVATION-4", "REPRODUCIBILITY",
                  "thermoml_full", "innov2_expand_g_eff.py", "innov4_md_small.py"):
        assert token in text or token in text.replace("INNOVATION", "INNOVATION")
