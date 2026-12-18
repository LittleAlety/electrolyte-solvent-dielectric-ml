"""Contract tests for the second long MD seeds (round 41)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def test_two_long_seeds_per_system():
    d = json.loads((INN4 / "md_long_run_summary.json").read_text(encoding="utf-8"))
    rows = d["rows"]
    m2 = [r for r in rows if r["system"] == "methanol" and r["production_ps"] == 2000.0]
    b1 = [r for r in rows if r["system"] == "Bromobenzene" and r["production_ps"] == 1000.0]
    assert len(m2) == 2 and len(b1) == 2
    assert abs(m2[0]["epsilon_md"] - m2[1]["epsilon_md"]) < 1.0     # ~3.4% seed agreement
    assert abs(b1[0]["epsilon_md"] - b1[1]["epsilon_md"]) > 0.3     # still seed-variable
    m5 = json.loads((INN2 / "m5_md_g_sensitivity.json").read_text(encoding="utf-8"))
    vals = [x["eps_M5_gMD"] for x in m5["rows"] if x["file"].startswith("md_methanol_2000ps")]
    assert len(vals) == 2 and 30.0 < min(vals) and max(vals) < 33.0
    assert (INN4 / "INNOV4_MD_LONG_SEEDS_20261217.md").exists()


def test_md_convergence_figure_exists():
    assert (ROOT / "PUBLICATION_FIGURES" / "09_md_convergence.png").exists()
