"""Contract tests for the M5 MD-g sensitivity table."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov2" / "m5_md_g_sensitivity.json"


def test_m5_sensitivity():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    rows = d["rows"]
    assert len(rows) == 8
    meth = [r for r in rows if r["system"] == "methanol"]
    bromo = [r for r in rows if r["system"] == "Bromobenzene"]
    assert len(meth) == 5 and len(bromo) == 3
    vals = [r["eps_M5_gMD"] for r in bromo]
    assert min(vals) < 4.5 and max(vals) > 7.0
    assert any(abs(r["eps_M5_gMD"] - 22.386) < 1e-2 for r in meth)
