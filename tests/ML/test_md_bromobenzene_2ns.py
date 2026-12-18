"""Contract tests for the bromobenzene 2 ns MD run (round 45)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def test_2ns_bromobenzene():
    d = json.loads((INN4 / "md_long_run_summary.json").read_text(encoding="utf-8"))
    rows = [r for r in d["rows"] if r["production_ps"] == 2000.0 and r["system"] == "Bromobenzene" and r["seed"] == 20261223]
    assert len(rows) == 1
    assert abs(rows[0]["epsilon_md"] - 3.514) < 1e-6
    assert rows[0]["n_eff"] == 43.8
    m5 = json.loads((INN2 / "m5_md_g_sensitivity.json").read_text(encoding="utf-8"))
    r = [x for x in m5["rows"] if x["file"].startswith("md_bromobenzene_2000ps_seed20261223")]
    assert len(r) == 1 and abs(r[0]["eps_M5_gMD"] - 6.89) < 1e-2
    assert (INN4 / "INNOV4_MD_BROMOBENZENE_2NS_20261217.md").exists()
