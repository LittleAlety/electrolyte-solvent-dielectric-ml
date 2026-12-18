"""Contract tests for the bromobenzene 1 ns MD run (round 38)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def test_1ns_bromobenzene():
    d = json.loads((INN4 / "md_long_run_summary.json").read_text(encoding="utf-8"))
    rows = [r for r in d["rows"] if r["production_ps"] == 1000.0 and r["system"] == "Bromobenzene"
            and r["seed"] == 20261221]
    assert len(rows) == 1
    assert abs(rows[0]["epsilon_md"] - 3.14) < 1e-6
    assert rows[0]["n_eff"] == 23.6
    m5 = json.loads((INN2 / "m5_md_g_sensitivity.json").read_text(encoding="utf-8"))
    r = [x for x in m5["rows"] if x["file"].startswith("md_bromobenzene_1000ps_seed20261221")]
    assert len(r) == 1 and abs(r[0]["eps_M5_gMD"] - 6.161) < 1e-2
    assert (INN4 / "INNOV4_MD_1NS_BROMOBENZENE_20261217.md").exists()
