"""Contract tests for the methanol 2 ns MD run (round 36)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def test_2ns_methanol():
    d = json.loads((INN4 / "md_long_run_summary.json").read_text(encoding="utf-8"))
    rows = [r for r in d["rows"] if r["production_ps"] == 2000.0 and r["system"] == "methanol"
            and r["seed"] == 20261221]
    assert len(rows) == 1
    assert abs(rows[0]["epsilon_md"] - 17.712) < 1e-6
    assert rows[0]["n_eff"] == 77.5
    m5 = json.loads((INN2 / "m5_md_g_sensitivity.json").read_text(encoding="utf-8"))
    r = [x for x in m5["rows"] if x["file"].startswith("md_methanol_2000ps_seed20261221")]
    assert len(r) == 1 and abs(r[0]["eps_M5_gMD"] - 32.017) < 1e-2
    assert (INN4 / "INNOV4_MD_2NS_METHANOL_20261217.md").exists()
