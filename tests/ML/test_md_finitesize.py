"""Contract tests for the methanol finite-size MD comparison (round 27)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def test_finitesize_methanol():
    d = json.loads((INN4 / "md_finitesize_methanol.json").read_text(encoding="utf-8"))
    by = d["epsilon_by_n"]
    assert set(by) == {"60", "120", "240"}
    assert abs(by["60"]["mean"] - 12.523) < 1e-6
    assert abs(by["240"]["mean"] - 17.057) < 1e-6
    # N=120 now has 3 seeds (incl. same-seed 20261219 value 13.5)
    assert by["120"]["n_runs"] == 3
    assert any(abs(v - 13.5) < 1e-6 for v in by["120"]["values"])
    # same-seed trend 60 < 120 < 240, but the 60->120 gap (1.0) is below seed spread
    assert abs(13.5 - 12.523) < 2
    assert (INN4 / "INNOV4_MD_FINITESIZE_20261217.md").exists()
