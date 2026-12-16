"""Contract tests for the methanol finite-size MD comparison (round 27)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def test_finitesize_methanol():
    d = json.loads((INN4 / "md_finitesize_methanol.json").read_text(encoding="utf-8"))
    by = d["epsilon_by_n"]
    assert set(by) == {"60", "120", "240"}
    assert abs(by["60"]["mean"] - 12.523) < 1e-6
    assert abs(by["240"]["mean"] - 17.057) < 1e-6
    # N=60 is clearly below N=120/N=240
    assert by["60"]["mean"] < by["120"]["mean"] - 2
    assert (INN4 / "INNOV4_MD_FINITESIZE_20261217.md").exists()
