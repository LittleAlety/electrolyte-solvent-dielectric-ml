"""Contract tests for INNOVATION-6 screening v2 using CRAFT-predicted epsilon."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov6"


def test_screening_v2_counts_and_sources():
    s = json.loads((OUT / "innov6_screening_v2.json").read_text(encoding="utf-8"))
    assert s["CRAFT_vs_measured_De"]["n"] == 27
    assert 2.0 < s["CRAFT_vs_measured_De"]["MAE"] < 6.0
    assert s["n_high_eps_A"] == 6
    assert s["n_diluent_B"] == 2
    assert s["n_candidates"] == 8
    df = pd.read_csv(OUT / "innov6_candidates_v2.csv")
    assert len(df) == 8
    assert (df.eps_source == "CRAFT_predicted").sum() == 1
    assert "MEIM" in set(df.Abbreviation)
