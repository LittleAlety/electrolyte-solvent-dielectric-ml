"""Contract tests for the INNOVATION-6 preliminary screening (round 10)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov6"


def test_candidate_solvents_file_and_counts():
    df = pd.read_csv(ROOT / "CANDIDATE_SOLVENTS.csv")
    s = json.loads((OUT / "innov6_summary.json").read_text(encoding="utf-8"))
    assert s["n_high_eps"] == 5
    assert s["n_diluent"] == 2
    assert len(df) == s["n_candidate_rows"] == 12
    assert {"TMP", "DMI", "DMSO", "DMF", "DMA", "EEE", "DEGDME"} <= set(df.Abbreviation)
    # conflicting COMBAT values must not be candidates
    assert not {"NMA", "ACN"} & set(df.Abbreviation)


def test_mixture_design_has_valid_compositions():
    md = pd.read_csv(OUT / "innov6_mixture_design.csv")
    assert len(md) == 5
    for c in ("x_cosolv_Lichtenecker", "x_cosolv_Looyenga"):
        assert md[c].notna().all()
        assert ((md[c] > 0) & (md[c] < 1)).all()


def test_report_exists():
    assert (ROOT / "MIXTURE_DESIGN_REPORT.md").exists()
    assert (ROOT / "CANDIDATE_SOLVENTS.csv").exists()
