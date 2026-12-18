"""Contract tests for INNOVATION-1 benchmark v2 (round 12)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs" / "innovation" / "innov1"


def load(name):
    return json.loads((INN1 / name).read_text(encoding="utf-8"))


def test_benchmark_v2_sources_and_filters():
    s = load("nbs514_open_benchmark_v2.json")
    assert s["n_rows_raw"] == 669
    assert s["n_molecules_v2"] == 188
    assert s["by_source"]["nbs514_expansion"] == 167
    df = pd.read_csv(INN1 / "nbs514_open_benchmark_v2.csv")
    assert len(df) == 188
    assert df.inchikey.nunique() == 188
    assert (df.phase.str.lower() == "liquid").all()
    assert ((df.frequency_mhz.isna()) | (df.frequency_mhz == 0)).all()


def test_m0_external_v2_fails_with_negative_predictions():
    r = load("m0_on_benchmark_v2.json")
    assert r["n_test"] == 188
    assert r["MAE"] > 5  # not passing any 10% bar over a strong baseline
    assert r["n_negative_predictions"] > 50
    fg = r["family_gate"]
    assert fg["n_accept"] == 182
    assert fg["MAE_accept"] < fg["MAE_accept_all"]
    assert fg["max_err_accept"] > 50


def test_report_exists():
    assert (INN1 / "BENCHMARK_V2_20261216.md").exists()
