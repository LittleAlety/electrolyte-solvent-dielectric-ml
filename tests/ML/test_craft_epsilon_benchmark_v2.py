"""Contract tests for the CRAFT-epsilon external benchmark v2 evaluation."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def load(name):
    return json.loads((INN2 / name).read_text(encoding="utf-8"))


def test_craft_benchmark_v2_eval():
    d = load("craft_epsilon_benchmark_v2_eval.json")
    assert d["n_benchmark_v2"] == 188
    assert d["n_craft_ok_matched"] == 148
    assert d["n_m0_compared"] == 146
    assert d["n_failed"] == 2
    assert 1.0 < d["CRAFT_MAE"] < 2.5
    assert d["delta_MAE_CRAFT_minus_M0"] < -3
    assert d["delta_MAE_ci95"][1] < 0
    assert d["n_CRAFT_better"] == 129


def test_craft_cache_has_150_entries():
    d = load("craft_epsilon_benchmark_v2.json")["results"]
    assert len(d) == 150


def test_report_exists():
    assert (INN2 / "INNOV2_CRAFT_BENCHMARK_V2_20261217.md").exists()


def test_figure_08_exists():
    assert (ROOT / "PUBLICATION_FIGURES" / "08_craft_external_v2.png").exists()
