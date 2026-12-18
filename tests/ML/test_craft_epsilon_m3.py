"""Contract tests for the CRAFT-epsilon cross-check and delta-learning test."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN2 = ROOT / "outputs" / "innovation" / "innov2"


def load(name):
    return json.loads((INN2 / name).read_text(encoding="utf-8"))


def test_craft_epsilon_independent_eval():
    d = load("craft_epsilon_n79_eval.json")
    assert d["n_total_n79"] == 79
    assert d["n_with_craft_ok"] == 77
    assert 4.0 < d["MAE"] < 5.5
    assert d["RMSE"] > 10


def test_delta_learning_on_craft_residual_fails():
    d = load("innov2_delta_craft.json")
    assert d["n"] == 77
    assert 4.0 < d["M3_MAE"] < 5.5
    for a, v in d["alpha_results"].items():
        assert v["resid_pred_corr"] < 0.1
        assert v["M3_plus_residual_MAE"] > d["M3_MAE"]


def test_report_exists():
    assert (INN2 / "INNOV2_CRAFT_CROSSCHECK_DELTA_20261216.md").exists()
