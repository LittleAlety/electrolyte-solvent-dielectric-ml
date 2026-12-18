"""WPB7 H701/H703: results must match the pre-registered verdicts."""
from __future__ import annotations

import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D = REPO / "outputs" / "physics_completion" / "wpb7_20261216"


def test_h701_fails_both_models():
    doc = json.loads((D / "h701_lofo.json").read_text(encoding="utf-8"))
    assert doc["verdict"] == {"linear": "FAIL", "knn3": "FAIL"}
    for model in ("linear", "knn3"):
        r = doc["results"][model]
        assert r["ratio_c_over_b"] > 0.8


def test_h703_verdicts_present_and_failed():
    doc = json.loads((D / "h703_policy.json").read_text(encoding="utf-8"))
    assert doc["verdict"]
    for cell in doc["verdict"].values():
        assert cell["verdict"] == "FAIL"


def test_t4_task_columns_are_right():
    # task B of the replay is D_coord, not S_Li
    src = (REPO / "scripts" / "production" / "analysis"
           / "build_wpb7_replay_validation.py").read_text(encoding="utf-8")
    assert "label_D_coord_ev" in src
    assert '"B": 0.1074' in src


def test_h702_fails():
    doc = json.loads((D / "h702_pairs.json").read_text(encoding="utf-8"))
    assert doc["n_pairs"] >= 8
    assert doc["verdict"] == "FAIL"
    assert doc["accuracy"] < 0.8
    assert doc["false_positive_rate"] == 0.0
