"""Contract tests for decision-centric ranking metrics on benchmark v2."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov5" / "ranking_reliability_v2.json"


def test_ranking_metrics():
    d = json.loads(OUT.read_text(encoding="utf-8"))
    c = d["common_subset"]
    assert c["n"] == 146
    assert c["CRAFT"]["kendall_tau"] > 0.6
    assert c["M0"]["kendall_tau"] < 0.4
    assert c["CRAFT"]["top10_overlap"] >= 0.8
    assert c["M0"]["top10_overlap"] < 0.5
    assert c["CRAFT"]["pairwise_inversion_rate"] < c["M0"]["pairwise_inversion_rate"]
