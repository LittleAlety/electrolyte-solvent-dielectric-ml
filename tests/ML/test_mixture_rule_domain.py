"""Contract tests for the mixture-rule applicability-domain check (round 17)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov3_new_mixtures" / "mixture_rule_domain.json"


def load():
    return json.loads(OUT.read_text(encoding="utf-8"))


def test_heuristics_are_inconsistent_between_dev_and_new():
    d = load()
    dev = d["dev_pairs"]; new = d["new_groups"]
    # water heuristic improves the new set but worsens the dev set
    assert new["heuristics"]["water->mole_linear else Licht"] < new["MAE_Lichtenecker"]
    assert dev["heuristics"]["water->mole_linear else Licht"] > dev["MAE_Lichtenecker"]
    # best-rule counts are heterogeneous
    assert len(dev["best_rule_counts"]) >= 5
    assert len(new["best_rule_counts"]) >= 4
