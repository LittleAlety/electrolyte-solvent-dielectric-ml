"""Contract tests for the INNOVATION-4 independent-seed MD repeat (round 15)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def load():
    return json.loads((INN4 / "md_pair_seed_comparison.json").read_text(encoding="utf-8"))


def test_two_seeds_present_and_bromobenzene_not_converged():
    d = load()["systems"]
    assert set(d) == {"methanol", "Bromobenzene"}
    assert d["methanol"]["status"] == "TWO_SEEDS_PREFLIGHT"
    assert d["methanol"]["rel_diff_pct"] < 10
    # bromobenzene seed-to-seed difference is large -> 200 ps not converged
    assert d["Bromobenzene"]["rel_diff_pct"] > 20
    assert d["Bromobenzene"]["n_eff_seed2"] == 5.0


def test_report_and_new_seed_file_exist():
    assert (INN4 / "INNOV4_MD_SEED_REPEAT_20261216.md").exists()
    assert (INN4 / "md_pair_200ps_seed20261217.json").exists()
