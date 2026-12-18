"""Contract tests for the MD 600 ps time-convergence run (round 18)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def load():
    return json.loads((INN4 / "md_time_convergence.json").read_text(encoding="utf-8"))


def test_three_runs_and_bromobenzene_drift():
    d = load()
    assert len(d["rows"]) == 6
    assert d["methanol"]["n_runs"] == 3
    br = d["Bromobenzene"]
    assert br["n_runs"] == 3
    # 600 ps bromobenzene differs from the 200 ps runs -> not converged
    assert br["run_to_run_range"] > 1.0
    # n_eff increased with production length for methanol
    assert d["methanol"]["n_eff_values"][-1] == 14.4


def test_report_exists():
    assert (INN4 / "INNOV4_MD_600PS_20261217.md").exists()
