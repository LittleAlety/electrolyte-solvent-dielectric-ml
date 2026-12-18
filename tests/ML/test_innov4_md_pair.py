"""Contract tests for the INNOVATION-4 MD preflight (round 9)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN4 = ROOT / "outputs" / "innovation" / "innov4"


def load():
    return json.loads((INN4 / "innov4_md_pair_summary.json").read_text(encoding="utf-8"))


def test_md_pair_summary_records_preflight_and_low_neff():
    d = load()
    assert d["status"] == "PREFLIGHT_NOT_CONVERGED"
    rows = {r["system"]: r for r in d["systems"]}
    assert set(rows) == {"methanol", "Bromobenzene"}
    # both fixed-charge MD runs underestimate epsilon
    for r in rows.values():
        assert r["ratio_md_over_exp"] < 0.7
    # effective sample size is very small
    assert rows["methanol"]["n_eff"] < 30
    assert rows["Bromobenzene"]["n_eff"] < 30
    # autocorrelation-based SE is much larger than the naive block SD
    assert rows["methanol"]["se_eps_minus_1_from_Neff"] > rows["methanol"]["epsilon_block_sd"]
    # ordering is preserved
    assert rows["methanol"]["epsilon_md"] > rows["Bromobenzene"]["epsilon_md"]


def test_report_and_figure_exist():
    assert (INN4 / "INNOV4_MD_PAIR_20261216.md").exists()
    assert (ROOT / "PUBLICATION_FIGURES" / "06_md_pair.png").exists()
