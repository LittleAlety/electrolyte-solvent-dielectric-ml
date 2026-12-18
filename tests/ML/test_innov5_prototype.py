"""Contract tests for the INNOVATION-5 sufficiency prototype (2026-12-16)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov5"


def load():
    return json.loads((OUT / "innov5_sufficiency_prototype.json").read_text(encoding="utf-8"))


def test_levels_and_uncertainty_correlations():
    d = load()
    assert d["n"] == 79
    lv = d["levels"]
    assert set(lv) >= {"M0", "M1", "M4", "M2"}
    # M4 bootstrap spread is strongly informative about absolute error
    assert lv["M4"]["spearman_abs_err_vs_bootstrap_std"] > 0.5
    # M0 bootstrap spread is weaker
    assert lv["M0"]["spearman_abs_err_vs_bootstrap_std"] < lv["M4"]["spearman_abs_err_vs_bootstrap_std"]


def test_risk_coverage_reduces_m4_mae():
    d = load()
    rc = d["levels"]["M4"]["risk_coverage_bootstrap_std"]
    mae_full = rc[0]["MAE_retained"]
    mae_40 = [r for r in rc if r["frac_retained"] == 0.4][0]["MAE_retained"]
    assert mae_40 < mae_full


def test_external_ad_distance_does_not_gate_errors():
    e = load()["external_nbs514_M0_domain_shift"]
    assert e["n"] == 73
    assert e["external_coverage_at_that_halfwidth"] >= 0.8
    # AD gating on the external set does NOT reduce MAE (honest negative result)
    assert e["spearman_abs_err_vs_AD_dist_external"] < 0.2
    assert e["MAE_kept"] >= e["MAE_rejected"]


def test_report_exists():
    assert (OUT / "INNOV5_PROTOTYPE_20261216.md").exists()
