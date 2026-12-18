"""Deliverable presence checks for the REPO B innovation program (round 6)."""

from __future__ import annotations

from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def test_top_level_deliverables_exist():
    for f in ("NOVELTY_MAP.md", "RESEARCH_MASTER_PLAN.md", "HYPOTHESIS_REGISTER.md",
              "EXTERNAL_VALIDATION_REPORT.md", "PREDICTIVE_MODEL_CARD.md",
              "DATA_PROVENANCE_REPORT.md"):
        p = ROOT / f
        assert p.exists() and p.stat().st_size > 500, f


def test_publication_figures_exist():
    fig = ROOT / "PUBLICATION_FIGURES"
    expected = {"01_mixture_rules_lobo.png", "02_g_eff_distribution.png",
                "03_risk_coverage.png", "04_nbs514_external_scatter.png",
                "05_je9002515_curve.png"}
    have = {p.name for p in fig.glob("*.png")}
    assert expected <= have
    for name in expected:
        assert (fig / name).stat().st_size > 5000
