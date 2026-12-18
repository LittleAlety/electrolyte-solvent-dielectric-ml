"""Contract tests for DESIGN-02 outputs (precision requirement, target acquisition,
viscosity scan, multi-property design, frozen candidates)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "design02"


def load(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def test_precision_requirement():
    d = load("design_precision_requirement.json")
    assert d["n_tasks"] == 1737
    curve = d["hit_rate_by_delta_rule_tier"]["lichtenecker|tier=1.0"]
    # hit rate decreases with delta
    assert curve["0.0"] > curve["1.0"] > curve["5.0"]
    # pooled requirement is unreachable at delta=0 (all strata mixed); per-stratum gives thresholds
    assert d["required_endpoint_delta_abs"]["looyenga|tier=1.0|target=0.8"] == "unreachable_at_delta0"
    st = d["required_endpoint_delta_by_stratum"]
    assert 0.5 < st["aprotic|looyenga|target=0.8"] < 1.5
    assert 0.3 < st["aprotic|lichtenecker|target=0.8"] < 1.0
    assert st["protic|looyenga|target=0.8"] == "unreachable_at_delta0"


def test_target_acquisition():
    d = load("design02b_acquisition_summary.json")
    assert d["b1:P1_equal"]["hit_rate"] > d["b1:P5_target"]["hit_rate"]
    assert d["b3:P1_equal"]["hit_rate"] > d["b3:P5_target"]["hit_rate"]


def test_viscosity_scan():
    d = load("binary_viscosity_scan.json")
    assert d["n_xml_files"] == 11923
    assert d["n_rows"] > 100000
    assert d["n_pairs"] > 1000
    v = pd.read_csv(OUT / "binary_viscosity_candidates.csv")
    assert len(v) == d["n_rows"]
    assert (v.viscosity_Pa_s > 0).all()


def test_multiproperty_design():
    d = load("multiproperty_design.json")
    assert d["n_systems"] == 7
    assert d["n_tasks"] == 21
    assert d["hit_eps"] > d["hit_eta"]   # viscosity is the harder constraint


def test_frozen_candidates():
    d = load("design02d_candidates.json")
    assert d["n_systems"] == 13
    assert d["n_candidates"] == 90
    c = pd.read_csv(OUT / "design02d_candidates.csv")
    assert len(c) == 90
    assert (c.eps_target.isin([3.0, 5.0, 8.0, 10.0])).all()
    assert c.x_rec_looyenga.between(0.10, 0.90).all()


def test_design02_docs_exist():
    for f in ("DESIGN02_MASTER_PLAN.md", "DESIGN02A_PRECISION_REQUIREMENT.md",
              "DESIGN02B_TARGET_ACQUISITION.md", "DESIGN02C_MULTIPROPERTY.md",
              "DESIGN02_COMPLETION_REPORT.md"):
        assert (ROOT / f).exists(), f
