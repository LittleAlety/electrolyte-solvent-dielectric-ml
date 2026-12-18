"""Contract tests for DESIGN-01.1 fixes (overlap classification, task denominator,
density volume fraction, P3/P4 distinct policies, blind design common subset)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "design01"


def load(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def test_volume_fraction_from_density():
    t = pd.read_csv(OUT / "independent_mixture_testset.csv")
    assert "phi1" in t.columns and "phi_source" in t.columns
    assert (t.phi_source == "density").sum() == 2740
    assert (t.phi_source == "mole_fraction_fallback").sum() == 48
    # phi1 differs from x1 for at least some rows
    assert (t.phi1 - t.x1).abs().max() > 0.2
    # fallback rows have phi1 == x1
    fb = t[t.phi_source == "mole_fraction_fallback"]
    assert (fb.phi1 - fb.x1).abs().max() < 1e-9


def test_task_ids_unique_and_denominators():
    t = pd.read_csv(OUT / "inverse_design_tasks.csv")
    assert t.task_id.nunique() == 1737
    b0 = t[t.budget_measurements == 0]
    assert len(b0) == 1737 and b0.task_id.nunique() == 1737
    assert b0.task_id.duplicated().sum() == 0
    s = load("design_benchmark_summary.json")
    assert s["n_base_tasks"] == 1737
    # coverage reported explicitly
    assert "coverage" in s["by_budget_best"]["0"]["CRAFT_looyenga"]


def test_craft_class_annotation_in_blind_design():
    r = pd.read_csv(OUT / "blind_design_results.csv")
    assert "craft_class_endpoints" in r.columns
    assert (r.craft_class_endpoints == "A_overlap").all()
    s = load("blind_design_summary.json")
    assert s["common_all_three"]["looyenga"]["n_common_tasks"] == 306
    assert s["common_all_three"]["looyenga"]["S1_hit"] > 0.9
    assert s["common_all_three"]["looyenga"]["CRAFT_hit"] < 0.5


def test_acquisition_policies_distinct():
    a = load("experiment_acquisition_summary.json")
    assert a["b1:P1_equal"]["hit_rate"] > a["b1:P3_maxdisagree"]["hit_rate"]
    assert a["b1:P3_maxdisagree"]["hit_rate"] > a["b1:P4_designerr"]["hit_rate"]
    assert a["b3:P1_equal"]["hit_rate"] > a["b3:P3_maxdisagree"]["hit_rate"]
    # P3 and P4 are now different numbers
    assert a["b1:P3_maxdisagree"]["mean_abs_dev"] != a["b1:P4_designerr"]["mean_abs_dev"]


def test_endpoint_decomposition_recomputed():
    d = load("endpoint_error_decomposition.json")
    m = d["models"]
    assert m["S0:mole_linear"]["group_MAE"] > 5
    assert m["S1:vol_linear"]["group_MAE"] < 2.0
    assert m["S1:looyenga"]["group_MAE"] < 2.5
    assert d["S2_redlich_kister"]["k=1"]["group_MAE"] < 1.0
    assert d["S2_redlich_kister"]["k=3"]["group_MAE"] < 0.2
    assert d["phi_source"]["density"] == 2740


def test_correction_report_exists():
    assert (ROOT / "DESIGN01_1_CORRECTION_REPORT.md").exists()
