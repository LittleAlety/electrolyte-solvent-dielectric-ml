"""Contract tests for the DESIGN-01 branch outputs (CRAFT overlap audit, independent
mixture test set, endpoint decomposition, design benchmark, acquisition study,
blind design cases)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "design01"


def load(name):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def test_craft_training_list_and_overlap():
    tr = json.loads((OUT / "craft_training_1393.json").read_text(encoding="utf-8"))
    assert len(tr) == 1393
    ex = json.loads((OUT / "craft_excluded_17.json").read_text(encoding="utf-8"))
    assert len(ex) == 17
    aud = load("training_overlap_audit.json")
    v = aud["overlap_by_dataset"]["dielectric_v04"]
    assert v["n"] == 247 and v["in_craft_training"] == 182
    b2 = aud["overlap_by_dataset"]["benchmark_v2"]
    assert b2["n"] == 188 and b2["in_craft_training"] == 155


def test_b_class_external_eval():
    d = load("craft_b_class_external.json")
    b2 = d["datasets"]["benchmark_v2"]
    assert b2["A_overlap"]["n_with_craft"] == 128
    assert b2["B_not_in_training"]["n_with_craft"] == 19
    assert b2["B_not_in_training"]["CRAFT"]["MAE"] > b2["A_overlap"]["CRAFT"]["MAE"]


def test_independent_testset():
    t = pd.read_csv(OUT / "independent_mixture_testset.csv")
    assert len(t) == 2788
    assert t.pair.nunique() == 83
    assert t.doi.nunique() == 22
    s = load("independent_mixture_testset.json")
    assert s["by_stratum"]["aprotic"] + s["by_stratum"]["protic"] + s["by_stratum"]["water"] == 2788


def test_endpoint_decomposition():
    d = load("endpoint_error_decomposition.json")
    m = d["models"]
    assert m["S0:mole_linear"]["group_MAE"] > 5
    assert m["S1:looyenga"]["group_MAE"] < 2.0
    assert m["S0:mole_linear"]["group_MAE"] > 3 * m["S1:mole_linear"]["group_MAE"]


def test_design_benchmark_and_acquisition():
    s = load("design_benchmark_summary.json")
    assert s["n_base_tasks"] == 1737
    b0 = s["by_budget_best"]["0"]
    assert b0["S1_looyenga"]["hit"] > 0.5
    b1 = s["by_budget_best"]["1"]
    assert b1["S2_RK1_mole"]["hit"] > 0.9
    a = load("experiment_acquisition_summary.json")
    assert a["b1:P1_equal"]["n"] > 1000
    assert a["b3:P1_equal"]["hit_rate"] > 0.99


def test_blind_design_cases():
    r = pd.read_csv(OUT / "blind_design_results.csv")
    assert len(r) > 50
    s1 = r[(r.endpoint_source == "S1") & (r.rule == "looyenga")]
    assert s1.hit.mean() > 0.8
    c = r[r.endpoint_source == "CRAFT"]
    assert len(c) > 0 and c.hit.mean() < s1.hit.mean()
    assert "craft_class_endpoints" in r.columns


def test_deliverables_exist():
    for f in ("DESIGN01_MASTER_PLAN.md", "TRAINING_OVERLAP_AUDIT.md", "INVERSE_DESIGN_BENCHMARK.csv",
              "ENDPOINT_ERROR_DECOMPOSITION.md", "BLIND_DESIGN_RESULTS.md",
              "EXPERIMENT_ACQUISITION_STUDY.md", "VALIDATED_DESIGN_CASES.md",
              "DESIGN01_COMPLETION_REPORT.md"):
        assert (ROOT / f).exists(), f
    assert (ROOT / "scripts/design01/inverse_design.py").exists()
