"""Contract tests for the INNOVATION-3 mixture evaluation (2026-12-16)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innov3_mixture"


def load():
    return json.loads((OUT / "mixture_rules_evaluation.json").read_text(encoding="utf-8"))


def test_preregistration_and_report_exist():
    assert (ROOT / "docs" / "innov3_mixture" / "PREREGISTRATION_INNOV3_MIXTURE.md").exists()
    assert (OUT / "INNOV3_REPORT.md").exists()


def test_dev_lobo_confirms_power_mean_over_lichtenecker():
    r = load()
    assert r["data"]["n_points"] == 2278
    assert r["data"]["n_pairs"] == 36
    lobo = r["lobo"]["models"]
    assert lobo["looyenga"]["system_MAE"] < lobo["lichtenecker"]["system_MAE"]
    assert lobo["looyenga"]["delta_vs_lichtenecker"]["mean_delta"] < -0.1
    # paired bootstrap CI (over 36 systems) excludes zero
    ci = lobo["looyenga"]["delta_vs_lichtenecker"]["ci95"]
    assert ci[1] < 0.0, ci


def test_excess_models_do_not_beat_best_classical_in_dev():
    r = load()
    lobo = r["lobo"]["models"]
    best_c = r["lobo"]["best_classical"]
    excess = {k: v for k, v in lobo.items()
              if ":" in k}
    assert excess, "no fitted excess models recorded"
    assert all(v["system_MAE"] > lobo[best_c]["system_MAE"] for v in excess.values())


def test_frozen_external_has_five_pairs_and_failed_confirmation_for_looyenga():
    r = load()
    ext = r["external_frozen"]
    assert ext["n_pairs"] == 5
    assert ext["n_doi"] == 1
    assert ext["models"]["looyenga"]["system_MAE"] >= ext["models"]["lichtenecker"]["system_MAE"]
