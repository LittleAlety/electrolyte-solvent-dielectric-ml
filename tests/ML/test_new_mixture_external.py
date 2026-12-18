"""Contract tests for the corrected archive scan and new-mixture external evaluation."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
INN1 = ROOT / "outputs" / "innovation" / "innov1"
INN3 = ROOT / "outputs" / "innovation" / "innov3_new_mixtures"


def load(p):
    return json.loads(p.read_text(encoding="utf-8"))


def test_corrected_binary_scan_counts():
    s = load(INN1 / "termoml_binary_dielectric_scan.json")
    assert s["n_binary_pairs_total"] == 85
    assert s["n_doi_total"] == 25
    assert s["n_pairs_new_vs_dev"] == 49
    assert s["n_candidate_rows"] == 3737


def test_new_mixture_external_evaluation():
    r = load(INN3 / "new_mixture_eval.json")
    assert r["n_new_pairs_evaluated"] == 20
    assert r["n_groups_doi_pair_T"] == 23
    assert r["n_points"] == 294
    g = r["rules_group_MAE"]
    assert g["lichtenecker"] < g["looyenga"] < g["cm"]
    z = pd.read_csv(INN3 / "new_mixture_predictions.csv")
    z["water"] = (z.n1 == "water") | (z.n2 == "water")
    w = z[z.water]
    nw = z[~z.water]
    assert len(w) > 0 and len(nw) > 0
    # water-containing systems favour mole-linear; non-water favour Lichtenecker
    assert w.ae_mole_linear.mean() < w.ae_lichtenecker.mean()
    assert nw.ae_lichtenecker.mean() < nw.ae_mole_linear.mean()


def test_report_exists():
    assert (INN3 / "NEW_MIXTURE_EXTERNAL_20261216.md").exists()
