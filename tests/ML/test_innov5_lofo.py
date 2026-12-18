"""Contract tests for the INNOVATION-5 LOFO and family-gate results (round 11)."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs" / "innovation" / "innov5"


def load():
    return json.loads((OUT / "lofo_family_policy.json").read_text(encoding="utf-8"))


def test_lofo_is_worse_than_loocv():
    d = load()
    lo = d["lofo_overall"]
    assert lo["M0_MAE"] > lo["LOOCV_reference"]["M0"]
    assert lo["M4_MAE"] > lo["LOOCV_reference"]["M4"]
    assert lo["M4_MAE"] < lo["M0_MAE"]


def test_family_gate_reduces_mae_but_not_within_family_failure():
    d = load()
    g = d["external_nbs514_family_gate_M0"]
    assert g["n_accept"] == 54 and g["n_reject"] == 19
    assert g["MAE_accept"] < g["MAE_accept_all"]
    assert g["max_err_accept"] > 50  # HCN within a seen family still fails
    c = d["external_combat8_family_gate_M0"]
    assert c["n_accept"] == 2


def test_report_exists():
    assert (OUT / "INNOV5_LOFO_POLICY_20261216.md").exists()
