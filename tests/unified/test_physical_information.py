"""UER083-UER094: physical information bundle invariants (frozen 1.1B values)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.paths import workspace  # noqa: E402


def _facts():
    ws = workspace()
    return json.loads((ws / "08_evidence/06_独立审计与历史复验/UER_v1/UER083_094_PHYSICAL_INFORMATION.json")
                      .read_text(encoding="utf-8"))


class TestPhysicalInformation:
    def test_panel_counts_match_prompt(self):
        f = _facts()["panels"]["eps"]
        assert f["P0_all_legal_neutral"] == 210
        assert f["P1_core17_complete_legal"] == 106
        assert f["P2_w21neutral_complete"] == 210
        assert f["P3_legalLi_complete"] == 148
        assert f["P4_legacy_A6_available"] == 87
        e = _facts()["panels"]["eta"]
        assert e["P1_core17_complete_legal"] == 114

    def test_dipole_beneficial_polarizability_not(self):
        v = {(x["block"], x["analysis"]): x for x in _facts()["block_increments_eps"]}
        assert v[("dipole", "add_block_to_B0")]["verdict"] == "beneficial_ci_excludes_0"
        assert v[("polarizability", "add_block_to_B0")]["verdict"] == "ci_crosses_0"

    def test_cost_gap_explicit(self):
        assert _facts()["cost_gap"]["historical_actual_cost_recorded"] is False

    def test_model_sensitivity_contains_non_improving(self):
        ms = {m["model"]: m["delta"] for m in _facts()["model_sensitivity"]}
        assert ms["Ridge"] < 0
        assert ms["KernelRidge_RBF"] > 0
        assert ms["ExtraTrees"] > 0

    def test_not_identified_list(self):
        ni = _facts()["prior_identification"]["what_is_not_identified"]
        assert any("independent" in x for x in ni)
        assert any("cost" in x for x in ni)
