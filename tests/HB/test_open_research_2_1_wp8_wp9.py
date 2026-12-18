"""OPEN RESEARCH 2.1 WP8/WP9: predictions, mechanisms, open questions."""
from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
D8 = REPO / "outputs/physics_completion/open_research_2_1/wp8_20261217"
D9 = REPO / "outputs/physics_completion/open_research_2_1/wp9_20261217"


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _rows(path):
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_wp8_predictions_frozen_not_validated():
    rows = _rows(D8 / "wp8_prediction_register.csv")
    root = _rows(REPO / "INDEPENDENT_PREDICTION_REGISTER.csv")
    assert len(rows) == 9
    assert len(root) == 9
    assert {r["prediction_id"] for r in rows} == {r["prediction_id"] for r in root}
    assert all(r["status"] == "FROZEN_FOR_FUTURE_VALIDATION" for r in rows)
    for r in rows:
        assert r["physical_baseline"] and r["alternative"]
        assert r["threshold"] and r["failure_condition"]
    s = _json(D8 / "wp8_summary.json")
    assert s["status"] == "PROSPECTIVE_FROZEN_NOT_VALIDATED"
    assert "none has been validated" in s["statement"]
    rob = s["internal_cross_family_robustness"]
    assert rob["status"] == "INTERNAL_ROBUSTNESS_NOT_INDEPENDENT_VALIDATION"
    assert rob["all_charge_families_cation_and_li_above_neutral"] is True
    assert len(rob["charge_family_rows"]) == 7
    assert (D8 / "wp8_cross_family_robustness.csv").is_file()


def test_wp9_mechanisms_and_open_questions():
    mech = _rows(D9 / "competing_mechanisms_matrix.csv")
    root = _rows(REPO / "COMPETING_MECHANISMS_MATRIX.csv")
    assert len(mech) == 13
    assert len(root) == 13
    ids = {r["mechanism_id"] for r in mech}
    assert "M1_charge_state" in ids
    assert "M2_Li_specific" in ids
    assert "M11_method_sensitivity" in ids
    q = _rows(D9 / "wp9_open_questions.csv")
    assert len(q) == 10
    assert all(r["priority"] in {"P0", "P1", "P2"} for r in q)
    s = _json(D9 / "wp9_summary.json")
    assert s["status"] == "OPEN_EXPLORATION_ONGOING"
    assert len(s["new_hypotheses_proposed"]) == 5


def test_root_final_deliverables_exist():
    for name in ("PHYSICAL_THEORY_CANDIDATES.md",
                 "ELECTRONIC_STATE_VALIDITY_AUDIT.md",
                 "CONFORMATIONAL_DECOMPOSITION_REPORT.md",
                 "POWER_AND_COMPUTE_BUDGET.md",
                 "CROSS_REPO_HANDOFF_2_1.md",
                 "OPEN_QUESTIONS_AND_NEXT_RESEARCH.md",
                 "OPEN_RESEARCH_2_1_FINAL_REPORT.md",
                 "REPRODUCIBILITY_MANIFEST.json"):
        assert (REPO / name).is_file(), name
