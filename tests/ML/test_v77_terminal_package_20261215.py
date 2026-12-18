"""The terminal draft preserves reviewed scientific results and honest review state."""

import csv
import json
from collections import Counter
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b779_multiscale_evaluation/final"
OLD = BASE / "evidence_package_20261214_v1/candidate_v2"
NEW = BASE / "evidence_package_20261215_v1/candidate_v1"


def load(name):
    return json.loads((NEW / name).read_bytes())


def test_terminal_draft_does_not_invent_new_models_labels_or_variance():
    for name in ("MODEL_RESULTS_FULL.json", "DATA_PROVENANCE.csv"):
        assert (NEW / name).read_bytes() == (OLD / name).read_bytes()
    before = json.loads((OLD / "CLAIMS_FULL.json").read_bytes())
    after = load("CLAIMS_FULL.json")
    assert after["scientific_closure"] is False
    assert after["package_status"] == "DRAFT_PENDING_INDEPENDENT_REVIEW"
    old = {x["id"]: x for x in before["claims"]}
    for claim in after["claims"]:
        if claim["id"] != "B772":
            assert claim == old[claim["id"]]


def test_attempts_and_observations_are_not_added_as_independent_calculations():
    with (NEW / "COMPUTATION_LEDGER.csv").open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert Counter(row["record_kind"] for row in rows) == {
        "historical_attempt": 53, "historical_observation": 87,
        "baseline_accepted_start": 15, "historical_summary_not_additive": 10,
    }
    attempts = [json.loads(row["payload_json"]) for row in rows
                if row["record_kind"] == "historical_attempt"]
    assert len({x["unique_run"] for x in attempts}) == 42
    assert sum(x["latest_result"]["scheduler_state"].startswith("CANCELLED")
               for x in attempts) == 11


def test_terminal_completion_does_not_imply_independent_review_or_full_qa():
    checks = {x["requirement_id"]: x for x in load("VERIFICATION.json")["checks"]}
    assert checks["HISTORICAL_EXPANSION"]["status"] == "UNPROVEN"
    assert "independent review pending" in checks["HISTORICAL_EXPANSION"]["observed"]
    assert checks["FULL_REPOSITORY_QA"]["status"] == "FAIL"
    assert load("VERIFICATION.json")["goal_complete"] is False
    assert load("VERIFICATION.json")["full_QA_pass"] is False
    claims = {x["id"]: x for x in load("CLAIMS_FULL.json")["claims"]}
    assert claims["B772"]["terminal_snapshot_review"] == "PENDING_INDEPENDENT_REVIEW"
    assert claims["B772"]["awaiting_terminal_starts"] == 0


def test_draft_keeps_scoped_certificates_and_exact_validation_evidence():
    checks = {x["requirement_id"]: x for x in load("VERIFICATION.json")["checks"]}
    assert checks["SCOPED_CERTIFICATES"]["evidence_refs"]
    assert any("model_validation_20261215_v1/pytest.log" in ref["path"]
               for ref in checks["MODEL_RELEVANT_TESTS"]["evidence_refs"])
    assert any("ci_ruff_summary.json" in ref["path"]
               for ref in checks["FULL_REPOSITORY_QA"]["evidence_refs"])
