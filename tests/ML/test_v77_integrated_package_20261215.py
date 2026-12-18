"""The integrated draft must preserve science and expose each pending review."""

import csv
import hashlib
import importlib.util
import json
from collections import Counter
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b779_multiscale_evaluation/final"
OLD = BASE / "evidence_package_20261215_v1/candidate_v1"
NEW = BASE / "evidence_package_20261215_integrated_v1/candidate_v1"


def read(name):
    return json.loads((NEW / name).read_bytes())


def test_machine_ledger_scope_matches_actual_accepted_population():
    claims = read("CLAIMS_FULL.json")
    assert claims["schema"] == "v77.claim_ledger/20261215-integrated-v1"
    assert "Reviewed45 accepted starts/39 independent gas minima/16 gas salts" in claims["scope"]
    assert "14-salt19-label" in claims["scope"]
    assert "44" not in claims["scope"]
    assert claims["scientific_closure"] is False


def test_formal_models_and_reviewed_claim_payloads_do_not_change():
    for name in ("MODEL_RESULTS_FULL.json", "DATA_PROVENANCE.csv"):
        assert (NEW / name).read_bytes() == (OLD / name).read_bytes()
    before = {r["id"]: r for r in json.loads((OLD / "CLAIMS_FULL.json").read_bytes())["claims"]}
    after = {r["id"]: r for r in read("CLAIMS_FULL.json")["claims"]}
    assert len(after) == 10
    for key in ("B770", "B772", "H1", "H2", "H3", "H5"):
        assert after[key] == before[key]
    assert after["B774"]["esp_pilot"]["formal_feature_admission"] is False
    assert after["H4"]["standard_family_supplement"]["descriptive_only"] is True


def test_ledger_preserves_all_failure_denominators_without_adding_experiments():
    with (NEW / "COMPUTATION_LEDGER.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert Counter(r["record_kind"] for r in rows) == {"historical_attempt": 53, "historical_observation": 87,
        "baseline_accepted_start": 15, "historical_summary_not_additive": 10,
        "esp_postprocess_attempt_not_new_DFT": 3, "descriptive_spectral_fit_not_independent_experiment": 192}
    post = [json.loads(r["payload_json"]) for r in rows if r["record_kind"] == "esp_postprocess_attempt_not_new_DFT"]
    assert [(r["job_id"], r["state"]) for r in post] == [("5122831", "FAILED"), ("5122882", "FAILED"), ("5122917", "COMPLETED")]
    assert all(r["new_independent_start"] is False and r["formal_feature_admission"] is False for r in post)
    fits = [json.loads(r["payload_json"]) for r in rows if r["record_kind"].startswith("descriptive_spectral")]
    assert len({r["curve_id"] for r in fits}) == 64
    assert sum(len(r["attempts"]) for r in fits) == 2240
    assert sum(not a["success"] for r in fits for a in r["attempts"]) == 4


def test_local_supplements_do_not_claim_independent_review_or_full_qa():
    verification = read("VERIFICATION.json")
    assert verification["goal_complete"] is verification["full_QA_pass"] is False
    checks = {r["requirement_id"]: r for r in verification["checks"]}
    for name in ("FOUR_NAMED_IONIC_DATASETS", "B774_PARQUET_FORMAT", "B774_ESP_PILOT", "B775_ALL_THREE_BASELINES", "B779_L0_L5_DISPOSITION"):
        assert checks[name]["status"] == "UNPROVEN"
        assert checks[name]["evidence_refs"]
    assert checks["FULL_REPOSITORY_QA"]["status"] == "FAIL"
    assert checks["INDEPENDENT_SCIENCE_MODEL_REVIEW"]["status"] == "UNPROVEN"


def test_eight_artifacts_bound_and_current_pointer_unchanged():
    manifest = read("SHA256_MANIFEST.json")
    assert manifest["current_entrypoint_updated"] is False
    assert len(list(NEW.iterdir())) == 8
    assert len(manifest["artifacts"]) == 7 and "SHA256_MANIFEST.json" not in manifest["artifacts"]
    for name, digest in manifest["artifacts"].items():
        assert hashlib.sha256((NEW/name).read_bytes()).hexdigest() == digest
    assert hashlib.sha256((BASE/"CURRENT_STAGE.json").read_bytes()).hexdigest() == "9df76e7e937e88c128180e22b3d5d5e91a95fb91dbbac2be2b156222000e2860"


def builder():
    spec = importlib.util.spec_from_file_location("integrated_builder", ROOT / "scripts/b779_multiscale_evaluation/build_integrated_draft_20261215.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_immutable_output_rejected_before_reading_unavailable_inputs(tmp_path):
    output = tmp_path / "existing"
    output.mkdir()
    with pytest.raises(FileExistsError):
        builder().build(output, tmp_path/"missing", tmp_path/"missing.json")


def test_absent_real_pilot_does_not_produce_partial_evidence_package(tmp_path):
    output = tmp_path / "not_created"
    with pytest.raises(FileNotFoundError) as error:
        builder().build(output, tmp_path/"missing", tmp_path/"missing.json")
    assert Path(error.value.filename) == tmp_path/"missing.json"
    assert not output.exists()
