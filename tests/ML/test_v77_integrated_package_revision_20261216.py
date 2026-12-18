"""Cross-artifact current denominators and independently scoped ESP provenance."""
import csv
import hashlib
import importlib.util
import json
import re
from collections import Counter
from pathlib import Path

import pytest

ROOT=__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE=ROOT/"outputs/b779_multiscale_evaluation/final/evidence_package_20261215_integrated_v1"
OLD=BASE/"candidate_v1"
ESP=ROOT/"outputs/b774_ionic_descriptors/esp_surface_20261215_v1"
ADMISSION=ROOT/"outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261215_v1/candidate_v1/acceptance.json"
SPEC=importlib.util.spec_from_file_location("integrated_revision",ROOT/"scripts/b779_multiscale_evaluation/build_integrated_draft_20261216.py")
builder=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(builder)


def load(path):return json.loads(Path(path).read_bytes())


def rows(path):
    with Path(path).open(encoding="utf8",newline="") as stream:return list(csv.DictReader(stream))


def failure(package):
    return next(r for r in load(package/"VERIFICATION.json")["checks"] if r["requirement_id"]=="FAILURE_DENOMINATORS")


@pytest.fixture(scope="module")
def verified(tmp_path_factory):
    output=tmp_path_factory.mktemp("integrated-revision")/"candidate"
    builder.build(output,ESP/"recovery_20261215_0305",ESP/"analysis_20261216_v1/VALIDATION.json")
    return output


def test_regression_original_v1_has_three_reproduced_inconsistencies():
    old=failure(OLD)
    admission=load(ADMISSION)
    assert admission["observation_denominator"]==sum(r["record_kind"]=="historical_observation" for r in rows(OLD/"COMPUTATION_LEDGER.csv"))==87
    assert int(re.search(r"(\d+)observations",old["observed"])[1])==80
    assert old["status"]=="PASS"
    assert all("20261214_refresh" in r["path"] for r in old["evidence_refs"])


def test_current_denominators_match_ledger_and_admission(verified):
    check=failure(verified);admission=load(ADMISSION);ledger=rows(verified/"COMPUTATION_LEDGER.csv")
    counts=Counter(r["record_kind"] for r in ledger)
    assert (counts["historical_attempt"],counts["historical_observation"])==(53,87)
    assert check["current_denominators"]=={"unique_starts":42,"attempts":53,"observations":87,"original_cancellations_retained":11}
    assert int(re.search(r"(\d+)observations",check["observed"])[1])==admission["observation_denominator"]==87
    assert len({r["unique_run"] for r in ledger if r["record_kind"]=="historical_attempt"})==42


def test_current_evidence_binds_latest_admission_and_coordinator(verified):
    check=failure(verified)
    paths={r["path"].replace("\\","/") for r in check["evidence_refs"]}
    assert ADMISSION.relative_to(ROOT).as_posix() in paths
    assert (ADMISSION.parent.parent/"coordinator_validation.json").relative_to(ROOT).as_posix() in paths
    assert all("20261214_refresh" not in p for p in paths)
    for ref in check["evidence_refs"]:assert builder.sha(ROOT/ref["path"])==ref["sha256"]


def test_pending_latest_terminal_review_cannot_inherit_previous_pass(verified):
    check=failure(verified)
    assert check["status"]=="UNPROVEN"
    assert check["independent_review_state"]=="LATEST87_SNAPSHOT_NOT_INDEPENDENTLY_REVIEWED_IN_THIS_PACKAGE"
    history=check["historical_reviewed_baseline"]
    assert history["snapshot_date"]=="2026-12-14" and history["check"]==failure(OLD)
    assert "Historical80" in history["role"]
    verification=load(verified/"VERIFICATION.json")
    assert verification["goal_complete"] is False and verification["full_QA_pass"] is False
    assert verification["package_status"]=="DRAFT_PENDING_INDEPENDENT_REVIEW"


def test_model_provenance_and_unaffected_computation_rows_unchanged(verified):
    for name in ("DATA_PROVENANCE.csv","MODEL_RESULTS_FULL.json"):
        assert (verified/name).read_bytes()==(OLD/name).read_bytes()
    previous=rows(OLD/"COMPUTATION_LEDGER.csv");current=rows(verified/"COMPUTATION_LEDGER.csv")
    assert len(previous)==len(current)==360
    keep=lambda r:r["record_kind"]!="esp_postprocess_attempt_not_new_DFT"
    assert list(filter(keep,previous))==list(filter(keep,current))
    assert Counter(r["record_kind"] for r in current)==Counter(r["record_kind"] for r in previous)
    assert "45/39/16" in (verified/"COMPLETION_REPORT.md").read_text()
    assert "14salts19labels" in (verified/"COMPLETION_REPORT.md").read_text()
    assert "2240" in (verified/"COMPLETION_REPORT.md").read_text()


def test_each_esp_attempt_has_its_own_native_terminal_evidence(verified):
    ledger=[r for r in rows(verified/"COMPUTATION_LEDGER.csv") if r["record_kind"]=="esp_postprocess_attempt_not_new_DFT"]
    expected={"5122831":("FAILED","1:0"),"5122882":("FAILED","64:0"),"5122917":("COMPLETED","0:0")}
    assert len(ledger)==3
    for row in ledger:
        payload=json.loads(row["payload_json"]);job=payload["job_id"]
        assert (payload["state"],payload["exit_code"])==expected[job]
        assert payload["formal_feature_admission"] is False and payload["new_independent_start"] is False
        assert not row["evidence_path"].endswith("VALIDATION.json")
        assert builder.sha(ROOT/row["evidence_path"])==row["evidence_sha256"]
        assert len(payload["evidence_refs"])>=3
        for ref in payload["evidence_refs"]:assert builder.sha(ROOT/ref["path"])==ref["sha256"]


def test_new_manifest_binds_four_transport_provenance_classes_and_generator(verified):
    manifest=load(verified/"SHA256_MANIFEST.json")
    sources={Path(r["path"]).resolve():r["sha256"] for r in manifest["sources"]}
    receipt=load(ESP/"recovery_20261215_0305/RECOVERY_MANIFEST.json")
    paths=[ESP/"recovery_20261215_0305"/name for name in ("TRANSFER_PLAN.json","remote_hashes_before.log","remote_hashes_after.log")]
    paths += [ROOT/receipt["scheduler_query"],ROOT/"scripts/b774_ionic_descriptors/validate_esp_pilot_20261216.py",ROOT/"scripts/b779_multiscale_evaluation/build_integrated_draft_20261216.py"]
    assert all(p.resolve() in sources and builder.sha(p)==sources[p.resolve()] for p in paths)
    assert all(builder.sha(path)==digest for path,digest in sources.items())
    for name,digest in manifest["artifacts"].items():assert builder.sha(verified/name)==digest


def test_old_1964_source_bindings_and_all_v1_files_preserved():
    before=load(BASE/"revision_20261216_v1/PRESERVATION_BEFORE.json")
    manifest=load(OLD/"SHA256_MANIFEST.json")
    assert len(manifest["sources"])==1964
    assert all(builder.sha(r["path"])==r["sha256"] for r in manifest["sources"])
    assert all(builder.sha(ROOT/name)==digest for name,digest in before["v1_artifacts"].items())
    assert hashlib.sha256(json.dumps(manifest["sources"],sort_keys=True).encode()).hexdigest()==before["v1_source_registry_sha256"]
    assert builder.sha(ROOT/"scripts/b779_multiscale_evaluation/build_integrated_draft_20261215.py")==before["old_builder_sha256"]
    assert builder.sha(ROOT/"outputs/b779_multiscale_evaluation/final/CURRENT_STAGE.json")==before["current_stage_sha256"]


def test_existing_output_cannot_be_overwritten(tmp_path):
    with pytest.raises(FileExistsError):builder.build(tmp_path,ESP/"recovery_20261215_0305",ESP/"analysis_20261216_v1/VALIDATION.json")
