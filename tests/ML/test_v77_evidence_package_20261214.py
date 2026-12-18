"""Cross-artifact regressions for review findings in the stage report."""
import csv
import json
import os
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b779_multiscale_evaluation/final/evidence_package_20261214_v1"
CANDIDATE = BASE / os.environ.get("V77_REPORT_CANDIDATE", "candidate_v2")


def test_h2_accounts_for_all_current_gas_salts_without_imputing_singleton_variance():
    claims = json.loads((CANDIDATE / "CLAIMS_FULL.json").read_bytes())["claims"]
    lookup = {row["id"]: row for row in claims}
    assert lookup["H2"]["sampled_minima_per_salt"] == lookup["B772"]["minima_per_salt"]
    assert lookup["H2"]["S_mu_population_sigma_over_mean"]["ZPTRYWVRCNOTAS-UHFFFAOYSA-M"] is None


def test_formal_provenance_has_reviewed_source_and_family_metadata():
    prepared = ROOT / "outputs/b773_corrected_transfer/common_cohort_20261214_attempts/prepared_v1/prepared.json"
    formal = json.loads(prepared.read_bytes())["rows"]
    with (CANDIDATE / "DATA_PROVENANCE.csv").open(encoding="utf8", newline="") as stream:
        rows = {row["measurement_id"]: row for row in csv.DictReader(stream)
                if row["record_kind"] == "static_input_measurement"}
    for row in formal:
        actual = rows[row["measurement_id"]]
        for key in ("source_cluster", "cation_family", "anion_family"):
            assert actual["reviewed_" + key] == row[key]
        assert actual["formal_eligible"] == "True"


def test_qa_and_certificates_reference_their_own_evidence():
    data = json.loads((CANDIDATE / "VERIFICATION.json").read_bytes())
    checks = {row["requirement_id"]: row for row in data["checks"]}
    for key, fragment in (("FULL_REPOSITORY_QA", "ruff_source_summary.json"),
                          ("SCOPED_CERTIFICATES", "NOT_TESTABLE_CERTIFICATES.json"),
                          ("PORTABILITY", "coordinator_validation.json")):
        refs = checks[key]["evidence_refs"]
        assert all(isinstance(ref, dict) and "sha256" in ref for ref in refs)
        assert any(fragment in ref["path"] for ref in refs)
    assert data["goal_complete"] is False
    assert data["full_QA_pass"] is False
