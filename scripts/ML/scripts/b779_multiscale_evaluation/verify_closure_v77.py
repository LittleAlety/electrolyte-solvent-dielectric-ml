"""Fail-closed v7.7 scientific closure gate; partial delivery is a separate field."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
CLOSURE = Path("outputs/b779_multiscale_evaluation/final/closure_20261206")


def evidence_paths(root):
    excluded = {root / CLOSURE / name for name in (
        "evidence_manifest.json", "readiness.json", "full_pytest.log", "collected_tests.log")}
    paths = {p for directory in (root / "outputs").glob("b7*") if directory.is_dir()
             and any(directory.name.startswith(f"b{n}_") for n in range(770, 780))
             for p in directory.rglob("*") if p.is_file() and "archive" not in p.parts
             and p not in excluded}
    for directory in (
        "outputs/b740_expansion/dft_expansion/package_opt",
        "scripts/b772_multiconformer_orca", "scripts/b773_corrected_transfer",
    ):
        paths.update(p for p in (root / directory).rglob("*")
                     if p.is_file() and "__pycache__" not in p.parts)
    paths.update(root / p for p in (
        ".gitattributes",
        "tests/test_repo_hygiene.py",
        "tests/test_repo_hygiene_attributes.py",
        "probes/export_week16_results.py",
        "probes/export_results_common.py",
        "src/electrolyte_ml/exporting.py",
        "tests/test_export_week16_results.py",
        "tests/test_export_week15_results.py",
        "tests/test_week15_reporting_accuracy.py",
        "tests/test_repo_hygiene_encoding.py",
        "tests/test_b772_followup_collector.py",
        "tests/test_b772_followup_saddle.py",
        "scripts/b770_geometry_remediation/collect_frequency.py",
        "scripts/b770_geometry_remediation/stage_saddle_remediation.py",
        "probes/al_round4_backfill_list_v0.csv",
        "probes/artifacts/al_round4_local_coverage_gaps.csv",
        "probes/al_round4_new_compound_backfill_summary.json",
        "reports/sources/al_round4_new_compound_backfill.md",
        "reports/sources/al_round4_pending_oa_triage.md",
        "probes/al_round4_new_compound_backfill.py",
        "probes/al_round3_oa_triage.csv",
        "data/processed/openalex_oa_candidates.csv",
        "data/dielectric_v03.csv",
        "data/processed/dielectric_observations_v11plus.csv",
        "scripts/b08/build_final_package.py",
        "tests/test_b08_manifest_snapshots.py",
        "tests/test_b08_final_package.py",
        "tests/test_al_round4_new_compound_backfill.py",
        "outputs/final/B_FINAL_HASH_MANIFEST.json",
        "outputs/final/evidence_snapshots/444dd20e8f1503685a746da739a4136adea5007d956897b2abb0e4ca7f491121/branch_inventory.csv",
        "data/ionic_database/normalized/measurements.csv",
        "outputs/b751_transfer/orca_acceptance_ledger.csv",
        "outputs/b761_ionic_representation/identity_audit.csv",
        "outputs/b761_ionic_representation/m2_three_salt_pilot/conformer_descriptors.csv",
        "outputs/b761_ionic_representation/manifest.json",
        "scripts/b761_ionic_representation/audit_pair_geometries.py",
        "scripts/b761_ionic_representation/summarize_m2_pilot.py",
        "scripts/b761_ionic_representation/validate_pair_remediation.py",
        "scripts/b740_expansion/validate_new_orca_results.py",
        "scripts/b762_ionic_transfer/evaluate.py",
        "docs/plan_b_v7/V77_GOAL_STATUS.json",
        "scripts/b779_multiscale_evaluation/verify_v77.py",
        "scripts/b779_multiscale_evaluation/verify_closure_v77.py",
        "scripts/b779_multiscale_evaluation/repair_index_modes.py",
        "tests/test_v77_index_modes.py",
        "scripts/b773_corrected_transfer/extend_admitted_cohort.py",
        "tests/test_b773_cohort_extension.py",
        "tests/test_b773_four_salt_cohort.py",
        "tests/test_b773_a5_geometry.py",
        "tests/test_b772_torsion_diversity.py",
        "outputs/b772_multiconformer_orca/followup_20261207_recovery_0304/archive/audit_bf4.py",
        "outputs/b772_multiconformer_orca/lbhl_saddle_20261206_recovery_1843/archive/audit_identity.py",
        "tests/test_v77_closure.py", "tests/test_b772_live_recovery.py",
        "tests/test_b773_preparation.py", "tests/test_b773_feature_assembly.py",
        "tests/test_b773_grouped_validation.py", "tests/test_b770_frequency.py",
        "tests/test_b761_pair_remediation.py", "tests/test_b770_remediation/test_v77_contracts.py",
    ))
    return sorted(paths)


def build_manifest(root=ROOT):
    return {"schema": "v77.closure_evidence/v1", "hash_mode": "raw_bytes_sha256",
            "exclusions": "archive history, self manifest/readiness, mutable full_pytest.log and collected_tests.log",
            "files": [{"path": p.relative_to(root).as_posix(),
                       "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                       "bytes": p.stat().st_size} for p in evidence_paths(root)]}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.is_file() else {}


def verify_evidence(root, records):
    checks = []
    for record in records:
        path = (root / record["path"]).resolve()
        contained = path.is_relative_to(root.resolve())
        ok = contained and path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
        checks.append({"path": record["path"], "pass": bool(ok)})
    return checks


def evaluate(root=ROOT):
    manifest = read_json(root / CLOSURE / "evidence_manifest.json")
    checks = verify_evidence(root, manifest.get("files", []))
    required = {
        "docs/plan_b_v7/V77_GOAL_STATUS.json",
        "outputs/b773_corrected_transfer/admitted_minima_20261206/admission.json",
        "outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json",
        "outputs/b773_corrected_transfer/a5_geometry_20261207/geometry.json",
        "outputs/b773_corrected_transfer/a5_definition_20261207/protocol.json",
        "outputs/b772_multiconformer_orca/live_acceptance_20261206/acceptance.json",
        "outputs/b773_corrected_transfer/A0_A6_PREREGISTRATION.md",
    }
    recorded = {r["path"] for r in manifest.get("files", [])}
    expected = {p.relative_to(root).as_posix() for p in evidence_paths(root)}
    evidence_ok = (bool(checks) and required.issubset(recorded) and recorded == expected
                   and len(recorded) == len(checks) and all(c["pass"] for c in checks))
    admission = read_json(root / "outputs/b773_corrected_transfer/admitted_minima_20261207_four_salts/admission.json")
    # A reported NOT_TESTABLE is deliverable evidence, never an H1 waiver.
    formal = read_json(root / "outputs/b773_corrected_transfer/formal_common_cohort/acceptance.json")
    h1 = (formal.get("status") == "ACCEPTED" and formal.get("common_cohort_verified") is True
          and set(formal.get("evaluated_arms", [])) == {f"A{i}" for i in range(7)}
          and formal.get("preregistered_protocol_verified") is True
          and formal.get("source_and_family_robustness_verified") is True
          and formal.get("failure_denominator_preserved") is True
          and admission.get("formal_evaluation") == "COMPLETED")
    qa = read_json(root / CLOSURE / "validation_certificate.json")
    qa_ok = (qa.get("full_suite") == "PASS" and qa.get("ruff") == "PASS"
             and qa.get("review") == "NO_CRITICAL_OR_IMPORTANT_FINDINGS")
    if h1:
        evidence_ok = evidence_ok and "outputs/b773_corrected_transfer/formal_common_cohort/acceptance.json" in recorded
    if qa_ok:
        evidence_ok = evidence_ok and (CLOSURE / "validation_certificate.json").as_posix() in recorded
    gates = [
        {"id": "EVIDENCE_HASHES", "pass": evidence_ok},
        {"id": "H1_COMMON_COHORT", "pass": bool(h1),
         "detail": admission.get("formal_evaluation", "MISSING_ADMISSION")},
        {"id": "FULL_VALIDATION_AND_INDEPENDENT_REVIEW", "pass": qa_ok},
    ]
    closed = all(g["pass"] for g in gates)
    partial = evidence_ok and (root / CLOSURE / "CLOSURE_MATRIX.md").is_file()
    return {"schema": "v77.closure_readiness/v1", "status": "CLOSED" if closed else "IN_PROGRESS",
            "package_status": "READY_FOR_REVIEW" if partial else "EVIDENCE_INCOMPLETE",
            "partial_readiness": partial, "scientific_closure": closed, "all_pass": closed,
            "mandatory_gates": gates, "evidence_checks": checks,
            "accepted_salts": admission.get("salt_count", 0),
            "scope": "P2 non-identifiability certificates do not waive H1 or validation gates."}


def main():
    # Refresh is explicit: ordinary verification never silently trusts changed bytes.
    if "--refresh-manifest" in sys.argv[1:]:
        (ROOT / CLOSURE / "evidence_manifest.json").write_text(
            json.dumps(build_manifest(), indent=2) + "\n", encoding="utf8")
    result = evaluate()
    (ROOT / CLOSURE / "readiness.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(json.dumps({k: result[k] for k in ("status", "package_status", "scientific_closure", "all_pass")}))
    return 0 if result["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
