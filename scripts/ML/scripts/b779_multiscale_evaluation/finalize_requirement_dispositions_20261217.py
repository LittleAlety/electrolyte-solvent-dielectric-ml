"""Separate historical audit observations from current, directly bound evidence."""
import copy
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
FINAL = ROOT / "outputs/b779_multiscale_evaluation/final"
OLD = FINAL / "completion_audit_20261217_v1/REQUIREMENT_AUDIT.json"
OUT = FINAL / "completion_audit_20261217_v2"


def ref(relative):
    path = ROOT / relative
    return {"path": relative, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def main():
    if OUT.exists():
        raise ValueError("Immutable disposition audit exists")
    data = copy.deepcopy(json.loads(OLD.read_bytes()))
    final = "outputs/b779_multiscale_evaluation/final/"
    review = final + "evidence_package_20261217_v1/independent_review_delivery_20261217_v1.json"
    terminal = final + "evidence_package_20261215_integrated_v1/independent_review_delivery_20261217_v1.json"
    consumer = final + "consumer_migration_20261217_v1/independent_review_delivery_20261217_v1.json"
    gas = "outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261215_v1/candidate_v1/acceptance.json"
    layers = "outputs/b779_multiscale_evaluation/layer_coverage_20261215_v1/candidate_v2/"
    current = {
        "FIXED_REPAIR_EXECUTION": ("42 unique starts,53 attempts,87 observations; no awaiting terminal starts. Independent latest87 snapshot review accepted; population45/39/16, formal14/19 unchanged.", [gas, terminal]),
        "CHEMISTRY_ELECTRONICS_FREQUENCY_HESSIAN_DEDUP": ("Independent exact terminal replay retains all gates;30 local-pass/7excluded/5withheld. Missing Hessian remains an exclusion, not an invented chemistry failure.", [gas, terminal]),
        "FAILURE_DENOMINATORS_AND_RAW_HASHES": ("42/53/87 and11 cancellations retained. Current1996 source pins independently verified; all attempt and observation categories remain explicit.", [gas, review]),
        "LATEST_INDEPENDENT_REVIEW": ("Latest gas acceptance, real ESP disposition, current L1 results, integration and consumer migration have separate bounded independent reviews; none alone confers completion.", [terminal, review, consumer]),
        "HISTORICAL_255_RETENTION": ("Original15module source semantics and reconstructed255 identities independently verified at closure commitdaa9a312;6 added cases separate. Original detailed nodeid log not recovered; no new255 execution claimed.", [consumer, final + "historical255_recovery_20261217_v1/RECOVERY.json"]),
        "FOUR_NAMED_IONIC_DATASETS": ("Four explicit source-backed views registered:48static,1152spectral,78liquid-property,93dynamics records. Views and derived parameters are not additive independent experiments; unknown conditions and target-derived dynamics stay explicit.", ["outputs/b771_independent_data/dataset_views_20261215_v1/candidate_v3/DATASET_REGISTRY.json", review]),
        "B774_NAMED_PARQUET_AND_DESCRIPTOR_SCOPE": ("Named Parquet22rows38columns reproduces historical CSV types/nulls/order. Current14salt low-dimensional L1 and fixed13-column sensitivity plus10 controls evaluated separately; historical Parquet is not new formal admission.", ["outputs/b774_ionic_descriptors/parquet_export_20261215_v1/EXPORT_PROOF.json", "outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.parquet", "outputs/b779_multiscale_evaluation/l1_current_20261216_v1/result_review_20261217_v1.json"]),
        "B774_ESP_AND_MONOMER_FIELDS": ("Real23file ESP pilot has3.90431388% mean grid difference against2% threshold:NOT_CONVERGED_FIXED_GRIDS, formal admissionfalse. Valid reviewed negative disposition. Matched monomer terms remain separately scoped NOT_TESTABLE.", ["outputs/b774_ionic_descriptors/esp_surface_20261215_v1/analysis_20261216_v1/VALIDATION.json", terminal, final + "closure_20261214_partial/candidate_v1/NOT_TESTABLE_CERTIFICATES.json"]),
        "B775_ALL_THREE_MODEL_BASELINES": ("Debye/Cole-Cole/Cole-Davidson:64curves1152points,192 descriptive fits,2240 solver starts with4 unsuccessful retained. Whole-curve real-part reconstruction only; not generalization, static endpoint labels or full published CDi replication.", ["outputs/b775_dielectric_spectra/standard_family_baselines_20261215_v1/SUMMARY.json", review]),
        "B779_SIX_LAYER_INTEGRATION_SCOPE": ("Current14salt L0/L1 compared under frozen grouped protocol;13arms468fits84contrasts reviewed. A0-A6 covers separate electronic/conformer/geometry roles. L3 missing matched monomers, L4 only2salt overlap/outertrain1<2, L5registered0 have scoped dispositions; no six-layer causal identification claimed.", [layers + "LAYER_COVERAGE.json", layers + "SIX_LAYER_CERTIFICATE.json", "outputs/b779_multiscale_evaluation/l1_current_20261216_v1/result_review_20261217_v1.json", review]),
        "AUTOMATIONS_PAUSED": ("Live saved task lookup confirms is_enabledfalse/schedule_statuspaused; no automation mutation performed. Old task run output is not current HPC evidence.", [final + "automation_state_20261217_v1.json"]),
        "RELEVANT_MODEL_TESTS": ("Reviewed scoped model tests retained; post-migration core engineering239PASS12.15s, reader/semantics32PASS, L1implementation39PASS and integration6PASS. These scopes are not full repository pytest and engineering239 is distinct from CORE239 model training.", [final + "consumer_migration_20261217_v1/CORE_CONTRACTS_GREEN_20261217.json", consumer, review]),
        "CI_ENGINEERING_STATUS": ("Current exact CI Ruff directory execution FAIL:1722diagnostics414files. All10new scientific/consumer/audit modules and tests have zero Ruff findings. Full repository pytest unproved; no fullQA or release-ready claim.", [final + "completion_audit_20261217_v1/current_ci_ruff_execution.json", final + "completion_audit_20261217_v1/current_ci_ruff.json"]),
    }
    for item in data["requirements"]:
        item["historical_observed"] = item.pop("observed", "")
        item["historical_remaining"] = item.pop("remaining", "")
        if item["id"] in current:
            observed, paths = current[item["id"]]
            item["current_observed"] = observed
            item["current_evidence_refs"] = [ref(path) for path in paths]
        elif item["id"].startswith("FINAL_FILE_"):
            name = item["id"][len("FINAL_FILE_"):]
            item["current_observed"] = "Exact current-stage artifact independently reviewed; final completion status/publication remains to be adjudicated."
            item["current_evidence_refs"] = [ref(final + "evidence_package_20261217_v1/candidate_v1/" + name), ref(review)]
        elif item["id"] == "VERSIONED_CLAIM_LEDGER_AND_SIX_DELIVERABLES":
            item["current_observed"] = "All8 current stage artifacts reviewed and byte-exact rebuilt. Final scientific completion disposition and final authoritative entrypoint remain pending."
            item["current_evidence_refs"] = [ref(review)]
        else:
            item["current_observed"] = "Unchanged within the explicitly bound original evidence scope: " + item["historical_observed"]
            item["current_evidence_refs"] = item["evidence"]
        item["remaining"] = "Final independent audit and final status/entrypoint." if "FINAL_FILE_" in item["id"] or item["id"] == "VERSIONED_CLAIM_LEDGER_AND_SIX_DELIVERABLES" else ""
    data["status_counts"] = dict(Counter(item["status"] for item in data["requirements"]))
    assert sum(data["status_counts"].values()) == len(data["requirements"]) == 36
    for item in data["requirements"]:
        for evidence in item["current_evidence_refs"]:
            assert ref(evidence["path"])["sha256"] == evidence["sha256"]
    data.update(schema="v77.requirement_audit/20261217-v2", status="CURRENT_DISPOSITIONS_PENDING_INDEPENDENT_FINAL_ADJUDICATION",
                prior_refresh=ref(OLD.relative_to(ROOT).as_posix()), goal_complete=False,
                independent_review_of_this_audit=False,
                current_CI={"status": "FAIL", "diagnostics": 1722, "files": 414, "full_repository_pytest": "UNPROVEN"})
    OUT.mkdir()
    (OUT / "REQUIREMENT_AUDIT.json").write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({"requirements": 36, "status_count_total": sum(data["status_counts"].values()), "historical_text_labelled": True}))


if __name__ == "__main__":
    main()
