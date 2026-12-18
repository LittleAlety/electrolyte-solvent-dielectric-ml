"""Refresh all original completion requirements without rewriting old evidence."""
import copy
import hashlib
import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
FINAL = ROOT / "outputs/b779_multiscale_evaluation/final"
OUT = FINAL / "completion_audit_20261217_v1"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    if OUT.exists():
        raise ValueError("Immutable audit exists")
    prior = FINAL / "completion_audit_20261215_v1/REQUIREMENT_AUDIT.json"
    audit = copy.deepcopy(json.loads(prior.read_bytes()))
    assert sha((ROOT / audit["authority"]["path"]).read_bytes()) == audit["authority"]["sha256"]
    replacements = {}
    archives = {}
    for item in audit["requirements"]:
        for ref in item.get("evidence", []):
            raw = (ROOT / ref["path"]).read_bytes()
            actual = sha(raw)
            if actual != ref["sha256"]:
                historical = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
                assert sha(historical) == ref["sha256"], ref["path"]
                archives[ref["path"]] = historical
                replacements[ref["path"]] = {"historical_raw_sha256": ref["sha256"],
                                            "current_raw_sha256": actual,
                                            "difference": "CRLF_TO_LF_ONLY; current reviewed source version retained"}
                ref["historical_raw_sha256"] = ref["sha256"]
                ref["sha256"] = actual
                ref["normalization_disposition"] = replacements[ref["path"]]["difference"]
    paths = ["evidence_package_20261215_integrated_v1/independent_review_delivery_20261217_v1.json",
             "evidence_package_20261217_v1/independent_review_delivery_20261217_v1.json",
             "consumer_migration_20261217_v1/independent_review_delivery_20261217_v1.json",
             "consumer_migration_20261217_v1/CORE_CONTRACTS_GREEN_20261217.json",
             "historical255_recovery_20261217_v1/RECOVERY.json", "automation_state_20261217_v1.json"]
    refs = [{"path": (FINAL / name).relative_to(ROOT).as_posix(), "sha256": sha((FINAL / name).read_bytes())}
            for name in paths]
    statuses = {
        "FIXED_REPAIR_EXECUTION": "PROVEN_INDEPENDENT_SCOPED",
        "CHEMISTRY_ELECTRONICS_FREQUENCY_HESSIAN_DEDUP": "PROVEN_INDEPENDENT_SCOPED",
        "FAILURE_DENOMINATORS_AND_RAW_HASHES": "PROVEN_INDEPENDENT_SCOPED",
        "LATEST_INDEPENDENT_REVIEW": "PROVEN_CURRENT_INTEGRATION_AND_CONSUMER_REVIEW",
        "HISTORICAL_255_RETENTION": "PROVEN_ORIGINAL_SOURCE_SEMANTICS_RECONSTRUCTED_IDENTITIES",
        "VERSIONED_CLAIM_LEDGER_AND_SIX_DELIVERABLES": "REVIEWED_STAGE_FINAL_COMPLETION_DISPOSITION_PENDING",
        "FOUR_NAMED_IONIC_DATASETS": "REGISTERED_INTEGRATED_REVIEWED_SCOPE",
        "B774_NAMED_PARQUET_AND_DESCRIPTOR_SCOPE": "VERIFIED_FORMAT_AND_CURRENT_L1_SCOPED",
        "B774_ESP_AND_MONOMER_FIELDS": "ESP_NEGATIVE_DISPOSITION_MONOMERS_SCOPED_NOT_TESTABLE",
        "B775_ALL_THREE_MODEL_BASELINES": "THREE_FAMILIES_DESCRIPTIVE_COMPARISON_REVIEWED",
        "B779_SIX_LAYER_INTEGRATION_SCOPE": "L0_L1_EVALUATED_OTHER_LAYER_SCOPED_DISPOSITIONS",
        "AUTOMATIONS_PAUSED": "PROVEN_LIVE_SAVED_TASK_STATE",
    }
    for item in audit["requirements"]:
        if item["id"] in statuses or item["id"].startswith("FINAL_FILE_"):
            item["historical_audit_status"] = item["status"]
            item["status"] = statuses.get(item["id"], "REVIEWED_CURRENT_STAGE_ARTIFACT")
            item["current_evidence_refs"] = refs
            item["remaining"] = "Final independent requirement-by-requirement adjudication and final completion status."
    audit.update(schema="v77.requirement_audit/20261217-v1", status="CURRENT_EVIDENCE_REFRESH_PENDING_FINAL_REVIEW",
                 goal_complete=False, independent_review_of_this_audit=False,
                 prior_audit={"path": prior.relative_to(ROOT).as_posix(), "sha256": sha(prior.read_bytes())},
                 current_evidence=refs, historical_raw_reference_versions=replacements,
                 consumer_issue="RESOLVED_BY_REVIEWED_CONSUMER_MIGRATION",
                 historical255_limit="Source semantics and reconstructed255 identities proven; original detailed nodeid log not recovered.",
                 engineering_contracts="Current239PASS12.15s; historical238PASS1FAIL retained; not the frozen CORE239 scientific experiment.",
                 remaining_explicit=["Independent final audit adjudication and scientifically accurate final package/entrypoint.",
                                     "Repository-wide QA FAIL remains separately disclosed; no release-ready claim."],
                 current_scientific_population={"accepted_starts": 45, "gas_minima": 39, "gas_salts": 16,
                                                "formal_salts": 14, "formal_rows": 19, "unique_starts": 42,
                                                "attempts": 53, "observations": 87},
                 current_L1={"independently_reviewed": True, "arms": 13, "nested_fits": 468, "contrasts": 84,
                             "scope": "Exploratory feature-block evidence; all unfavorable and underpowered results retained."})
    OUT.mkdir()
    for name, raw in archives.items():
        target = OUT / "historical_raw_reference_reconstructions" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(raw)
    (OUT / "REQUIREMENT_AUDIT.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({"original_requirements_retained": len(audit["requirements"]),
                      "historical_raw_reference_versions": len(replacements), "goal_complete": False}))


if __name__ == "__main__":
    main()
