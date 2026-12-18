"""Read the frozen December 14 stage entrypoint without modifying evidence."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path, PureWindowsPath

BASE = "outputs/b779_multiscale_evaluation/final"
CANDIDATE = f"{BASE}/evidence_package_20261214_v1/candidate_v2"
REVIEW = f"{BASE}/evidence_package_20261214_v1/independent_review.json"
REVIEW_SHA256 = "0cb6c7f80c9bf5502449269b3b2236c96a03f58ca39f34746bd8d38ac947a60c"
NAMES = {
    "COMPLETION_REPORT.md", "CLAIM_LEDGER.md", "COMPUTATION_LEDGER.csv",
    "DATA_PROVENANCE.csv", "SHA256_MANIFEST.json", "VERIFICATION.json",
    "CLAIMS_FULL.json", "MODEL_RESULTS_FULL.json",
}
FIELDS = {
    "schema", "status", "goal_complete", "full_QA_pass", "candidate",
    "package_review", "artifacts", "legacy_contract_status",
}


def _pairs(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def load_json(path):
    return json.loads(path.read_bytes(), object_pairs_hook=_pairs)


def _path(root, relative):
    if (not isinstance(relative, str) or not relative or "\\" in relative
            or PureWindowsPath(relative).drive or relative.startswith("/")
            or any(part in {"", ".", ".."} for part in relative.split("/"))):
        raise ValueError("reference must be a canonical repository relative path")
    root = root.resolve()
    path = root / relative
    if not path.resolve().is_relative_to(root):
        raise ValueError("reference escapes repository")
    for ancestor in [path, *path.parents]:
        if ancestor == root:
            break
        if ancestor.is_symlink() or ancestor.is_junction():
            raise ValueError("repository reference contains a reparse point")
    return path


def _hashed(root, ref):
    if not isinstance(ref, dict) or set(ref) != {"path", "sha256"}:
        raise ValueError("hash reference requires path and sha256")
    path = _path(root, ref["path"])
    if hashlib.sha256(path.read_bytes()).hexdigest() != ref["sha256"]:
        raise ValueError(f"hash mismatch: {ref['path']}")
    return path


def validate(root, data):
    """Verify entrypoint integrity; source-chain revalidation is not implied."""
    if not isinstance(data, dict) or set(data) != FIELDS:
        raise ValueError("unexpected entrypoint fields")
    if data["schema"] != "v77.current_stage/20261214-v1":
        raise ValueError("unexpected schema")
    if (data["status"] != "IN_PROGRESS" or data["goal_complete"] is not False
            or data["full_QA_pass"] is not False):
        raise ValueError("entrypoint must retain IN_PROGRESS without completion")
    if data["legacy_contract_status"] != "OPEN_FAILURE_PRESERVED":
        raise ValueError("legacy failure must remain explicit")
    _path(root, data["candidate"])
    review_path = _hashed(root, data["package_review"])
    if data["candidate"] != CANDIDATE or data["package_review"] != {
        "path": REVIEW, "sha256": REVIEW_SHA256,
    }:
        raise ValueError("candidate or review differs from independent trust anchor")
    review = load_json(review_path)
    if (review["verdict"] != "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            or review["package_status"] != "LOCAL_STAGE_EVIDENCE_PACKAGE_REVIEWED"
            or review["canonical_candidate"] != "candidate_v2"
            or any(review[key] is not False for key in (
                "scientific_closure", "goal_complete", "full_QA_pass"))):
        raise ValueError("review does not establish reviewed partial stage")
    if not isinstance(data["artifacts"], dict) or set(data["artifacts"]) != NAMES:
        raise ValueError("exactly eight reviewed artifacts are required")
    if set(review["package_hashes"]) != NAMES:
        raise ValueError("review artifact set differs")
    for name, ref in data["artifacts"].items():
        _hashed(root, ref)
        if ref != {"path": f"{CANDIDATE}/{name}",
                   "sha256": review["package_hashes"][name]}:
            raise ValueError("artifact path/hash differs from independent review")
    manifest = load_json(_path(root, f"{CANDIDATE}/SHA256_MANIFEST.json"))
    expected = {name: review["package_hashes"][name]
                for name in NAMES - {"SHA256_MANIFEST.json"}}
    if manifest["artifacts"] != expected:
        raise ValueError("manifest artifact hashes differ from review")
    historical = manifest["historical_package_hashes"]
    if set(historical) != NAMES - {"CLAIMS_FULL.json", "MODEL_RESULTS_FULL.json"}:
        raise ValueError("historical six-file set differs")
    for name, digest in historical.items():
        _hashed(root, {"path": f"{BASE}/{name}", "sha256": digest})
    for path, digest in review["code_hashes"].items():
        _hashed(root, {"path": path, "sha256": digest})
    return {
        "status": "REVIEWED_STAGE_ENTRYPOINT_INTEGRITY_VERIFIED",
        "candidate": CANDIDATE, "artifacts_verified": 8,
        "historical_files_verified": 6, "source_pins_rehashed": 0,
        "scope": "Artifact, review, generator and historical ledger integrity only; "
                 "not a new scientific audit or full source-chain revalidation",
        "goal_complete": False, "full_QA_pass": False,
        "legacy_contract_status": data["legacy_contract_status"],
    }


if __name__ == "__main__":
    repo = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
    pointer = _path(repo, f"{BASE}/CURRENT_STAGE.json")
    print(json.dumps(validate(repo, load_json(pointer)),
                     ensure_ascii=False, indent=2))
