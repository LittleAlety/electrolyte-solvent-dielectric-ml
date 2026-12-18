"""Read only the independently reviewed December17 integration and its limits."""
import csv
import hashlib
import importlib.util
import json
import statistics
from pathlib import Path, PureWindowsPath

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = "outputs/b779_multiscale_evaluation/final"
CANDIDATE = f"{BASE}/evidence_package_20261217_v1/candidate_v1"
REVIEW = f"{BASE}/evidence_package_20261217_v1/independent_review_delivery_20261217_v1.json"
REVIEW_SHA = "bfe89824eab281f4aa74cb7d92e56a4dca7c826f553981a94195116a4b796f8f"
ENTRY = f"{BASE}/CURRENT_REVIEWED_STAGE_20261217_v1.json"
NAMES = {"CLAIMS_FULL.json", "CLAIM_LEDGER.md", "COMPLETION_REPORT.md", "COMPUTATION_LEDGER.csv",
         "DATA_PROVENANCE.csv", "MODEL_RESULTS_FULL.json", "SHA256_MANIFEST.json", "VERIFICATION.json"}
HISTORY = {
    "outputs/b775_dielectric_spectra/b775_crosscheck_summary.json": "1baf97c7ac24f63690c213d7a2a10d61ff437d3469f1d98017f7bf7ccc29503b",
    "outputs/b770_geometry_remediation/GEOMETRY_ERRATA.md": "d55aab5a992de39ae389171c9564f3a7ca622234a19a866918c51056bda9e297",
    "outputs/b773_corrected_transfer/descriptor_shift.csv": "08e860e529afca52ba19e65e91754554ae2a091e53d5bc646d4b1d5eab6bf7a6",
    f"{BASE}/closure_20261206/archive/CLAIM_LEDGER.md": "716a23130d73c73d3541c367eabb0e3c65220531fb58eb5f961ace3460c7020c",
    f"{BASE}/consumer_migration_20261217_v1/historical_test_v77_contracts.py.txt": "7482547104d7e190a218df597597988b3f5fc430ee2559606843a198139253ac",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pairs(items):
    result = {}
    for key, value in items:
        require(key not in result, "Duplicate JSON key")
        result[key] = value
    return result


def load(path):
    return json.loads(path.read_bytes(), object_pairs_hook=pairs)


def path(root, relative):
    require(isinstance(relative, str) and relative and "\\" not in relative
            and not PureWindowsPath(relative).drive and not relative.startswith("/")
            and all(part not in ("", ".", "..") for part in relative.split("/")), "Noncanonical reference")
    root = Path(root).resolve()
    result = root / relative
    require(result.resolve().is_relative_to(root), "Reference escapes repository")
    for parent in [result, *result.parents]:
        if parent == root:
            break
        require(not parent.is_symlink() and not parent.is_junction(), "Reparse reference rejected")
    return result


def hashed(root, relative, expected):
    result = path(root, relative)
    require(sha(result) == expected, f"Reviewed source drift: {relative}")
    return result


def historical(root):
    sources = {name: hashed(root, name, digest) for name, digest in HISTORY.items()}
    cross = load(sources["outputs/b775_dielectric_spectra/b775_crosscheck_summary.json"])
    require(cross["n_overlap_salts"] == 8
            and cross["Q2_low_frequency_gap_vs_chain"]["pearson_r_gap_vs_chainlength"] == .986,
            "Historical cross-team numeric evidence drift")
    erratum = sources["outputs/b770_geometry_remediation/GEOMETRY_ERRATA.md"].read_text(encoding="utf8")
    require("该 18.106 不作数" in erratum, "Historical damaged-geometry retraction removed")
    with sources["outputs/b773_corrected_transfer/descriptor_shift.csv"].open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == 3 and statistics.median(float(x["dipole_ratio_corr_over_hist"]) for x in rows) == 2.446,
            "Historical descriptor-shift evidence drift")
    return {"historical_test_bytes_preserved": True, "damaged_geometry_18_106_retracted": True,
            "historical_cross_team_r": .986, "historical_dipole_ratio_median": 2.446,
            "wp6_resource_blocker_scope": "Historical C1 record only; not current queue evidence"}


def read(root=ROOT, revalidate_sources=True):
    root = Path(root).resolve()
    entry = load(path(root, ENTRY))
    require(entry == {"schema": "v77.reviewed_stage/20261217-v1", "status": "REVIEWED_PARTIAL_STAGE",
                      "candidate": CANDIDATE, "review": {"path": REVIEW, "sha256": REVIEW_SHA},
                      "scientific_closure": False, "full_QA_pass": False}
            and entry["scientific_closure"] is False and entry["full_QA_pass"] is False,
            "Dated entrypoint differs from fixed review anchor")
    review = load(hashed(root, REVIEW, REVIEW_SHA))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review["package_status"] == "LOCAL_L1_INTEGRATION_REVIEWED"
            and review["canonical_candidate"] == "candidate_v1"
            and review["scientific_closure"] is False and review["full_QA_pass"] is False,
            "Review does not establish this bounded stage")
    require(set(review["package_hashes"]) == NAMES, "Artifact set differs")
    artifacts = {name: hashed(root, f"{CANDIDATE}/{name}", digest)
                 for name, digest in review["package_hashes"].items()}
    for name, digest in review["code_hashes"].items():
        hashed(root, name, digest)
    manifest = load(artifacts["SHA256_MANIFEST.json"])
    require(manifest["artifacts"] == {k: v for k, v in review["package_hashes"].items() if k != "SHA256_MANIFEST.json"},
            "Manifest and independent review disagree")
    for name, digest in manifest["historical_package_hashes"].items():
        hashed(root, f"{BASE}/{name}", digest)
    checked = 0
    if revalidate_sources:
        identities = set()
        for source in manifest["sources"]:
            absolute = Path(source["path"]).resolve()
            require(absolute.is_relative_to(root), "Source outside reviewed repository")
            relative = absolute.relative_to(root).as_posix()
            require(relative not in identities, "Duplicate source identity")
            identities.add(relative)
            actual = hashed(root, relative, source["sha256"])
            require(actual.stat().st_size == source["bytes"], "Source size drift")
            checked += 1
    claims, models = load(artifacts["CLAIMS_FULL.json"]), load(artifacts["MODEL_RESULTS_FULL.json"])
    verification = load(artifacts["VERIFICATION.json"])
    require(verification["goal_complete"] is False and verification["full_QA_pass"] is False,
            "Frozen draft flags differ")
    return {"claims": claims, "models": models, "historical": historical(root),
            "source_pins_rehashed": checked, "package_integrity_verified": True,
            "scientific_closure": False, "full_QA_pass": False,
            "legacy_consumer_status": "MIGRATION_NOT_YET_APPLIED"}


def contract(root=ROOT):
    result = read(root)
    script = Path(__file__).with_name("claim_contract_20261217.py")
    spec = importlib.util.spec_from_file_location("v77_current_claim_semantics", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result["semantic_check"] = module.validate(result["claims"], result["models"])
    return result
