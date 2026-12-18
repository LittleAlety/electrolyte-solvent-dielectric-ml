"""Integrity checks for the explicit reviewed stage entrypoint."""

import copy
import csv
import importlib.util
import json
import os
import shutil
import statistics
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCRIPT = ROOT / "scripts/b779_multiscale_evaluation/read_current_stage.py"
POINTER = ROOT / "outputs/b779_multiscale_evaluation/final/CURRENT_STAGE.json"


@pytest.fixture
def reader():
    spec = importlib.util.spec_from_file_location("v77_current_stage", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_current_entrypoint_validates_reviewed_stage_without_claiming_closure(reader):
    result = reader.validate(ROOT, reader.load_json(POINTER))
    assert result["artifacts_verified"] == 8
    assert result["historical_files_verified"] == 6
    assert result["goal_complete"] is False
    assert result["full_QA_pass"] is False
    assert result["legacy_contract_status"] == "OPEN_FAILURE_PRESERVED"


@pytest.mark.parametrize("field", ["goal_complete", "full_QA_pass"])
def test_entrypoint_rejects_unearned_completion_flags(reader, field):
    data = reader.load_json(POINTER)
    data[field] = True
    with pytest.raises(ValueError, match="IN_PROGRESS"):
        reader.validate(ROOT, data)


def test_entrypoint_rejects_artifact_hash_drift(reader):
    data = reader.load_json(POINTER)
    data["artifacts"]["CLAIMS_FULL.json"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="hash"):
        reader.validate(ROOT, data)


@pytest.mark.parametrize("path", ["../outside.json", "/outside.json", "C:/outside.json"])
def test_entrypoint_rejects_nonrepository_reference(reader, path):
    data = reader.load_json(POINTER)
    data["package_review"]["path"] = path
    with pytest.raises(ValueError, match="relative|repository"):
        reader.validate(ROOT, data)


def test_entrypoint_rejects_missing_deliverable(reader):
    data = copy.deepcopy(reader.load_json(POINTER))
    del data["artifacts"]["COMPLETION_REPORT.md"]
    with pytest.raises(ValueError, match="eight"):
        reader.validate(ROOT, data)


def test_entrypoint_preserves_historical_failure_mapping(reader):
    data = reader.load_json(POINTER)
    data["legacy_contract_status"] = "PASS"
    with pytest.raises(ValueError, match="failure"):
        reader.validate(ROOT, data)


@pytest.mark.parametrize("value", [0, "false", None])
def test_entrypoint_requires_real_json_booleans(reader, value):
    data = reader.load_json(POINTER)
    data["goal_complete"] = value
    with pytest.raises(ValueError, match="IN_PROGRESS"):
        reader.validate(ROOT, data)


def test_entrypoint_rejects_different_schema(reader):
    data = reader.load_json(POINTER)
    data["schema"] = "v77.current_stage/future"
    with pytest.raises(ValueError, match="schema"):
        reader.validate(ROOT, data)


def test_entrypoint_rejects_unreviewed_candidate(reader):
    data = reader.load_json(POINTER)
    data["candidate"] = data["candidate"].replace("candidate_v2", "candidate_v1")
    with pytest.raises(ValueError, match="trust anchor"):
        reader.validate(ROOT, data)


def test_json_loader_rejects_duplicate_keys(reader, tmp_path):
    path = tmp_path / "duplicate.json"
    path.write_text('{"goal_complete":false,"goal_complete":true}', encoding="utf8")
    with pytest.raises(ValueError, match="duplicate"):
        reader.load_json(path)


def test_review_hash_change_is_rejected(reader):
    data = reader.load_json(POINTER)
    data["package_review"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="hash"):
        reader.validate(ROOT, data)


def test_current_semantics_preserve_scientific_limits_and_failure_denominators(reader):
    data = reader.load_json(POINTER)
    reader.validate(ROOT, data)
    candidate = ROOT / data["candidate"]
    claims = {x["id"]: x for x in reader.load_json(candidate / "CLAIMS_FULL.json")["claims"]}
    checks = {x["requirement_id"]: x for x in
              reader.load_json(candidate / "VERIFICATION.json")["checks"]}
    assert claims["H3"]["verdict"] == "NOT_TESTABLE_MATCHED_MONOMER_TERMS_ABSENT_FROM_ACCEPTED_LEDGER"
    assert claims["H1"]["verdict"] == "EXPLORATORY_PARTIAL_COHORT_NO_ROBUST_GAIN_ESTABLISHED"
    contrast = claims["H1"]["A6_minus_A0"]
    assert contrast["delta"] > -1
    assert contrast["salt_ci95"][0] < 0 < contrast["salt_ci95"][1]
    assert contrast["source_ci95"][1] < 0
    assert claims["H4"]["verdict"] == "SUPPORTED_OBSERVED_WINDOW_VARIATION_MODEL_COMPARISON_EXPLORATORY"
    assert claims["H5"]["cluster_snapshot"]["results"] == "none (not started)"
    assert claims["H5"]["verdict"] == "EXPLORATORY_ASSOCIATION_CAUSAL_INDEPENDENCE_NOT_IDENTIFIABLE"
    assert claims["H2"]["S_mu_population_sigma_over_mean"]["ZPTRYWVRCNOTAS-UHFFFAOYSA-M"] is None
    assert checks["HISTORICAL_EXPANSION"]["status"] == "UNPROVEN"
    assert checks["HISTORICAL_EXPANSION"]["observed"] == "42 submitted;3 terminal outcomes pending"
    assert checks["FULL_REPOSITORY_QA"]["status"] == "FAIL"
    cert_ref = next(x for x in checks["SCOPED_CERTIFICATES"]["evidence_refs"]
                    if x["path"].endswith("NOT_TESTABLE_CERTIFICATES.json"))
    # Frozen package contains Windows paths; entrypoint paths themselves stay canonical.
    ref = {"path": cert_ref["path"].replace("\\", "/"), "sha256": cert_ref["sha256"]}
    certs = reader.load_json(reader._hashed(ROOT, ref))
    assert len(certs) == 9
    assert {"H3_MATCHED_TERMS", "H5_LIQUID_MECHANISM"} <= {x["id"] for x in certs}


def test_historical_constraints_keep_their_original_scope():
    summary = json.loads((ROOT / "outputs/b775_dielectric_spectra/b775_crosscheck_summary.json").read_bytes())
    assert summary["Q2_low_frequency_gap_vs_chain"]["pearson_r_gap_vs_chainlength"] == 0.986
    assert summary["n_overlap_salts"] == 8
    assert "water content and exact T not matched" in summary["caveats"][0]
    errata = (ROOT / "outputs/b770_geometry_remediation/GEOMETRY_ERRATA.md").read_text(encoding="utf8")
    assert "18.106" in errata and "撤回" in errata
    with (ROOT / "outputs/b773_corrected_transfer/descriptor_shift.csv").open(
            encoding="utf-8-sig", newline="") as stream:
        ratios = [float(row["dipole_ratio_corr_over_hist"]) for row in csv.DictReader(stream)]
    assert len(ratios) == 3
    assert statistics.median(ratios) == pytest.approx(2.446, abs=0.01)
    # The historical ledger remains a frozen historical document, including its limitation.
    legacy = (ROOT / "outputs/b779_multiscale_evaluation/final/CLAIM_LEDGER.md").read_text(encoding="utf8")
    assert "2.45" in legacy and "历史三盐描述性对照" in legacy
    record = ROOT / "outputs/b779_multiscale_evaluation/final/scientific_contract_inventory_20261214_v1"
    failure = json.loads((record / "reproduced_finding.json").read_bytes())
    assert failure["test_result"]["failed"] == 1
    assert failure["test_result"]["failing_test"].endswith("::test_claim_ledger_is_complete_and_honest")


def test_semantic_mapping_binds_every_historical_assertion(reader):
    path = ROOT / "outputs/b779_multiscale_evaluation/final/current_stage_entrypoint_20261214_v1/SEMANTIC_MAPPING.json"
    mapping = reader.load_json(path)
    assert mapping["legacy_status"] == "OPEN_FAILURE_PRESERVED"
    assert len(mapping["mappings"]) == 6
    for row in mapping["mappings"]:
        assert row["current_semantics"]
        for ref in row["evidence"]:
            reader._hashed(ROOT, {key: ref[key] for key in ("path", "sha256")})
    archived = ROOT / "outputs/b779_multiscale_evaluation/final/closure_20261206/archive/CLAIM_LEDGER.md"
    assert "wp6" in archived.read_text(encoding="utf8")


@pytest.fixture
def physical_fixture(reader, tmp_path):
    """Copy only files read by the entrypoint verifier; no source-chain claim."""
    data = reader.load_json(POINTER)
    review = reader.load_json(ROOT / data["package_review"]["path"])
    manifest = reader.load_json(ROOT / data["candidate"] / "SHA256_MANIFEST.json")
    paths = [ref["path"] for ref in data["artifacts"].values()]
    paths += [data["package_review"]["path"], *review["code_hashes"]]
    paths += [f"{reader.BASE}/{name}" for name in manifest["historical_package_hashes"]]
    for relative in paths:
        target = tmp_path / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / relative, target)
    assert reader.validate(tmp_path, data)["artifacts_verified"] == 8
    return tmp_path, data, review


@pytest.mark.parametrize("kind", ["artifact", "historical", "code", "review"])
def test_real_byte_drift_is_rejected(reader, physical_fixture, kind):
    root, data, review = physical_fixture
    paths = {
        "artifact": data["artifacts"]["CLAIMS_FULL.json"]["path"],
        "historical": f"{reader.BASE}/CLAIM_LEDGER.md",
        "code": next(iter(review["code_hashes"])),
        "review": data["package_review"]["path"],
    }
    path = root / paths[kind]
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="hash"):
        reader.validate(root, data)


def test_self_consistent_replacement_review_is_not_a_trust_anchor(reader, physical_fixture):
    import hashlib

    root, data, review = physical_fixture
    review["package_status"] = "ANOTHER_SELF_CONSISTENT_PACKAGE"
    path = root / data["package_review"]["path"]
    path.write_text(json.dumps(review), encoding="utf8")
    data["package_review"]["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="trust anchor"):
        reader.validate(root, data)


def test_reparse_reference_is_rejected(reader, tmp_path):
    inside = tmp_path / "root"
    outside = tmp_path / "outside"
    inside.mkdir()
    outside.mkdir()
    try:
        os.symlink(outside, inside / "redirect", target_is_directory=True)
    except OSError as exc:
        pytest.skip(f"Creating an owned TEMP symlink is unavailable: {exc.winerror}")
    with pytest.raises(ValueError, match="repository|reparse"):
        reader._path(inside, "redirect/file.json")
