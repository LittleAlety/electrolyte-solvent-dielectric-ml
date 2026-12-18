"""Integrate bounded supplements into a new, explicitly unreviewed stage.

Requires the real terminal pilot recovery and validation. Historical packages,
the current pointer, formal labels/features, and evaluated model bytes are
never rewritten. Computation kinds are deliberately non-additive.
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b779_multiscale_evaluation/final")
PRIOR = BASE / "evidence_package_20261215_v1/candidate_v1"
PRIOR_MANIFEST_SHA = "f4b8b23327ee8b5caba759d4f9cafdc877feadcf7c58a4dbef105fc82ffd3219"
VIEWS = Path("outputs/b771_independent_data/dataset_views_20261215_v1")
PARQUET = Path("outputs/b774_ionic_descriptors/parquet_export_20261215_v1")
LAYERS = Path("outputs/b779_multiscale_evaluation/layer_coverage_20261215_v1")
SPECTRA = Path("outputs/b775_dielectric_spectra/standard_family_baselines_20261215_v1")
ESP = Path("outputs/b774_ionic_descriptors/esp_surface_20261215_v1")
ARCHIVES = (VIEWS / "ARTIFACT_SHA256_v3.json", PARQUET / "ARTIFACT_SHA256.json",
            LAYERS / "ARTIFACT_SHA256.json",
            Path("outputs/b775_dielectric_spectra/model_family_audit_20261215_v1/ARTIFACT_SHA256.json"),
            ESP / "ARTIFACT_SHA256.json", ESP / "validation_preparation_v1/ARTIFACT_SHA256.json")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_bytes())


def dump(path, value):
    with Path(path).open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+"\n")


def build(output, esp_recovery, esp_validation, root=ROOT):
    output, esp_recovery, esp_validation = map(Path, (output, esp_recovery, esp_validation))
    root = Path(root).resolve()
    if output.exists():
        raise FileExistsError(output)
    sources = {}

    def pin(path, expected=None):
        path = Path(path).resolve()
        digest = sha(path)
        if expected is not None and digest != expected:
            raise ValueError(f"Source drift: {path}")
        if str(path) in sources and sources[str(path)] != digest:
            raise ValueError("Conflicting source binding")
        sources[str(path)] = digest
        return digest

    def read(path, expected=None):
        pin(path, expected)
        return load(path)

    def ref(path, locator):
        path = Path(path).resolve()
        return {"path": path.relative_to(root).as_posix(), "sha256": pin(path), "locator": locator,
                "scope": "Local supplement pending independent review; not new formal data"}

    prior = root / PRIOR
    manifest = read(prior / "SHA256_MANIFEST.json", PRIOR_MANIFEST_SHA)
    for name, digest in manifest["artifacts"].items():
        pin(prior / name, digest)
    for row in manifest["sources"]:
        pin(row["path"], row["sha256"])
    for relative in ARCHIVES:
        archive = read(root / relative)
        files = archive["files"]
        pairs = files.items() if isinstance(files, dict) else ((r["path"], r["sha256"]) for r in files)
        for name, digest in pairs:
            pin(root / name, digest)
    admission = read(root / "outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261215_v1/candidate_v1/acceptance.json")
    counts = (admission["candidate_accepted_starts"], admission["candidate_unique_minima"], admission["salt_count"])
    if counts != (45, 39, 16) or (admission["unique_start_denominator"], admission["attempt_denominator"], admission["observation_denominator"]) != (42, 53, 87):
        raise ValueError("Frozen scientific population changed")
    registry_path = root / VIEWS / "candidate_v3/DATASET_REGISTRY.json"
    registry = read(registry_path)
    if {k: r["record_count"] for k, r in registry["views"].items()} != {
        "IONIC_STATIC_V77": 48, "IONIC_SPECTRAL_V77": 1152,
        "IONIC_LIQUID_PROPERTIES_V77": 78, "IONIC_STRUCTURE_DYNAMICS_V77": 93,
    } or registry["new_repository_measurements"] != 0:
        raise ValueError("Dataset view scope changed")
    parquet_path = root / PARQUET / "EXPORT_PROOF.json"
    parquet = read(parquet_path)
    pin(parquet["target_path"], parquet["target_sha256"])
    layer_path = root / LAYERS / "candidate_v2/LAYER_COVERAGE.json"
    layers = read(layer_path)
    if (layers["formal_salts"], layers["formal_rows"]) != (14, 19):
        raise ValueError("Layer mapping cohort changed")
    spectral_path = root / SPECTRA / "SUMMARY.json"
    spectral = read(spectral_path)
    fits_path = root / SPECTRA / "FITS.json"
    fits = read(fits_path)
    if (spectral["curve_units"], spectral["measured_points"], len(fits)) != (64, 1152, 192):
        raise ValueError("Descriptive frequency baseline scope changed")
    validation = read(esp_validation)
    receipt = read(esp_recovery / "RECOVERY_MANIFEST.json", validation["recovery_manifest_sha256"])
    if receipt["job_id"] != "5122917" or receipt["state"] != "COMPLETED" or receipt["exit_code"] != "0:0":
        raise ValueError("Real terminal pilot evidence required")
    if (validation["job_id"] != "5122917"
            or validation["geometry_density_frame_and_closed_surface_checks"] != "PASS"
            or validation["protocol_sha256"] != "f4ee232a0fa107373b44fd501ccd683b31f28e96dc132f19ff24843b7fea86c7"
            or set(validation["grids"]) != {"64", "96"}):
        raise ValueError("Pilot validation scope mismatch")
    if validation["formal_feature_admission"] is not False or validation["independent_review"] is not False:
        raise ValueError("This builder cannot promote pilot evidence")
    pin(root / "scripts/b774_ionic_descriptors/validate_esp_pilot_20261215.py", validation["generator_sha256"])
    pin(root / "scripts/b774_ionic_descriptors/esp_surface_metrics_20261215.py", validation["surface_generator_sha256"])
    for name, digest in receipt["remote_file_sha256"].items():
        path = (esp_recovery / name).resolve()
        if not path.is_relative_to(esp_recovery.resolve()):
            raise ValueError("Recovery path escape")
        pin(path, digest)
    pin(Path(__file__))
    pointer = root / BASE / "CURRENT_STAGE.json"
    pointer_sha = pin(pointer, "9df76e7e937e88c128180e22b3d5d5e91a95fb91dbbac2be2b156222000e2860")
    claims = copy.deepcopy(load(prior / "CLAIMS_FULL.json"))
    claims.update(schema="v77.claim_ledger/20261215-integrated-v1", generated_at=datetime.now(UTC).isoformat(),
                  scientific_closure=False, package_status="DRAFT_PENDING_INDEPENDENT_REVIEW",
                  scope="Reviewed45 accepted starts/39 independent gas minima/16 gas salts; unchanged14-salt19-label formal evaluation. New datasets, format, spectral baselines, layer mapping and ESP pilot are bounded unreviewed supplements.",
                  prior_ledger=(PRIOR / "CLAIMS_FULL.json").as_posix(), prior_ledger_sha256=pin(prior / "CLAIMS_FULL.json"))
    index = {r["id"]: r for r in claims["claims"]}
    index["B771"]["dataset_views_supplement"] = {"status": registry["status"], "views": registry["views"],
        "new_measurements": 0, "counts_not_additive_experiments": True, "evidence": ref(registry_path, "four named lazy source views")}
    index["H4"]["standard_family_supplement"] = {"status": spectral["status"], "curves": 64, "points": 1152,
        "fit_records": 192, "panels": spectral["panels"], "descriptive_only": True,
        "no_generalization_or_physical_identification_claim": True, "evidence": ref(spectral_path, "three standard families; no static endpoint labels")}
    index["B779"]["current_layer_supplement"] = {"status": layers["status"], "evidence": ref(layer_path, "current L0-L5 coverage; A0-A6 is a different partition"),
        "six_layer_certificate": ref(root / LAYERS / "candidate_v2/SIX_LAYER_CERTIFICATE.json", "registered-corpus matched L5 absence; scoped certificate")}
    claims["claims"].append({"id": "B774", "verdict": "LOCAL_FORMAT_AND_ESP_PILOT_PENDING_INDEPENDENT_REVIEW",
        "parquet": ref(parquet_path, "22 historical exploratory rows,33 numeric columns; not current admission"),
        "esp_pilot": {"job_id": "5122917", "validation": ref(esp_validation, "real pilot geometry/density/surface/grid diagnostics"),
                      "convergence": validation["convergence"]["status"], "formal_feature_admission": False},
        "limit": "One gas ion-pair pilot is not an isolated-ion delocalization index or liquid-state model; monomer and review gaps remain."})
    verification = copy.deepcopy(load(prior / "VERIFICATION.json"))
    verification.update(goal_complete=False, full_QA_pass=False, package_status="DRAFT_PENDING_INDEPENDENT_REVIEW")
    qa_base = root / BASE / "evidence_package_20261215_integrated_v1"
    qa = read(qa_base / "current_ci_ruff_execution.json")
    pin(qa_base / "current_ci_ruff.json", qa["current_sha256"])
    if (qa["actual_exit_code"], qa["diagnostics"], qa["files"], qa["raw_bytes_identical_to_previous"]) != (1, 1445, 344, True):
        raise ValueError("CI evidence changed; reassess current QA before compiling")
    old_checks = {r["requirement_id"]: r for r in verification["checks"]}
    old_checks["FULL_REPOSITORY_QA"]["evidence_refs"].append(ref(qa_base / "current_ci_ruff_execution.json", "new exact CI-scope run; FAIL; raw diagnostics unchanged"))
    old_checks["ORIGINAL_255_CONTRACT_TESTS"]["evidence_refs"].append(ref(qa_base / "historical_test_identity_limit.json", "original deade79 object unavailable in this non-shallow local repository; identity limit not waived"))
    additions = (
        ("FOUR_NAMED_IONIC_DATASETS", registry_path, "4 lazy views48/1152/78/93; no new measurements; independent review pending"),
        ("B774_PARQUET_FORMAT", parquet_path, "22-row historical table format equivalence; independent review pending"),
        ("B774_ESP_PILOT", esp_validation, "One real postprocessing pilot; formal admission false; grid state="+validation["convergence"]["status"]),
        ("B775_ALL_THREE_BASELINES", spectral_path, "64 whole curves;192 descriptive fits; not test-set error; independent review pending"),
        ("B779_L0_L5_DISPOSITION", layer_path, "current overlap and scoped L5 absence mapped; independent review pending"),
    )
    for identifier, path, observed in additions:
        verification["checks"].append({"requirement_id": identifier, "status": "UNPROVEN", "observed": observed,
            "scope": "Executed/compiled local supplement, scientific interpretation not independently reviewed",
            "evidence_refs": [ref(path, identifier)], "limitation": "No self-approval or waiver of other gates"})
    with (prior / "COMPUTATION_LEDGER.csv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    if fields != ["record_kind", "unique_run", "attempt_id", "checked_at", "payload_json", "evidence_path", "evidence_sha256"]:
        raise ValueError("Computation ledger schema changed")
    for job, state, code, reason, retry in ((5122831, "FAILED", "1:0", "CRLF manifest before ORCA", None),
            (5122882, "FAILED", "64:0", "missing densitiesinfo before grid", 5122831),
            (5122917, "COMPLETED", "0:0", "diagnostic only; see real grid validation", 5122882)):
        payload = {"job_id": str(job), "state": state, "exit_code": code, "reason": reason, "retry_of": retry,
                   "new_independent_start": False, "formal_feature_admission": False}
        rows.append(dict(zip(fields, ["esp_postprocess_attempt_not_new_DFT", "FRZPYEHDSAQGAS-UHFFFAOYSA-M_3", f"ESP:{job}", "",
                    json.dumps(payload, ensure_ascii=False), esp_validation.relative_to(root).as_posix(), sha(esp_validation)])))
    for fit in fits:
        rows.append(dict(zip(fields, ["descriptive_spectral_fit_not_independent_experiment", fit["curve_id"],
                    fit["curve_id"]+":"+fit["family"], "", json.dumps(fit, ensure_ascii=False),
                    fits_path.relative_to(root).as_posix(), sha(fits_path)])))
    if len(rows) != 360:
        raise ValueError("Computation ledger categories changed")
    output.mkdir(parents=True)
    for name in ("DATA_PROVENANCE.csv", "MODEL_RESULTS_FULL.json"):
        (output / name).write_bytes((prior / name).read_bytes())
    dump(output / "CLAIMS_FULL.json", claims)
    dump(output / "VERIFICATION.json", verification)
    with (output / "COMPUTATION_LEDGER.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    ledger = "# v7.7 integrated Claim Ledger draft\n\nDRAFT_PENDING_INDEPENDENT_REVIEW; scientific_closure=false.\n\n"
    ledger += "| Claim | Scoped verdict |\n|---|---|\n" + "".join(f"| {r['id']} | {r['verdict']} |\n" for r in claims["claims"])
    ledger += "\n45 accepted starts/39 independent minima/16 gas salts; formal14salts19labels unchanged. New supplements remain unreviewed; details and limits in CLAIMS_FULL.json. NOT_TESTABLE certificates remain scoped, never blanket approval.\n"
    (output / "CLAIM_LEDGER.md").write_bytes(ledger.encode("utf-8"))
    report = ("# v7.7 integrated evidence draft\n\nDRAFT_PENDING_INDEPENDENT_REVIEW; goal_complete=false; full_QA_pass=false.\n\n"
        "The15/12/4 baseline is preserved. Accepted population45/39/16 and formal14salts19labels are unchanged. "
        "Historical42starts/53attempts/87observations retain cancellations, exclusions and withheld starts. "
        "No new production model fit or label admission. A0-A6/noise/source/team/family results and separate CORE239 bytes remain unchanged.\n\n"
        "Four source-backed dataset views, exact historical Parquet export,192 standard spectral descriptive fits and current L0-L5 mapping are integrated as unreviewed supplements. "
        "Dataset/curve/fit counts are not additive independent experiments. The single real ESP pilot has grid status="+validation["convergence"]["status"]+
        "; formal ESP admission remains false. All three postprocessing attempts and all2240 spectral initial attempts are preserved.\n\n"
        "Computation ledger360rows separates165historical rows,3postprocessing attempts and192curve-family fits. "
        "The previous top-level44/38/15 scope metadata was stale; this new ledger corrects it without rewriting historical files.\n\n"
        "Outstanding: independent review of final recovery/admission, tests, all supplements and this package; ESP scoped disposition; original255 exact historical identity limitation. "
        "Last full CI evidence still fails1445 Ruff diagnostics; old core contract failure remains. Scoped passing tests do not waive them. "
        "Current pointer and paused automation arrangement are not changed. No claim of universal gain, six-layer causal effect, matched monomer terms or full published CDi reproduction.\n")
    (output / "COMPLETION_REPORT.md").write_bytes(report.encode("utf-8"))
    if sha(pointer) != pointer_sha:
        raise ValueError("Current pointer changed during build")
    for path, digest in sources.items():
        if sha(path) != digest:
            raise ValueError("Source changed during build")
    dump(output / "SHA256_MANIFEST.json", {"schema": "v77.integrated_draft/20261215-v1", "generated_at": datetime.now(UTC).isoformat(),
         "status": "DRAFT_PENDING_INDEPENDENT_REVIEW", "current_entrypoint_updated": False,
         "historical_package_hashes": manifest["historical_package_hashes"],
         "sources": [{"path": name, "sha256": digest, "bytes": Path(name).stat().st_size} for name, digest in sorted(sources.items())],
         "artifacts": {p.name: sha(p) for p in sorted(output.iterdir())}, "exclusions": ["Manifest does not hash itself; independent review must bind all8files"]})
    print(json.dumps({"status": "DRAFT_PENDING_INDEPENDENT_REVIEW", "sources": len(sources), "ledger_rows": len(rows), "current_entrypoint_updated": False}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("esp_recovery", type=Path)
    parser.add_argument("esp_validation", type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / BASE / "evidence_package_20261215_integrated_v1/candidate_v1")
    args = parser.parse_args()
    build(args.output, args.esp_recovery.resolve(), args.esp_validation.resolve())
