"""Add the independently reviewed current L1 experiment to a new draft only."""
import argparse
import copy
import csv
import hashlib
import json
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
FINAL = ROOT / "outputs/b779_multiscale_evaluation/final"
PRIOR = FINAL / "evidence_package_20261215_integrated_v1/candidate_v2"
L1 = ROOT / "outputs/b779_multiscale_evaluation/l1_current_20261216_v1"
REVIEW_SHA = "a74c6128fcbbdd3118135b01f1825d863f4964bd2e5b0ed938f6aaf83477efdd"
PRIOR_MANIFEST_SHA = "c7e1f35d22b57fd1a06dc2b055a07df3276e095a590f31d92722a773e1b3eb35"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    with Path(path).open("x", encoding="utf8", newline="\n") as stream:
        stream.write(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def build(output):
    output = Path(output)
    if output.exists():
        raise ValueError("Immutable output exists")
    sources = {}

    def pin(path, expected=None):
        path = Path(path).resolve()
        digest = sha(path)
        if expected is not None and digest != expected:
            raise ValueError(f"Source drift: {path}")
        if str(path) in sources and sources[str(path)] != digest:
            raise ValueError("Conflicting source binding")
        sources[str(path)] = digest
        return path

    def read(path, expected=None):
        return json.loads(pin(path, expected).read_bytes())

    manifest = read(PRIOR / "SHA256_MANIFEST.json", PRIOR_MANIFEST_SHA)
    for item in manifest["sources"]:
        pin(item["path"], item["sha256"])
    for name, digest in manifest["artifacts"].items():
        pin(PRIOR / name, digest)
    review = read(L1 / "result_review_20261217_v1.json", REVIEW_SHA)
    if (review["verdict"] != "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            or review["package_status"] != "LOCAL_L1_CURRENT_COHORT_RESULTS_REVIEWED"
            or review["scientific_closure"] is not False):
        raise ValueError("Unreviewed or out-of-scope L1 disposition")
    for name, digest in review["package_hashes"].items():
        pin(L1 / name, digest)
    for name, digest in review["code_hashes"].items():
        pin(ROOT / name, digest)
    prepared = read(L1 / "prepared_v1/prepared.json")
    for name, digest in prepared["source_hashes"].items():
        pin(name, digest)
    for path in (Path(__file__), ROOT / "tests/test_v77_l1_integration_20261217.py",
                 L1 / "coordinator_posteval_20261217_v1.json",
                 FINAL / "consumer_migration_preflight_20261217_v1.json",
                 FINAL / "external_repository_advance_20261217_v1.json",
                 FINAL / "source_drift_20261217_v1/RESTORATION.json",
                 FINAL / "evidence_package_20261215_integrated_v1/independent_review_delivery_20261217_v1.json"):
        pin(path)
    results = read(L1 / "results_v1/contrasts.json")
    folds = read(L1 / "results_v1/folds.json")
    models = read(PRIOR / "MODEL_RESULTS_FULL.json")
    models["current_l1"] = {"schema": "b779.current_l1_integration/20261217-v1",
                            "results": results, "review": review,
                            "scope": "Separate exploratory14-salt19-row experiment; not geometry-correction H1 or six-layer causal identification"}
    claims = read(PRIOR / "CLAIMS_FULL.json")
    old_claim = next(x for x in claims["claims"] if x["id"] == "B779")
    current_claim = {"id": "B779", "verdict": "EXPLORATORY_CURRENT14_L1_BLOCK_INCREMENT",
                     "historical_claim": copy.deepcopy(old_claim),
                     "current_l1_review": review, "current_l1_results": results,
                     "limit": "All prespecified noise, source/team/family and unfavorable diagnostics retained; scoped L3/L4/L5 certificates remain applicable."}
    claims["claims"][claims["claims"].index(old_claim)] = current_claim
    claims["schema"] = "v77.claims_with_current_l1/20261217-v1"
    claims["package_status"] = "DRAFT_PENDING_INDEPENDENT_INTEGRATION_REVIEW"
    verification = read(PRIOR / "VERIFICATION.json")
    verification["package_status"] = "DRAFT_PENDING_INDEPENDENT_INTEGRATION_REVIEW"
    verification["current_l1"] = {"independent_results_reviewed": True, "integrated_package_reviewed": False,
                                   "source_review_sha256": REVIEW_SHA, "scientific_closure": False}
    with (PRIOR / "COMPUTATION_LEDGER.csv").open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    prior_count = len(rows)
    for fold in folds:
        for arm, fit in fold.get("fits", {}).items():
            payload = {"split": fold["split"], "held_out": fold["held_out"], "arm": arm,
                       "fit": fit, "new_independent_experiment": False,
                       "train_measurement_ids": fold["train_measurement_ids"],
                       "test_measurement_ids": fold["test_measurement_ids"]}
            rows.append(dict(zip(fields, ["l1_nested_fold_fit_not_independent_experiment", "CURRENT14",
                f"L1:{fold['split']}:{fold['held_out']}:{arm}", "", json.dumps(payload, ensure_ascii=False),
                (L1 / "results_v1/folds.json").relative_to(ROOT).as_posix(), sha(L1 / "results_v1/folds.json")], strict=True)))
    if prior_count != 360 or len(rows) != 828:
        raise ValueError("Computation denominator changed")
    if any(sha(path) != digest for path, digest in sources.items()):
        raise ValueError("Source changed during build")
    output.mkdir(parents=True)
    for name, value in (("CLAIMS_FULL.json", claims), ("MODEL_RESULTS_FULL.json", models), ("VERIFICATION.json", verification)):
        dump(output / name, value)
    (output / "DATA_PROVENANCE.csv").write_bytes((PRIOR / "DATA_PROVENANCE.csv").read_bytes())
    with (output / "COMPUTATION_LEDGER.csv").open("x", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    primary = review["primary_leave_salt_out"]
    ledger = "# v7.7 Claim Ledger with current L1\n\nDRAFT_PENDING_INDEPENDENT_INTEGRATION_REVIEW; scientific_closure=false.\n\n"
    ledger += "| Claim | Scoped verdict |\n|---|---|\n" + "".join(f"| {x['id']} | {x['verdict']} |\n" for x in claims["claims"])
    ledger += "\nL1 is separate from geometry-correction A0-A6 and CORE239. All unfavorable contrasts remain in the full results.\n"
    (output / "CLAIM_LEDGER.md").write_text(ledger, encoding="utf8", newline="\n")
    report = ("# v7.7 current L1 integration draft\n\nScientific closure remains unproven; full_QA_pass=false.\n\n"
              "Baseline15/12/4 preserved; accepted45 starts/39 minima/16 gas salts; formal14 salts/19 labels. "
              "Historical42 unique starts/53 attempts/87 observations and11 cancellations retained.\n\n"
              f"Prespecified low-dimensional L1 LOSO MAE {primary['mae_L0']:.6f} to {primary['mae_L1']:.6f}. "
              "This is exploratory. Novel-source/team salt intervals cross zero; cation extrapolation has one row; "
              "not every noise interval excludes zero. Secondary source/team salt-equal errors worsen.\n\n"
              "828 computation rows comprise the original360 plus468 nested fold fits; these are not additive experiments. "
              "All84 contrasts retained. Original A0-A6 and CORE239 fields are exact. ESP remains nonconverged and unadmitted.\n\n"
              "Outstanding: independent integration review and canonical consumer migration. Historical255 node identity remains limited. "
              "Last CI Ruff1445/344 FAIL; full repository pytest unproved. External Git advance is recorded; no old HEAD/index preservation claim.\n")
    (output / "COMPLETION_REPORT.md").write_text(report, encoding="utf8", newline="\n")
    dump(output / "SHA256_MANIFEST.json", {"schema": "v77.current_l1_integration/20261217-v1",
         "status": "DRAFT_PENDING_INDEPENDENT_INTEGRATION_REVIEW", "historical_package_hashes": manifest["historical_package_hashes"],
         "sources": [{"path": p, "sha256": h, "bytes": Path(p).stat().st_size} for p, h in sorted(sources.items())],
         "artifacts": {p.name: sha(p) for p in sorted(output.iterdir())}, "current_entrypoint_updated": False})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=FINAL / "evidence_package_20261217_v1/candidate_v1")
    build(parser.parse_args().output)
