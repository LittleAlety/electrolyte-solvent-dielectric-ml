"""Prepare reviewed partial cohorts and replay the frozen A0-A6 algorithms.

The admission sidecar, not the generator's pending status, authorizes inputs.
Evaluate requires an independently supplied protocol SHA; preparation runs no fits.
"""
import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
import run_common_cohort as old
import run_expanded_common_cohort as reviewed_helpers

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OLD_RUNNER_SHA = "115eceec36b3c46ed7d879f2f05de284f574708fb295724836036a695f4f831e"
OLD_COMMON = Path("outputs/b773_corrected_transfer/common_cohort_20261210")
OLD_REVIEW_SHA = "a42dc7b880771f141acf785b9950368c0760eb376370e06ab3f66e555ca48c16"
PACKAGES = {
    "expanded": (Path("outputs/b772_multiconformer_orca/historical_attempt_acceptance_20261213_v1"),
                 "37eba2155403e1257c683633044346a043c3af8caf93be5fe79a6cdfa80c7f0e"),
}
require, digest, write_json = old.require, old.digest, old.write_json


def complete_feature(feature):
    return feature["n_unique_minima"] >= 2


def prepare(root, output, package="expanded"):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Preparation must be a new immutable directory")
    require(package in PACKAGES, "Unknown reviewed package")
    sources = {}

    def read(path, expected=None):
        path = Path(path).resolve()
        raw = path.read_bytes()
        require(expected is None or digest(raw) == expected, f"Source hash mismatch: {path}")
        require(str(path) not in sources or sources[str(path)] == digest(raw), "Source changed")
        sources[str(path)] = digest(raw)
        return raw

    def csv_rows(path):
        return list(csv.DictReader(io.StringIO(read(path).decode("utf-8-sig"), newline="")))

    read(root / "scripts/b773_corrected_transfer/run_common_cohort.py", OLD_RUNNER_SHA)
    read(root / "scripts/b773_corrected_transfer/run_expanded_common_cohort.py",
         "d44397bff1a82c3dde51fb9ff35aa154da61740c2c2bb9cbb584330032de0a34")
    read(root / "scripts/b772_multiconformer_orca/postprocess_orca.py",
         "dc03dc46236d0fabe4f828ae035d9ce3bed102bb28385c4a8ac6e4f4db5610e2")
    old_review = json.loads(read(root / OLD_COMMON / "independent_review.json", OLD_REVIEW_SHA))
    for path, sha in old_review["reviewed_hashes"].items():
        read(root / path, sha)
    template = json.loads(read(root / OLD_COMMON / "prepared_v1/protocol.json"))
    old_data = json.loads(read(root / OLD_COMMON / "prepared_v1/prepared.json", template["prepared_sha256"]))
    for path, sha in old_data["source_hashes"].items():
        read(path, sha)
    parent, review_sha = PACKAGES[package]
    review = json.loads(read(root / parent / "independent_review.json", review_sha))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and review["package_status"] == "LOCAL_BATCH_ACCEPTANCE_REVIEWED", "Admission sidecar not reviewed")
    for name, sha in review["package_hashes"].items():
        read(root / parent / "candidate_v2" / name, sha)
    for path, sha in review["code_hashes"].items():
        read(root / path, sha)
    admission_relative = parent / "candidate_v2/acceptance.json"
    admission = json.loads(read(root / admission_relative, review["package_hashes"]["acceptance.json"]))
    for path, sha in admission["source_hashes"].items():
        read(path, sha)
    read(Path(__file__))
    approved_rows = csv_rows(root / parent / "candidate_v2/labels.csv")
    approved = {r["measurement_id"]: r for r in approved_rows}
    require(len(approved) == len(approved_rows), "Duplicate approved measurement")
    features = {r["inchikey"]: r for r in admission["feature_rows"]}
    labels, identities, ledger = [csv_rows(p) for p in (old.LABELS, old.IDENT, old.LEDGER)]
    eligible, exclusions = old.cohort(labels, identities, ledger)
    selected, dispositions = [], []
    for row in eligible:
        feature = features.get(row["inchikey"])
        reason = "NO_COMPLETE_REVIEWED_CORRECTED_FEATURES" if feature is None else (
            "SINGLE_MINIMUM_A3_UNIDENTIFIABLE" if not complete_feature(feature) else (
                "NOT_IN_REVIEWED_FORMAL_LABELS" if row["measurement_id"] not in approved else ""))
        dispositions.append({"measurement_id": row["measurement_id"], "inchikey": row["inchikey"],
                             "gas_admitted": feature is not None, "formal_eligible": not reason, "reason": reason})
        if reason:
            exclusions.append({"measurement_id": row["measurement_id"], "doi": row["doi"], "reason": reason})
            continue
        prior = approved[row["measurement_id"]]
        require(all(row[k] == prior[k] for k in ("measurement_id", "inchikey", "value", "doi", "experiment_id", "team_id", "T_K")),
                "Reviewed label changed")
        require(all(row[k] for k in ("cation_family", "anion_family", "source_cluster", "experiment_id")),
                "Missing grouping metadata")
        numeric = dict(zip(["X0_" + k for k in old.L0_KEYS], row["features"][:len(old.L0_KEYS)], strict=True))
        numeric.update(historical_dipole_D=row["features"][-2], historical_alpha_au=row["features"][-1])
        numeric.update({k: float(feature[k]) for cols in old.ADDED.values() for k in cols if not k.startswith("historical_")})
        for seed in old.NOISE_SEEDS:
            numeric.update({f"noise_{seed}_{i}": v for i, v in enumerate(old.noise(row["inchikey"], seed))})
        require(np.isfinite(list(numeric.values())).all(), "Nonfinite arm input")
        selected.append({**{k: v for k, v in row.items() if k != "features"}, "numeric": numeric})
    require({r["measurement_id"] for r in selected} == set(approved), "Approved formal scope differs")
    require(len(labels) == len(selected) + len(exclusions), "Lost input label denominator")
    unrounded = {}
    from postprocess_orca import parse_output
    for key in dict.fromkeys(r["inchikey"] for r in selected):
        representative = admission["representative_sources"][key]
        path = Path(representative["log"])
        read(path, admission["source_hashes"][str(path.resolve())])
        properties = parse_output(path)
        require(properties["dipole_magnitude_D"] is not None, "Missing unrounded stationary dipole")
        unrounded[key] = {"log": str(path.resolve()), "log_sha256": sources[str(path.resolve())],
                          "dipole_D": properties["dipole_magnitude_D"],
                          "alpha_iso_au": features[key]["alpha_iso_au"]}
    columns = old_data["columns"]
    data = {"rows": selected, "exclusions": exclusions, "eligible_dispositions": dispositions,
            "input_measurements": len(labels), "historical_eligible_rows": len(eligible),
            "historical_eligible_salts": len({r["inchikey"] for r in eligible}),
            "columns": columns, "corrected_features": features, "source_hashes": sources,
            "admission_relative": admission_relative.as_posix(), "unrounded_corrected": unrounded,
            "reviewed_gas_salts": len(features), "reviewed_gas_starts": admission["candidate_accepted_starts"],
            "reviewed_gas_minima": admission["candidate_unique_minima"]}
    protocol = dict(template)
    protocol["schema"] = "b773.common_cohort_protocol/20261213_attempts"
    protocol["prepared_at_utc"] = old.datetime.now(old.UTC).isoformat()
    protocol["clarifications"] = {**template["clarifications"],
                                  "A5": "Frozen conventional heteroatom-donor geometric proxy; constant features reported from actual cohort.",
                                  "scope": "Reviewed partial availability cohort; all formal labels retained without residual selection. No confirmatory H1 or project-completion verdict."}
    protocol["frozen_neutral"] = template["frozen_neutral"].replace("All9 labels", "All selected labels")
    protocol["package"] = package
    protocol["admission_review_sha256"] = review_sha
    protocol["constant_features"] = {
        arm: [c for c in cols if np.ptp([r["numeric"][c] for r in selected]) == 0]
        for arm, cols in columns.items()}
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), "Source drift during preparation")
    output.mkdir(parents=True)
    write_json(output / "prepared.json", data)
    protocol["prepared_sha256"] = digest((output / "prepared.json").read_bytes())
    write_json(output / "protocol.json", protocol)
    return protocol



evaluate = reviewed_helpers.evaluate
frozen_correction = reviewed_helpers.frozen_correction
validated = reviewed_helpers.validated
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = prepare(ROOT, args.output)
    print(json.dumps({"status": result["status"], "prepared_sha256": result["prepared_sha256"]}))
