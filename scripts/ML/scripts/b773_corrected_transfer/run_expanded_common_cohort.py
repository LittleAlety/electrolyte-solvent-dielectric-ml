"""Prepare reviewed partial cohorts and replay the frozen A0-A6 algorithms.

The admission sidecar, not the generator's pending status, authorizes inputs.
Evaluate requires an independently supplied protocol SHA; preparation runs no fits.
"""
import argparse
import csv
import io
import json
from collections import Counter
from pathlib import Path

import numpy as np
import run_common_cohort as old

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OLD_RUNNER_SHA = "115eceec36b3c46ed7d879f2f05de284f574708fb295724836036a695f4f831e"
OLD_COMMON = Path("outputs/b773_corrected_transfer/common_cohort_20261210")
OLD_REVIEW_SHA = "a42dc7b880771f141acf785b9950368c0760eb376370e06ab3f66e555ca48c16"
PACKAGES = {
    "expanded": (Path("outputs/b772_multiconformer_orca/historical_acceptance_20261211"),
                 "6d618d3d5ed706e00fd76900386dbc0d46156c54cdcffa343b7276d49df24651"),
    "baseline": (Path("outputs/b772_multiconformer_orca/etso4_acceptance_20261210"),
                 "330da91c033650f0f039a13f87a69b8095d86f21d216c0fe5b82878d83a82fe3"),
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
    protocol["schema"] = "b773.expanded_common_cohort_protocol/v1"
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


def validated(root, prepared, expected_protocol_sha):
    require(expected_protocol_sha is not None, "An externally reviewed protocol SHA is required")
    raw_protocol = (prepared / "protocol.json").read_bytes()
    require(digest(raw_protocol) == expected_protocol_sha, "Protocol hash mismatch")
    protocol = json.loads(raw_protocol)
    raw_data = (prepared / "prepared.json").read_bytes()
    require(digest(raw_data) == protocol["prepared_sha256"], "Prepared input hash mismatch")
    data = json.loads(raw_data)
    for path, sha in data["source_hashes"].items():
        require(digest(Path(path).read_bytes()) == sha, f"Source hash mismatch: {path}")
    require(protocol["alpha_grid"] == list(old.ALPHAS) and protocol["noise_seeds"] == list(old.NOISE_SEEDS)
            and protocol["columns"] == data["columns"], "Operational protocol differs")
    require(digest((root / "scripts/b773_corrected_transfer/run_common_cohort.py").read_bytes()) == OLD_RUNNER_SHA,
            "Reviewed algorithm hash mismatch")
    return protocol, data


# Exact reviewed helpers; no legacy globals are reassigned.
from run_common_cohort import (
    ADDED,
    LEDGER,
    NOISE_SEEDS,
    Chem,
    baseline,
    contrast,
    electronic_values,
    fit_nested,
    fold_definitions,
    load_csv,
    unique_by_identity,
)


def frozen_correction(root, rows, data):
    core_path = root / "outputs/b700/orca_r2scan3c_opt_model.csv"
    core = unique_by_identity(baseline.load_csv(core_path), "CORE239")
    require(len(core) == 239 and set(core).isdisjoint(r["inchikey"] for r in rows), "Frozen training/test identity drift")
    structures = unique_by_identity(baseline.load_csv(root / "outputs/b740_expansion/molecule_expansion/new_molecule_structures.csv"), "structures")
    archive = {r["inchikey"]: r for r in load_csv(root / "outputs/b751_transfer/paired_predictions.csv")}
    train, test = [], []
    for row in core.values():
        f = baseline.rdkit_features(row["smiles"])
        electronic = electronic_values(row, core=True)
        require(f is not None and electronic is not None, "Frozen train feature failure")
        train.append([f[k] for k in baseline.FEATURES] + electronic)
    keys = list(dict.fromkeys(r["inchikey"] for r in rows))
    historical = {r["inchikey"]: r for r in load_csv(LEDGER)}
    for key in keys:
        structure = structures[key]
        require(Chem.MolToInchiKey(Chem.MolFromSmiles(structure["smiles"])) == key, "Legacy test graph mismatch")
        f = baseline.rdkit_features(structure["smiles"])
        require(f is not None, "Frozen test structural feature failure")
        test.append([f[k] for k in baseline.FEATURES])
    xstruct = np.array(test)
    old = np.array([[float(historical[k]["dipole_D"]), float(historical[k]["polarizability_au"])] for k in keys])
    corrected = np.array([[float(data["corrected_features"][k]["A2_dipole_D"]),
                           float(data["corrected_features"][k]["alpha_iso_au"])] for k in keys])
    # Use unrounded printed dipoles from the reviewed stationary properties.
    admitted = json.loads((root / data["admission_relative"]).read_bytes())
    for i, key in enumerate(keys):
        rep = admitted["representative_sources"][key]["log"]
        from postprocess_orca import parse_output
        corrected[i, 0] = parse_output(Path(rep))["dipole_magnitude_D"]
    train = np.array(train)
    target = np.array([float(r["epsilon"]) for r in core.values()])
    predictions, model_state, drift = {}, {}, {}
    for name, n, legacy_arm in (("STRUCTURAL", 0, "A"), ("MU", 1, "B"), ("MU_ALPHA", 2, "D")):
        xtrain = train[:, :len(baseline.FEATURES) + n]
        a = np.hstack([xstruct, old[:, :n]])
        b = np.hstack([xstruct, corrected[:, :n]])
        center, scale = xtrain.mean(axis=0), xtrain.std(axis=0)
        scale[scale == 0] = 1.
        z = np.column_stack([np.ones(len(xtrain)), (xtrain - center) / scale])
        penalty = np.eye(z.shape[1]); penalty[0, 0] = 0.
        coefficients = np.linalg.solve(z.T @ z + penalty, z.T @ target)
        pa = np.column_stack([np.ones(len(a)), (a - center) / scale]) @ coefficients
        pb = np.column_stack([np.ones(len(b)), (b - center) / scale]) @ coefficients
        difference = max(abs(pa[i] - float(archive[k][f"prediction_{legacy_arm}"])) for i, k in enumerate(keys))
        drift[name] = float(difference)
        model_state[name] = {"training_mean": center.tolist(), "training_scale": scale.tolist(), "coefficients": coefficients.tolist()}
        lookup = {key: i for i, key in enumerate(keys)}
        predictions[name + "_HISTORICAL"] = np.array([pa[lookup[r["inchikey"]]] for r in rows])
        predictions[name + "_CORRECTED"] = np.array([pb[lookup[r["inchikey"]]] for r in rows])
    if max(drift.values()) > 2e-6:
        return {"status": "NOT_REPRODUCED_FROZEN_MODEL", "historical_prediction_max_abs_drift": drift,
                "scope": "No corrected-model effect reported because historical predictions did not reproduce."}
    return {"status": "EXPLORATORY_FIXED_CORE239_DESCRIPTOR_REPLACEMENT",
            "historical_prediction_max_abs_drift": drift, "training_count": 239, "model_state": model_state,
            "predictions": {k: v.tolist() for k, v in predictions.items()},
            "comparisons": {name: contrast(rows, predictions[name + "_HISTORICAL"], predictions[name + "_CORRECTED"])
                            for name in ("MU", "MU_ALPHA")},
            "scope": "Same fixed neutral-trained coefficients and structural vectors, replace only reviewed dipole/alpha. Reviewed available salts; not seven-arm ionic refits, no training A3/A5 features and no full-project H1 verdict."}

def evaluate(root, prepared, output, expected_protocol_sha=None):
    root, prepared, output = map(Path, (root, prepared, output))
    require(not output.exists(), "Results must be a new immutable directory")
    _protocol, data = validated(root, prepared, expected_protocol_sha)
    protocol_raw = (prepared / "protocol.json").read_bytes()
    rows = data["rows"]
    y = np.array([float(r["value"]) for r in rows])
    matrices = {arm: np.array([[r["numeric"][c] for c in cols] for r in rows]) for arm, cols in data["columns"].items()}
    predictions, fold_rows = {}, []
    for split, held, train, test in fold_definitions(rows):
        values = predictions.setdefault(split, {arm: np.full(len(rows), np.nan) for arm in matrices})
        train_salts = [rows[i]["inchikey"] for i in train]
        fold = {"split": split, "held_out": held, "train_measurement_ids": [rows[i]["measurement_id"] for i in train],
                "test_measurement_ids": [rows[i]["measurement_id"] for i in test],
                "train_salts": sorted(set(train_salts)), "test_salts": sorted({rows[i]["inchikey"] for i in test}),
                "known_test_salts": sorted(set(train_salts) & {rows[i]["inchikey"] for i in test}),
                "status": "EVALUATED" if len(set(train_salts)) >= 2 else "NOT_TESTABLE_TRAIN_LT2_SALTS", "fits": {}}
        fold_rows.append(fold)
        if len(set(train_salts)) < 2:
            continue
        for arm, matrix in matrices.items():
            pred, fit = fit_nested(matrix[train], y[train], matrix[test], train_salts)
            values[arm][test] = pred
            fold["fits"][arm] = fit
    summaries = {}
    pairs = [("A0", a) for a in ADDED if a != "A0"] + [("A1", "A2"), ("A1", "A3")]
    pairs += [(f"A0_NOISE_{s}", "A6") for s in NOISE_SEEDS]
    for split, values in predictions.items():
        summaries[split] = {f"{candidate}_minus_{ref}": contrast(rows, values[ref], values[candidate]) for ref, candidate in pairs}
    frozen = frozen_correction(root, rows, data)
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in data["source_hashes"].items()), "Source drift during evaluation")
    result = {"schema": "b773.expanded_common_cohort_evaluation/v1", "status": "PENDING_INDEPENDENT_REVIEW",
              "scope": "EXPLORATORY_REVIEWED_PARTIAL_COMMON_COHORT", "protocol_sha256": digest(protocol_raw),
              "coverage": {"measurements": len(rows), "salts": len({r["inchikey"] for r in rows}),
                           "dois": len({r["doi"] for r in rows}), "source_clusters": len({r["source_cluster"] for r in rows}),
                           "teams": len({r["team_id"] for r in rows}), "cation_families": len({r["cation_family"] for r in rows}),
                           "historical_eligible_rows": data["historical_eligible_rows"], "historical_eligible_salts": data["historical_eligible_salts"],
                           "input_measurements": data["input_measurements"]},
              "feature_counts": {a: x.shape[1] for a, x in matrices.items()},
              "constant_features": {a: [c for c, col in zip(data["columns"][a], x.T, strict=True) if np.ptp(col) == 0] for a, x in matrices.items()},
              "fold_statuses": dict(Counter(f["status"] for f in fold_rows)), "comparisons": summaries,
              "frozen_neutral": frozen, "exclusion_counts": dict(Counter(r["reason"] for r in data["exclusions"])),
              "claim_status": "EXPLORATORY_ONLY_NO_FULL_H1_OR_PROJECT_COMPLETION", "source_hashes": data["source_hashes"]}
    output.mkdir(parents=True)
    write_json(output / "summary.json", result)
    write_json(output / "folds.json", fold_rows)
    write_json(output / "predictions.json", {split: {arm: [float(v) if np.isfinite(v) else None for v in arr] for arm, arr in values.items()} for split, values in predictions.items()})
    write_json(output / "measurement_order.json", [{k: r[k] for k in ("measurement_id", "inchikey", "doi", "source_cluster", "team_id", "value")} for r in rows])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "evaluate"))
    parser.add_argument("--package", choices=tuple(PACKAGES), default="expanded")
    parser.add_argument("--prepared", type=Path)
    parser.add_argument("--protocol-sha256")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.action == "prepare":
        result = prepare(ROOT, args.output, args.package)
        print(json.dumps({"status": result["status"], "prepared_sha256": result["prepared_sha256"]}))
    else:
        require(args.prepared is not None, "--prepared required")
        result = evaluate(ROOT, args.prepared, args.output, args.protocol_sha256)
        print(json.dumps({"coverage": result["coverage"], "fold_statuses": result["fold_statuses"]}))
