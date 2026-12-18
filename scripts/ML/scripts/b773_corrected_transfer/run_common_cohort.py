"""Freeze and evaluate the reviewed four-salt A0-A6 common cohort.

The prepare/evaluate separation pins operational details before any predictions.
All results are partial-cohort diagnostics, never a full-project success verdict.
"""
import argparse
import hashlib
import json
import sys
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import sklearn
from rdkit import Chem, rdBase
from run_a0_a1 import IDENT, L0_KEYS, LABELS, LEDGER, cohort, load_csv
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
PACKAGE = Path("outputs/b772_multiconformer_orca/etso4_acceptance_20261210")
sys.path.insert(0, str(ROOT / "scripts/b740_expansion"))
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
from run_electronic_transfer import baseline, electronic_values, unique_by_identity

ALPHAS = (.1, 1., 10., 100.)
NOISE_SEEDS = (7730, 7731, 7732, 7733, 7734)
ADDED = {
    "A0": [], "A1": ["historical_dipole_D", "historical_alpha_au"],
    "A2": ["A2_dipole_D"],
    "A3": ["A3_dipole_min", "A3_dipole_max", "A3_dipole_mean", "A3_dipole_sigma"],
    "A4": ["alpha_iso_au", "alpha_anisotropy_au"],
    "A5": ["A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count"],
    "A6": ["A2_dipole_D", "alpha_iso_au", "alpha_anisotropy_au",
           "A5_COM_A", "A5_nearest_contact_A", "A5_hbond_proxy_count"],
}


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n")


def noise(salt, seed):
    key = int.from_bytes(hashlib.sha256(f"b773-noise-v1|{seed}|{salt}".encode()).digest()[:8], "little")
    return np.random.default_rng(key).normal(size=6).tolist()


def prepare(root, output):
    root, output = Path(root), Path(output)
    require(not output.exists(), "Preparation must be a new immutable directory")
    sources = {}

    def read(path, expected=None, lf=False):
        path = Path(path).resolve()
        raw = path.read_bytes()
        require(expected is None or digest(raw) == expected
                or (lf and digest(raw.replace(b"\r\n", b"\n")) == expected),
                f"Source hash mismatch: {path}")
        sources[str(path)] = digest(raw)
        return raw

    frozen = json.loads(read(root / PACKAGE / "ARTIFACT_SHA256.json"))
    for item in frozen["files"]:
        read(item["path"], item["sha256"])
    review = json.loads(read(root / PACKAGE / "independent_review.json"))
    require(review["verdict"] == "NO_CRITICAL_OR_IMPORTANT_FINDINGS"
            and (review["accepted_starts"], review["unique_minima"], review["salt_count"]) == (15, 12, 4),
            "Reviewed admission missing")
    for name, sha in review["package_hashes"].items():
        read(root / PACKAGE / "candidate_v2" / name, sha)
    admission = json.loads(read(root / PACKAGE / "candidate_v2/acceptance.json"))
    for path, sha in admission["source_hashes"].items():
        read(path, sha)
    for path in (LABELS, IDENT, LEDGER, Path(__file__), Path(__file__).with_name("run_a0_a1.py"),
                 root / "scripts/b762_ionic_transfer/evaluate.py",
                 root / "scripts/b740_expansion/run_electronic_transfer.py",
                 root / "scripts/b740_expansion/run_new_molecule_transfer.py",
                 root / "outputs/b773_corrected_transfer/A0_A6_PREREGISTRATION.md",
                 root / "outputs/b773_corrected_transfer/PROTOCOL_CLARIFICATIONS.md"):
        read(path)
    features = {r["inchikey"]: r for r in admission["feature_rows"]}
    all_rows, exclusions = cohort(load_csv(LABELS), load_csv(IDENT), load_csv(LEDGER))
    approved = {r["measurement_id"]: r for r in load_csv(root / PACKAGE / "candidate_v2/labels.csv")}
    selected = []
    for row in all_rows:
        if row["inchikey"] not in features:
            exclusions.append({"measurement_id": row["measurement_id"], "doi": row["doi"],
                               "reason": "NO_COMPLETE_REVIEWED_CORRECTED_FEATURES"})
            continue
        require(row["measurement_id"] in approved, "New unreviewed measurement joined")
        prior_label = approved[row["measurement_id"]]
        for field in ("value", "doi", "experiment_id", "team_id", "T_K", "inchikey"):
            require(row[field] == prior_label[field], f"Reviewed label changed: {field}")
        require(all(row[k] for k in ("cation_family", "anion_family", "source_cluster", "experiment_id")),
                "Missing grouping metadata")
        numeric = dict(zip(["X0_" + k for k in L0_KEYS], row["features"][:len(L0_KEYS)], strict=True))
        numeric.update(historical_dipole_D=row["features"][-2], historical_alpha_au=row["features"][-1])
        numeric.update({k: float(features[row["inchikey"]][k]) for cols in ADDED.values()
                        for k in cols if not k.startswith("historical_")})
        require(features[row["inchikey"]]["n_unique_minima"] >= 2, "A3 lacks independent minima")
        for seed in NOISE_SEEDS:
            numeric.update({f"noise_{seed}_{i}": v for i, v in enumerate(noise(row["inchikey"], seed))})
        require(np.isfinite(list(numeric.values())).all(), "Nonfinite arm input")
        selected.append({**{k: v for k, v in row.items() if k != "features"}, "numeric": numeric})
    require(len({r["measurement_id"] for r in selected}) == len(selected) == len(approved) == 9
            and len({r["inchikey"] for r in selected}) == 4, "Common cohort differs")
    base = ["X0_" + k for k in L0_KEYS]
    columns = {arm: base + added for arm, added in ADDED.items()}
    columns.update({f"A0_NOISE_{seed}": base + [f"noise_{seed}_{i}" for i in range(6)] for seed in NOISE_SEEDS})
    # Freeze the separate legacy CORE239 experiment and its reconstruction check.
    legacy_dir = root / "outputs/b751_transfer"
    legacy = json.loads(read(legacy_dir / "summary.json"))
    core = root / "outputs/b700/orca_r2scan3c_opt_model.csv"
    structures = root / "outputs/b740_expansion/molecule_expansion/new_molecule_structures.csv"
    for path in (core, structures):
        expected = legacy["source_sha256"][path.relative_to(root).as_posix()]
        read(path, expected, lf=True)
    read(legacy_dir / "paired_predictions.csv")
    data = {"rows": selected, "exclusions": exclusions,
            "input_measurements": len(load_csv(LABELS)), "historical_eligible_rows": len(all_rows),
            "historical_eligible_salts": len({r["inchikey"] for r in all_rows}),
            "columns": columns, "corrected_features": features, "source_hashes": sources}
    protocol = {
        "schema": "b773.common_cohort_protocol/v1", "prepared_at_utc": datetime.now(UTC).isoformat(),
        "status": "LOCKED_BEFORE_PREDICTIONS", "columns": columns, "alpha_grid": list(ALPHAS),
        "noise_seeds": list(NOISE_SEEDS), "noise_definition": "Six iid N(0,1) covariates keyed by canonical salt and seed; repeated measurements share vector. All five controls reported, no best-seed selection.",
        "primary": "Leave canonical salt out; inner GroupKFold by salt, up to4folds; StandardScaler inside pipeline fitted only on inner training data; same alpha grid for all arms.",
        "minimum_outer_training_salts": 2,
        "robustness": ["LEAVE_SOURCE_OUT", "LEAVE_SOURCE_OUT_NOVEL_SALT", "LEAVE_TEAM_OUT", "LEAVE_TEAM_OUT_NOVEL_SALT", "LEAVE_CATION_FAMILY_OUT", "LEAVE_ANION_FAMILY_OUT"],
        "weights_and_intervals": "Primary row-weighted MAE with paired salt and source whole-cluster prediction-fixed2000 bootstrap95% CI. Also salt-equal MAE with salt bootstrap and source-equal/within-source-salt-equal MAE with source bootstrap. CI omitted below3clusters. No unmatched-weight CI attached to alternate metrics.",
        "bootstrap_seed": 773, "bootstrap_replicates": 2000,
        "clarifications": {"A4": "Isotropic alpha and anisotropy of the lowest corrected electronic-energy accepted minimum; not ensemble alpha mean.",
                           "A5": "Frozen conventional heteroatom-donor geometric proxy; zero is no matching triple, not proof of no physical hydrogen bonding. One feature is constant in this cohort.",
                           "A1": "Quarantined historical damaged geometry descriptors used only for paired diagnostic.",
                           "scope": "4salt partial availability-selected cohort, not the full preplanned repaired cohort. No confirmatory gain, absence-of-information, or project-completion verdict permitted."},
        "contrasts": "All A1-A6 vsA0; A2/A3 vsA1; A6 vs each of five equal-dimension controls. Delta=MAE(candidate)-MAE(reference). Negative improves; practical threshold<-1 and sourceCIupper<0 are exploratory only.",
        "frozen_neutral": "Separate CORE239-only fixed Ridge alpha1 historical X0+mu and X0+mu+alpha models. Reconstruct historical paired predictions within2e-6 before reporting corrected descriptor replacement; fit coefficients once per model. All9 labels external to training, no test-label tuning. A3/A5 training covariates absent, so no neutral-trained seven-arm claim.",
        "versions": {"python": sys.version, "numpy": np.__version__, "sklearn": sklearn.__version__, "rdkit": rdBase.rdkitVersion},
    }
    require(all(digest(Path(p).read_bytes()) == sha for p, sha in sources.items()), "Source drift during preparation")
    output.mkdir(parents=True)
    write_json(output / "prepared.json", data)
    protocol["prepared_sha256"] = digest((output / "prepared.json").read_bytes())
    write_json(output / "protocol.json", protocol)
    return protocol


def fold_definitions(rows):
    axes = [("LEAVE_SALT_OUT", "inchikey"), ("LEAVE_SOURCE_OUT", "source_cluster"),
            ("LEAVE_SOURCE_OUT_NOVEL_SALT", "source_cluster"), ("LEAVE_TEAM_OUT", "team_id"),
            ("LEAVE_TEAM_OUT_NOVEL_SALT", "team_id"),
            ("LEAVE_CATION_FAMILY_OUT", "cation_family"), ("LEAVE_ANION_FAMILY_OUT", "anion_family")]
    for split, axis in axes:
        for group in sorted({r[axis] for r in rows}):
            test = [i for i, r in enumerate(rows) if r[axis] == group]
            events = {rows[i]["experiment_id"] for i in test}
            salts = {rows[i]["inchikey"] for i in test}
            train = [i for i, r in enumerate(rows) if r[axis] != group and r["experiment_id"] not in events
                     and ("NOVEL_SALT" not in split or r["inchikey"] not in salts)]
            yield split, group, train, test


def fit_nested(xtrain, ytrain, xtest, salts):
    require(len(set(salts)) >= 2, "Insufficient training salts")
    search = GridSearchCV(make_pipeline(StandardScaler(), Ridge()), {"ridge__alpha": list(ALPHAS)},
                          cv=GroupKFold(n_splits=min(4, len(set(salts)))), scoring="neg_mean_absolute_error")
    search.fit(xtrain, ytrain, groups=np.asarray(salts))
    return search.predict(xtest), {"alpha": float(search.best_params_["ridge__alpha"]),
                                  "inner_folds": min(4, len(set(salts))),
                                  "candidate_inner_mae": (-search.cv_results_["mean_test_score"]).tolist()}


def unit_means(values, groups):
    return {g: float(np.mean([v for v, k in zip(values, groups, strict=True) if k == g])) for g in sorted(set(groups))}


def bootstrap_ci(delta, rows, axis, *, equal_units=False):
    groups = [r[axis] for r in rows]
    levels = sorted(set(groups))
    if len(levels) < 3:
        return None
    sums = np.array([sum(v for v, g in zip(delta, groups, strict=True) if g == k) for k in levels])
    counts = np.array([groups.count(k) for k in levels])
    if equal_units:
        sums, counts = sums / counts, np.ones(len(levels))
    draws = np.random.default_rng(773).integers(0, len(levels), size=(2000, len(levels)))
    boot = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
    return np.quantile(boot, [.025, .975]).tolist()


def contrast(rows, ref, candidate):
    keep = np.isfinite(ref) & np.isfinite(candidate)
    paired = [r for r, k in zip(rows, keep, strict=True) if k]
    if not paired:
        return {"status": "NOT_TESTABLE", "requested_rows": len(rows), "evaluated_rows": 0}
    y = np.array([float(r["value"]) for r in paired])
    errors = [np.abs(ref[keep] - y), np.abs(candidate[keep] - y)]
    delta = errors[1] - errors[0]
    salts = [r["inchikey"] for r in paired]
    source = [r["source_cluster"] for r in paired]
    salt_units = [unit_means(e, salts) for e in errors]
    source_units = []
    for e in errors:
        block = unit_means(e, list(zip(source, salts, strict=True)))
        source_units.append(unit_means(list(block.values()), [k[0] for k in block]))
    salt_delta = np.array([salt_units[1][s] - salt_units[0][s] for s in sorted(salt_units[0])])
    source_delta = np.array([source_units[1][s] - source_units[0][s] for s in sorted(source_units[0])])
    salt_rows = [{"inchikey": s} for s in sorted(salt_units[0])]
    source_rows = [{"source_cluster": s} for s in sorted(source_units[0])]
    primary = {"mae_reference": float(errors[0].mean()), "mae_candidate": float(errors[1].mean()),
               "delta": float(delta.mean()), "salt_ci95": bootstrap_ci(delta, paired, "inchikey"),
               "source_ci95": bootstrap_ci(delta, paired, "source_cluster")}
    return {"status": "EXPLORATORY_PARTIAL_COMMON_COHORT", "requested_rows": len(rows),
            "evaluated_rows": len(paired), "salts": len(set(salts)), "source_clusters": len(set(source)),
            "row_weighted": primary,
            "salt_equal": {"mae_reference": float(np.mean(list(salt_units[0].values()))),
                           "mae_candidate": float(np.mean(list(salt_units[1].values()))),
                           "delta": float(salt_delta.mean()),
                           "salt_ci95": bootstrap_ci(salt_delta, salt_rows, "inchikey", equal_units=True)},
            "source_equal_within_salt_equal": {"mae_reference": float(np.mean(list(source_units[0].values()))),
                                               "mae_candidate": float(np.mean(list(source_units[1].values()))),
                                               "delta": float(source_delta.mean()),
                                               "source_ci95": bootstrap_ci(source_delta, source_rows, "source_cluster", equal_units=True)},
            "exploratory_threshold_crossed": primary["delta"] < -1. and primary["source_ci95"] is not None
            and primary["source_ci95"][1] < 0,
            "verdict": "NO_CONFIRMATORY_INFERENCE_SMALL_PARTIAL_COHORT",
            "interval_scope": "Fixed-prediction whole-cluster resampling, no refit/parameter/experiment uncertainty; CI absent when<3clusters."}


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
    admitted = json.loads((root / PACKAGE / "candidate_v2/acceptance.json").read_bytes())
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
            "scope": "Same fixed neutral-trained coefficients and structural vectors, replace only reviewed dipole/alpha. Four available salts; not seven-arm ionic refits, no training A3/A5 features and no full-project H1 verdict."}


def evaluate(root, prepared, output):
    root, prepared, output = map(Path, (root, prepared, output))
    require(not output.exists(), "Results must be a new immutable directory")
    protocol_raw = (prepared / "protocol.json").read_bytes()
    protocol = json.loads(protocol_raw)
    raw = (prepared / "prepared.json").read_bytes()
    require(digest(raw) == protocol["prepared_sha256"], "Prepared input hash mismatch")
    data = json.loads(raw)
    for path, sha in data["source_hashes"].items():
        require(digest(Path(path).read_bytes()) == sha, f"Source hash mismatch: {path}")
    require(protocol["alpha_grid"] == list(ALPHAS) and protocol["noise_seeds"] == list(NOISE_SEEDS)
            and protocol["columns"] == data["columns"], "Operational protocol differs")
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
    result = {"schema": "b773.common_cohort_evaluation/v1", "status": "PENDING_INDEPENDENT_REVIEW",
              "scope": "EXPLORATORY_FOUR_SALT_PARTIAL_COMMON_COHORT", "protocol_sha256": digest(protocol_raw),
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
    parser.add_argument("--prepared", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.action == "prepare":
        result = prepare(ROOT, args.output)
        print(json.dumps({"status": result["status"], "prepared_sha256": result["prepared_sha256"]}))
    else:
        require(args.prepared is not None, "--prepared required")
        result = evaluate(ROOT, args.prepared, args.output)
        print(json.dumps({"coverage": result["coverage"], "fold_statuses": result["fold_statuses"], "frozen_neutral_status": result["frozen_neutral"]["status"]}))
