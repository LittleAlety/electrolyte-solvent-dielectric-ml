"""B762 frozen-arm transfer on admitted primary pure ionic-liquid measurements."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUTPUT = ROOT / "outputs/b762_ionic_transfer"
PRIMARY_ENDPOINT = ("pure_ionic_liquid", "EPS_RELAX_0")
METADATA = {
    "measurement_id",
    "experiment_id",
    "doi",
    "team_id",
    "salt_id",
    "cation_family",
    "anion_family",
}
LEAKY = re.compile(
    r"eps|permittivity|dielectric|target|label|residu|conductiv|"
    r"relax|water|temperature|viscos|density|g_app|lippert|optical|freq|doi|team",
    re.IGNORECASE,
)


def doi_key(value):
    """Remove equivalent DOI prefixes and case from the cluster identity."""
    return re.sub(
        r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", value.strip(), flags=re.IGNORECASE
    ).lower()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        return reader.fieldnames or [], list(reader)


def source_components(rows):
    """Join DOIs which reuse an underlying experimental event."""
    parents = {}

    def find(key):
        current = parents.setdefault(key, key)
        while current != parents[current]:
            current = parents[current]
        return current

    for row in rows:
        experiment, doi = find(("event", row["experiment_id"])), find(("doi", row["doi"]))
        if experiment != doi:
            parents[max(experiment, doi)] = min(experiment, doi)
    groups = defaultdict(list)
    for row in rows:
        groups[find(("doi", row["doi"]))].append(row["doi"])
    canonical = {group: "+".join(sorted(set(dois))) for group, dois in groups.items()}
    return [canonical[find(("doi", row["doi"]))] for row in rows]


def arm_columns(headers, mode="primary"):
    arms = {
        arm: [field for field in headers if field.startswith(arm.lower() + "_")]
        for arm in ("M0", "M1")
    }
    if mode == "graph_vs_additive_11":
        suffixes = [field.removeprefix("m0_graph_") for field in arms["M0"]]
        arms["M1"] = ["add_" + suffix for suffix in suffixes]
    if mode == "graph_vs_split_12":
        physicochemical = ("heavy_atom_count", "hbd", "hba", "tpsa_A2", "n_rings", "mw")
        arms["M0"].remove("m0_molecular_volume_A3")
        arms["M1"] = [f"m1_{role}_{name}" for role in ("cat", "an") for name in physicochemical]
    for field in (*arms["M0"], *arms["M1"]):
        if field not in headers:
            raise ValueError(f"Missing descriptor for {mode}: {field}")
    # Status is metadata, with a prefixed spelling used by the feature generator.
    arms["M1"] = [field for field in arms["M1"] if field != "m1_status"]
    for fields in arms.values():
        for field in fields:
            if LEAKY.search(field):
                raise ValueError(f"Leakage or liquid-state column forbidden in M0/M1: {field}")
    return arms


def matrix(rows, columns):
    return np.asarray([[float(row[column]) for column in columns] for row in rows], dtype=float)


def index_features(rows):
    id_keys, ik_keys = {}, {}
    for row in rows:
        for field, index in (("salt_id", id_keys), ("inchikey", ik_keys)):
            key = row.get(field, "").strip()
            if not key:
                continue
            if key in index:
                previous = index[key]
                compared = {
                    name
                    for name in row
                    if name.startswith(("m0_", "m1_", "add_"))
                    or name in {"salt_id", "cation_family", "anion_family"}
                }
                if any(row.get(name) != previous.get(name) for name in compared):
                    raise ValueError(f"Conflicting feature rows for {field}={key}")
                continue
            index[key] = row
    return id_keys, ik_keys


def common_cohort(measurements, feature_rows, arms, temperature_center, tolerance):
    by_salt, by_inchikey = index_features(feature_rows)
    admitted, paired, excluded, lineage = [], [], [], []
    seen = set()
    for line, raw in enumerate(measurements, 2):
        row = dict(raw)
        identifier = row.get("measurement_id", "").strip()
        if identifier:
            if identifier in seen:
                raise ValueError(f"Duplicate measurement_id: {identifier}")
            seen.add(identifier)
        doi, event = doi_key(row.get("doi", "")), row.get("experiment_id", "").strip()
        if doi and event:
            lineage.append({"doi": doi, "experiment_id": event})
        if (row.get("system_type"), row.get("endpoint_id")) != PRIMARY_ENDPOINT:
            excluded.append(
                {"measurement_id": identifier, "csv_line": line, "reason": "NONPRIMARY_ENDPOINT"}
            )
            continue
        row["doi"] = doi
        for name in METADATA - {"doi"}:
            row[name] = row.get(name, "").strip()
        # Canonical stable structure identity takes precedence over a historical InChIKey bridge.
        sid = row["salt_id"]
        ik = (row.get("inchikey") or row.get("frozen_inchikey") or "").strip()
        feature = by_salt.get(sid) or by_inchikey.get(ik) or by_inchikey.get(sid)
        if feature is not None:
            canonical_salt = feature.get("salt_id", "").strip()
            if sid and canonical_salt and sid not in (canonical_salt, feature.get("inchikey", "")):
                raise ValueError(f"Conflicting salt_id and InChIKey bridge at CSV row {line}")
            row["salt_id"] = canonical_salt or sid
            for family in ("cation_family", "anion_family"):
                fv = feature.get(family, "").strip()
                if row[family] and fv and row[family] != fv:
                    row["source_" + family] = row[family]
                row[family] = fv or row[family]
        families = {"cation_family", "anion_family"}
        missing = sorted(name for name in METADATA - families if not row[name])
        if missing:
            excluded.append(
                {
                    "measurement_id": identifier,
                    "csv_line": line,
                    "reason": "MISSING_PROVENANCE_OR_IDENTITY",
                    "fields": missing,
                }
            )
            continue
        try:
            row["value"] = float(row["value"])
            temperature = float(row.get("temperature_K") or row.get("T_K") or "")
            if (
                not math.isfinite(row["value"])
                or row["value"] <= 0
                or not math.isfinite(temperature)
            ):
                raise ValueError
        except (KeyError, TypeError, ValueError):
            excluded.append(
                {"measurement_id": identifier, "csv_line": line, "reason": "INVALID_VALUE_OR_T"}
            )
            continue
        if abs(temperature - temperature_center) > tolerance + 1e-9:
            excluded.append(
                {"measurement_id": identifier, "csv_line": line, "reason": "OUTSIDE_TEMP_WINDOW"}
            )
            continue
        admitted.append(row)
        missing_families = sorted(f for f in families if not row[f])
        if missing_families:
            excluded.append(
                {
                    "measurement_id": identifier,
                    "csv_line": line,
                    "reason": "MISSING_STRUCTURAL_FAMILY",
                    "fields": missing_families,
                }
            )
            continue
        if not all(arms.values()) or feature is None and feature_rows:
            excluded.append(
                {
                    "measurement_id": identifier,
                    "csv_line": line,
                    "reason": "FEATURE_SET_UNAVAILABLE",
                }
            )
            continue
        if feature is not None:
            row = {**row, **{f: feature.get(f, "") for fields in arms.values() for f in fields}}
        try:
            if not all(np.isfinite(matrix([row], cols)).all() for cols in arms.values()):
                raise ValueError
        except (KeyError, TypeError, ValueError):
            excluded.append(
                {"measurement_id": identifier, "csv_line": line, "reason": "INCOMPLETE_M0_M1"}
            )
            continue
        paired.append(row)
    # A rejected endpoint, temperature or feature row can still bridge source lineage.
    mapping = {
        row["doi"]: cluster
        for row, cluster in zip(lineage, source_components(lineage), strict=True)
    }
    for row in admitted + paired:
        row["source_cluster"] = mapping[row["doi"]]
    return admitted, paired, excluded


def coverage(rows):
    return {
        "measurements": len(rows),
        **{
            name: len({r[key] for r in rows if r[key]})
            for name, key in (
                ("dois", "doi"),
                ("experiments", "experiment_id"),
                ("teams", "team_id"),
                ("salts", "salt_id"),
                ("cation_families", "cation_family"),
                ("anion_families", "anion_family"),
                ("source_clusters", "source_cluster"),
            )
        },
    }


def gates(counts):
    exploratory = (
        min(counts["dois"], counts["source_clusters"]) >= 3
        and min(counts["cation_families"], counts["anion_families"]) >= 2
    )
    if not exploratory:
        return "NOT_TESTABLE"
    if counts["source_clusters"] >= 8 and counts["teams"] >= 3:
        return "CONFIRMATORY_CANDIDATE"
    return "EXPLORATORY"


def blocked_train(rows, test, *, novel=False, blocked_axis=None, key=None):
    events = {row["experiment_id"] for row in test}
    salts = {row["salt_id"] for row in test} if novel else set()
    return [
        row
        for row in rows
        if row["experiment_id"] not in events
        and row["salt_id"] not in salts
        and (blocked_axis is None or row[blocked_axis] != key)
    ]


def fold_definitions(rows):
    by_group = defaultdict(list)
    for row in rows:
        by_group[row["source_cluster"]].append(row)
    groups = sorted(by_group)
    k = min(5, len(groups))
    if k >= 2:
        # Deterministic greedy balancing by group count, then current measurement count.
        bins = [[] for _ in range(k)]
        for group in sorted(groups, key=lambda g: (-len(by_group[g]), g)):
            smallest = min(bins, key=lambda b: sum(len(by_group[g]) for g in b))
            smallest.append(group)
        for i, selected in enumerate(bins, 1):
            test = [r for g in selected for r in by_group[g]]
            train = [r for g in groups if g not in selected for r in by_group[g]]
            yield "DOI_GROUPED_CV", str(i), train, test
    for group in groups:
        test = by_group[group]
        train = [r for g in groups if g != group for r in by_group[g]]
        yield "LEAVE_SOURCE_OUT", group, train, test
        yield "LEAVE_SOURCE_OUT_NOVEL_SALT", group, blocked_train(train, test, novel=True), test
    for axis in ("cation_family", "anion_family"):
        for family in sorted({r[axis] for r in rows}):
            test = [r for r in rows if r[axis] == family]
            train = blocked_train(rows, test, blocked_axis=axis, key=family, novel=True)
            family_split = "LEAVE_" + axis.upper() + "_OUT"
            yield family_split, family, train, test
            for group in sorted({r["source_cluster"] for r in test}):
                group_test = [r for r in test if r["source_cluster"] == group]
                group_train = [r for r in train if r["source_cluster"] != group]
                yield (
                    family_split + "_AND_SOURCE_OUT",
                    family + "|" + group,
                    group_train,
                    group_test,
                )


def fit_arm(train, test, columns):
    x_train, x_test = matrix(train, columns), matrix(test, columns)
    scaler = StandardScaler().fit(x_train)
    z_train, z_test = scaler.transform(x_train), scaler.transform(x_test)
    fit = Ridge(alpha=1.0).fit(z_train, [r["value"] for r in train])
    prediction = fit.predict(z_test)
    # For structure arms each canonical salt has one vector. Thresholds use only training salts.
    _, first = np.unique([r["salt_id"] for r in train], return_index=True)
    structures = z_train[first]
    distance_unit = math.sqrt(z_train.shape[1])
    pair_distances = np.linalg.norm(structures[:, None] - structures[None, :], axis=-1)
    np.fill_diagonal(pair_distances, np.inf)
    threshold = float(np.quantile(pair_distances.min(axis=1) / distance_unit, 0.95))
    distance = np.linalg.norm(z_test[:, None] - structures[None, :], axis=-1).min(axis=1)
    return prediction, distance / distance_unit, threshold


def evaluate(rows, arms):
    folds, predictions = [], []
    for split, fold, train, test in fold_definitions(rows):
        train_salts = {r["salt_id"] for r in train}
        train_events = {r["experiment_id"] for r in train}
        if train_events.intersection(r["experiment_id"] for r in test):
            raise AssertionError("Experiment crossing outer split")
        source_split = split.startswith("DOI_") or "SOURCE_OUT" in split
        if source_split and {r["source_cluster"] for r in train}.intersection(
            r["source_cluster"] for r in test
        ):
            raise AssertionError("Source component crossing outer split")
        status = "EVALUATED" if len(train_salts) >= 2 else "NOT_TESTABLE_TRAIN_LT2_SALTS"
        fold_row = {
            "split": split,
            "fold": fold,
            "status": status,
            "train": coverage(train),
            "test": coverage(test),
            "train_measurement_ids": sorted(r["measurement_id"] for r in train),
            "test_measurement_ids": sorted(r["measurement_id"] for r in test),
        }
        folds.append(fold_row)
        if status != "EVALUATED":
            continue
        fits = {arm: fit_arm(train, test, columns) for arm, columns in arms.items()}
        fold_row["ad_threshold"] = {arm: float(fit[2]) for arm, fit in fits.items()}
        for i, row in enumerate(test):
            pred = {
                k: row[k]
                for k in (
                    "measurement_id",
                    "doi",
                    "team_id",
                    "source_cluster",
                    "salt_id",
                    "value",
                    "cation_family",
                    "anion_family",
                )
            }
            pred["split"], pred["fold"] = split, fold
            pred["known_salt"] = row["salt_id"] in train_salts
            for arm, (values, distances, threshold) in fits.items():
                pred[arm + "_prediction"] = float(values[i])
                pred[arm + "_ad_distance"] = float(distances[i])
                pred[arm + "_in_ad"] = bool(distances[i] <= threshold)
            predictions.append(pred)
    return folds, predictions


def bucket_means(rows, keys):
    buckets = defaultdict(list)
    for row in rows:
        y = row["value"]
        p0, p1 = row["M0_prediction"], row["M1_prediction"]
        buckets[tuple(row[k] for k in keys)].append(
            (abs(p0 - y), abs(p1 - y), p0 - y, p1 - y, (p0 - y) ** 2, (p1 - y) ** 2)
        )
    return {key: np.mean(values, axis=0) for key, values in sorted(buckets.items())}


def scores(means):
    m0, m1, b0, b1, s0, s1 = np.mean(list(means), axis=0)
    return {
        "M0_MAE": float(m0),
        "M1_MAE": float(m1),
        "delta_MAE_M0_minus_M1": float(m0 - m1),
        "M0_bias": float(b0),
        "M1_bias": float(b1),
        "M0_RMSE": math.sqrt(s0),
        "M1_RMSE": math.sqrt(s1),
    }


def cluster_interval(gains, seed, replicates):
    if len(gains) < 3:
        return None
    rng = np.random.default_rng(seed)
    sampled = rng.choice(gains, size=(replicates, len(gains)), replace=True).mean(axis=1)
    return list(map(float, np.quantile(sampled, (0.025, 0.975))))


def summarize(rows, seed=762, replicates=4000):
    if not rows:
        return {"predictions": 0}
    # Main: source component equal weighting, then salts equal within that component.
    source_salt = bucket_means(rows, ("source_cluster", "salt_id"))
    source = defaultdict(list)
    for (group, _), means in source_salt.items():
        source[group].append(means)
    source = {key: np.mean(values, axis=0) for key, values in source.items()}
    gains = {key: float(v[0] - v[1]) for key, v in source.items()}
    team_salt = bucket_means(rows, ("team_id", "salt_id"))
    teams = defaultdict(list)
    for (team, _), means in team_salt.items():
        teams[team].append(float(means[0] - means[1]))
    team_means = {k: float(np.mean(v)) for k, v in sorted(teams.items())}
    salt_means = bucket_means(rows, ("salt_id",))
    result = {
        "predictions": len(rows),
        "salt_count": len(salt_means),
        "raw_doi_count": len({row["doi"] for row in rows}),
        "source_component_count": len(source),
        "team_count": len(teams),
        "source_component_equal": scores(source.values()),
        "salt_equal": scores(salt_means.values()),
        "point_equal": scores(bucket_means(rows, ("measurement_id",)).values()),
        "paired_source_cluster_CI95": cluster_interval(list(gains.values()), seed, replicates),
        "paired_salt_cluster_CI95_sensitivity": cluster_interval(
            [v[0] - v[1] for v in salt_means.values()], seed, replicates
        ),
        "source_gains": gains,
        "leave_one_source_out_delta_sensitivity": {
            key: float(np.mean([v for k, v in gains.items() if k != key]))
            for key in gains
            if len(gains) > 1
        },
        "team_gain_sensitivity": team_means,
        "paired_team_cluster_CI95_sensitivity": cluster_interval(
            list(team_means.values()), seed, replicates
        ),
        "M0_ad_fraction": float(np.mean([r["M0_in_ad"] for r in rows])),
        "M1_ad_fraction": float(np.mean([r["M1_in_ad"] for r in rows])),
    }
    return result


def family_metrics(rows):
    result = {}
    for axis in ("cation_family", "anion_family"):
        groups = defaultdict(list)
        for row in rows:
            groups[row[axis]].append(row)
        result[axis] = {family: summarize(group) for family, group in sorted(groups.items())}
    return result


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect_report(
    measurements_path, features_path, output, center, tolerance, *, additional=(), mode="primary"
):
    m_fields, measures = read_csv(measurements_path) if measurements_path.is_file() else ([], [])
    f_fields, features = read_csv(features_path) if features_path.is_file() else (m_fields, [])
    feature_paths = (features_path, *additional)
    for path in additional:
        supplement_headers, supplement = read_csv(path)
        if arm_columns(f_fields, mode) != arm_columns(supplement_headers, mode):
            raise ValueError(f"Additional descriptor schema mismatch: {path}")
        features.extend(supplement)
    arms = arm_columns(f_fields, mode)
    admitted, paired, rejects = common_cohort(measures, features, arms, center, tolerance)
    counts, paired_counts = coverage(admitted), coverage(paired)
    data_gate, comparison_gate = gates(counts), gates(paired_counts)
    folds, predictions = [], []
    if comparison_gate != "NOT_TESTABLE":
        folds, predictions = evaluate(paired, arms)
    groups = defaultdict(list)
    for row in predictions:
        groups[row["split"]].append(row)
    metrics = {
        split: {
            "all": summarize(rows),
            "known_salt": summarize([r for r in rows if r["known_salt"]]),
            "novel_salt": summarize([r for r in rows if not r["known_salt"]]),
            "within_both_AD": summarize([r for r in rows if r["M0_in_ad"] and r["M1_in_ad"]]),
            "outside_either_AD": summarize(
                [r for r in rows if not (r["M0_in_ad"] and r["M1_in_ad"])]
            ),
            "family_scores": family_metrics(rows),
        }
        for split, rows in sorted(groups.items())
    }
    missing = [
        str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path)
        for path in (measurements_path, features_path)
        if not path.is_file()
    ]
    claims = {
        "M1_M0": "EXPLORATORY" if predictions else "NOT_TESTABLE",
        "M2_M1": "NOT_TESTABLE",
        "M3_M2": "NOT_TESTABLE",
        "M4_M3": "NOT_TESTABLE",
    }
    report = {
        "status": "EXPLORATORY" if predictions else "NOT_TESTABLE",
        "reason": None
        if predictions
        else (
            "MISSING_INPUT"
            if not measures
            else "INSUFFICIENT_INDEPENDENT_COMMON_FEATURE_COHORT"
            if comparison_gate == "NOT_TESTABLE"
            else "ALL_FOLDS_NONESTIMABLE"
        ),
        "admitted_primary_coverage": counts,
        "common_feature_coverage": paired_counts,
        "data_coverage_gate": data_gate,
        "comparison_coverage_gate": comparison_gate,
        "missing_inputs": missing,
        "feature_registry_count": len(feature_paths),
        "family_taxonomy_crosswalk": [
            {
                "measurement_id": row["measurement_id"],
                "field": family,
                "source_family": row["source_" + family],
                "structural_family": row[family],
            }
            for row in admitted
            for family in ("cation_family", "anion_family")
            if "source_" + family in row
        ],
        "endpoint_id": PRIMARY_ENDPOINT[1],
        "system_type": PRIMARY_ENDPOINT[0],
        "temperature_center_K": center,
        "temperature_tolerance_K": tolerance,
        "arms": arms,
        "feature_comparison": mode,
        "alpha": 1.0,
        "metric": "MAE averaged within source-component×salt, then across salts and components",
        "ad": "Euclidean distance per sqrt(feature count) after train-only scaling, calibrated at "
        "95th percentile of nearest other training salt distance",
        "interval": "Prediction-fixed cluster resampling; reports sampling uncertainty "
        "of the realized cross-validated prediction comparisons.",
        "confirmation": "Requires an untouched external evaluation and a preregistered "
        "minimum practically meaningful effect, beyond this CV report.",
        "claims": claims,
        "predictions": len(predictions),
        "exclusion_counts": dict(sorted(Counter(r["reason"] for r in rejects).items())),
        "fold_status_counts": dict(sorted(Counter(f["status"] for f in folds).items())),
        "metrics": metrics,
        "input_sha256": {
            str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path): hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            for path in (measurements_path, *feature_paths)
            if path.is_file()
        },
    }
    output.mkdir(parents=True, exist_ok=True)
    for name, data in (("validation_status", report), ("folds", folds), ("exclusions", rejects)):
        (output / (name + ".json")).write_text(
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
        )
    write_csv(output / "paired_predictions.csv", predictions)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--measurements",
        type=Path,
        default=ROOT / "data/ionic_database/normalized/measurements.csv",
    )
    parser.add_argument(
        "--features", type=Path, default=ROOT / "outputs/b761_ionic_representation/features.csv"
    )
    parser.add_argument("--additional-features", type=Path, action="append", default=[])
    parser.add_argument(
        "--feature-comparison",
        choices=("primary", "graph_vs_additive_11", "graph_vs_split_12"),
        default="primary",
    )
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--temperature-center", type=float, default=298.15)
    parser.add_argument("--temperature-tolerance", type=float, default=5.0)
    args = parser.parse_args()
    if not math.isfinite(args.temperature_center) or args.temperature_center <= 0:
        parser.error("--temperature-center must be finite and > 0")
    if not math.isfinite(args.temperature_tolerance) or args.temperature_tolerance < 0:
        parser.error("--temperature-tolerance must be finite and >= 0")
    base = ROOT / "outputs/b761_ionic_representation"
    if args.feature_comparison == "graph_vs_additive_11" and args.features == base / "features.csv":
        args.features = base / "feature_controls.csv"
    external = args.features.with_name("external_" + args.features.name)
    if (
        not args.additional_features
        and args.features in (base / "features.csv", base / "feature_controls.csv")
        and external.is_file()
    ):
        args.additional_features = [external]
    if args.feature_comparison != "primary" and args.output == OUTPUT:
        args.output = OUTPUT / args.feature_comparison
    report = collect_report(
        args.measurements,
        args.features,
        args.output,
        args.temperature_center,
        args.temperature_tolerance,
        additional=args.additional_features,
        mode=args.feature_comparison,
    )
    print(
        json.dumps(
            {
                key: report[key]
                for key in (
                    "status",
                    "reason",
                    "admitted_primary_coverage",
                    "common_feature_coverage",
                    "predictions",
                )
            }
        )
    )


if __name__ == "__main__":
    main()
