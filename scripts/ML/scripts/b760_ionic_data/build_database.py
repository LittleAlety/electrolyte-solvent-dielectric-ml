"""Unify audited ionic measurements and generate conservative source overlaps."""

import argparse
import csv
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b760_ionic_data"
REGISTRY = ROOT / "data/ionic_database"
CORE_FILES = (
    "huang_frozen_crosswalk.csv",
    "nakamura_measurements.csv",
    "primary_sources_measurements.csv",
)
FIELDS = (
    "measurement_id",
    "experiment_id",
    "doi",
    "team_id",
    "salt_id",
    "frozen_inchikey",
    "source_name",
    "value",
    "T_K",
    "frequency_hz",
    "endpoint_id",
    "system_type",
    "admission",
    "reason",
    "original_locator",
    "cation_family",
    "anion_family",
    "phase",
    "water_value",
    "water_ppm",
    "water_limit_reported",
    "water_method",
    "pressure_kpa",
    "paper_uncertainty_epsilon",
    "mirror_uncertainty_epsilon",
    "uncertainty",
    "measurement_method",
    "nominal_low_frequency_hz",
    "nominal_high_frequency_hz",
    "dc_treatment",
    "electrode_treatment",
    "source_url",
    "source_file",
)


def load(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def normalize(inputs):
    for path in inputs:
        for row in load(path):
            record = {field: (row.get(field) or "").strip() for field in FIELDS}
            record["source_file"] = path.name
            record["measurement_method"] = record["measurement_method"] or row.get("method", "")
            record["pressure_kpa"] = record["pressure_kpa"] or row.get("pressure_kPa", "")
            record["frozen_inchikey"] = record["frozen_inchikey"] or row.get("inchikey", "")
            record["salt_id"] = record["salt_id"] or record["frozen_inchikey"]
            record["doi"] = record["doi"].casefold().removeprefix("https://doi.org/")
            if path.name == "primary_sources_measurements.csv":
                record["phase"] = "liquid" if record["system_type"] == "pure_ionic_liquid" else ""
                record["measurement_method"] = (
                    row.get("observable_description", "") + " | " + row.get("fit_model", "")
                )
                record["dc_treatment"] = row.get("conductivity_note") or row.get(
                    "observable_description", ""
                )
                record["electrode_treatment"] = row.get("electrode_handling", "")
                record["water_limit_reported"] = (
                    row.get("water_limit_ppm", "") + " ppm" if row.get("water_limit_ppm") else ""
                )
                record["water_method"] = row.get("water_basis", "")
                record["uncertainty"] = row.get("uncertainty_abs", "")
                record["nominal_low_frequency_hz"] = row.get("band_min_hz", "")
                record["nominal_high_frequency_hz"] = row.get("band_max_hz", "")
            if record["measurement_id"] == "huang2011-t1-13":
                record["experiment_id"] = "bochum_wakai_huang_bmim_BF4"
            if record["team_id"] == "bochum_weingartner":
                record["team_id"] = "bochum_weingaertner"
            record["phase"] = record["phase"].casefold()
            record["admission"] = record["admission"].upper()
            missing = []
            if record["admission"] != "ADMITTED":
                yield record, record["reason"] or "SOURCE_REVIEW_PENDING"
                continue
            for k in (
                "measurement_id",
                "experiment_id",
                "doi",
                "team_id",
                "salt_id",
                "original_locator",
                "phase",
                "measurement_method",
                "dc_treatment",
                "electrode_treatment",
            ):
                if not record[k]:
                    missing.append(k)
            if missing:
                yield record, "MISSING_REQUIRED:" + ",".join(missing)
                continue
            if (record["system_type"], record["endpoint_id"], record["phase"]) != (
                "pure_ionic_liquid",
                "EPS_RELAX_0",
                "liquid",
            ):
                yield record, "OUTSIDE_PRIMARY_OBSERVABLE_OR_PHASE"
                continue
            try:
                value, temperature = float(record["value"]), float(record["T_K"])
                valid = math.isfinite(value) and value > 0 and abs(temperature - 298.15) <= 5
            except ValueError:
                valid = False
            if not valid:
                yield record, "INVALID_VALUE_OR_OUTSIDE_TEMPERATURE_WINDOW"
                continue
            yield record, ""


def overlaps(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["frozen_inchikey"] or row["salt_id"]].append(row)
    for key, block in sorted(groups.items()):
        for a, b in itertools.combinations(sorted(block, key=lambda item: item["doi"]), 2):
            if (
                a["team_id"] == b["team_id"]
                or a["experiment_id"] == b["experiment_id"]
                or a["doi"] == b["doi"]
                or abs(float(a["T_K"]) - float(b["T_K"])) > 0.01
            ):
                continue
            if abs(float(a["T_K"]) - 298.15) > 0.01 or abs(float(b["T_K"]) - 298.15) > 0.01:
                continue
            yield {
                "salt": key,
                "doi_1": a["doi"],
                "doi_2": b["doi"],
                "team_1": a["team_id"],
                "team_2": b["team_id"],
                "measurement_1": a["measurement_id"],
                "measurement_2": b["measurement_id"],
                "T_K": a["T_K"],
                "epsilon_1": a["value"],
                "epsilon_2": b["value"],
                "epsilon_2_minus_1": round(float(b["value"]) - float(a["value"]), 8),
                "comparability": "SAME_T_AND_ENDPOINT_WATER_NOT_MATCHED",
            }


def write(path, records, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def run(inputs):
    admitted, excluded, ids = [], [], set()
    for row, reason in normalize(inputs):
        key = row["measurement_id"]
        if key in ids:
            raise ValueError(f"Duplicate measurement ID {key}")
        if key:
            ids.add(key)
        if reason:
            excluded.append({**row, "exclusion_reason": reason})
        else:
            admitted.append(row)
    contrast = list(overlaps(admitted))
    write(REGISTRY / "normalized/measurements.csv", admitted, FIELDS)
    write(
        REGISTRY / "exclusion_log/primary_exclusions.csv", excluded, (*FIELDS, "exclusion_reason")
    )
    write(
        OUT / "cross_team_same_salt.csv",
        contrast,
        tuple(contrast[0])
        if contrast
        else (
            "salt",
            "doi_1",
            "doi_2",
            "team_1",
            "team_2",
            "measurement_1",
            "measurement_2",
            "T_K",
            "epsilon_1",
            "epsilon_2",
            "epsilon_2_minus_1",
            "comparability",
        ),
    )
    sources = []
    for doi in sorted({r["doi"] for r in admitted + excluded}):
        kept = [row for row in admitted if row["doi"] == doi]
        withheld = [row for row in excluded if row["doi"] == doi]
        sources.append(
            {
                "doi": doi,
                "teams": sorted({row["team_id"] for row in kept + withheld if row["team_id"]}),
                "admitted_rows": len(kept),
                "excluded_rows": len(withheld),
                "experiment_ids": sorted({row["experiment_id"] for row in kept}),
                "independent_source_cluster": bool(kept),
                "admitted_endpoints": sorted({row["endpoint_id"] for row in kept}),
            }
        )
    summary = {
        "admitted_rows": len(admitted),
        "excluded_rows": len(excluded),
        "original_doi_count": len({r["doi"] for r in admitted}),
        "team_count": len({r["team_id"] for r in admitted}),
        "distinct_salts": len({r["frozen_inchikey"] or r["salt_id"] for r in admitted}),
        "experiment_ids": len({r["experiment_id"] for r in admitted}),
        "matched_source_pairs": len(contrast),
        "matched_salt_count": len({row["salt"] for row in contrast}),
        "admitted_source_counts": dict(Counter(row["doi"] for row in admitted)),
        "cross_source_conditions": "298.15 K ±0.01 K, same salt and endpoint, different DOI/team/experiment; water unmatched",
        "source_inputs": [path.name for path in inputs],
    }
    source_file = REGISTRY / "source_registry/primary_sources.json"
    source_file.parent.mkdir(parents=True, exist_ok=True)
    source_file.write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")
    (OUT / "database_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary))
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--extra", type=Path, nargs="*", default=[])
    args = parser.parse_args()
    run([*(OUT / name for name in CORE_FILES), *args.extra])


if __name__ == "__main__":
    main()
