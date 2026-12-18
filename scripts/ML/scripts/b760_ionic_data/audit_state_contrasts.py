"""Build descriptive state contrasts with frozen structure and independent instruments."""

import csv
import json
from collections import defaultdict
from pathlib import Path

BASE = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = BASE / "outputs/b760_ionic_data"


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    source = read(OUT / "primary_sources_measurements.csv")
    blocks = defaultdict(list)
    for row in source:
        if row["admission"] == "ADMITTED" and row["endpoint_id"] == "EPS_RELAX_0":
            blocks[row["experiment_id"], row["doi"], row["salt_id"]].append(row)
    contrasts = []
    for (_, doi, salt), rows in sorted(blocks.items()):
        if len({row["T_K"] for row in rows}) < 2:
            continue
        start, end = min(rows, key=lambda r: float(r["T_K"])), max(rows, key=lambda r: float(r["T_K"]))
        t1, t2 = float(start["T_K"]), float(end["T_K"])
        e1, e2 = float(start["value"]), float(end["value"])
        contrasts.append({
            "salt_id": salt, "source_name": start["source_name"], "doi": doi,
            "temperature_count": len({r["T_K"] for r in rows}), "low_T_K": t1, "high_T_K": t2,
            "epsilon_at_low_T": e1, "epsilon_at_high_T": e2, "difference": round(e2 - e1, 8),
            "secant_epsilon_per_K": round((e2-e1)/(t2-t1), 8),
            "experiment_id": start["experiment_id"], "low_id": start["measurement_id"],
            "high_id": end["measurement_id"], "scope": "Within salt and experiment; descriptive end-point contrast",
        })
    with (OUT / "same_salt_temperature_contrasts.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(contrasts[0]))
        writer.writeheader()
        writer.writerows(contrasts)
    auxiliary = read(OUT / "nakamura_liquid_observables.csv")
    admitted = read(BASE / "data/ionic_database/normalized/measurements.csv")
    props = defaultdict(set)
    properties_to_admit = {"DENSITY", "VISCOSITY", "REFRACTIVE_INDEX_SQUARED"}
    for row in auxiliary:
        props[row["salt_id"], float(row["T_K"]), row["doi"]].add(row["endpoint_id"])
    coverage = [row for row in admitted if properties_to_admit <= props[
        row["salt_id"], float(row["T_K"]), row["doi"]]]
    summary = {
        "temperature_contrast_series": len(contrasts),
        "temperature_contrast_dois": len({row["doi"] for row in contrasts}),
        "temperature_increasing_epsilon": sum(row["difference"] > 0 for row in contrasts),
        "temperature_decreasing_epsilon": sum(row["difference"] < 0 for row in contrasts),
        "independent_instrument_rows": len(auxiliary),
        "environment_property_types": sorted({row["endpoint_id"] for row in auxiliary}),
        "environment_joint_count": len(coverage),
        "environment_joint_dois": sorted({row["doi"] for row in coverage}),
        "state_mechanism": "NOT_TESTABLE",
        "note": "Temperature contrasts hold gas-phase graph fixed. The cause of the change and "
                "added value of environment across source/family remain unidentifiable.",
    }
    (OUT / "state_contrast_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
