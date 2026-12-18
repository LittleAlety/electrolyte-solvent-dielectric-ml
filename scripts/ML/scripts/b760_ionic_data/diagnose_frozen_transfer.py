"""Evaluate unchanged B751 predictions on same-salt, independently measured labels."""

import csv
import json
import statistics
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b760_ionic_data"
FROZEN = ROOT / "outputs/b751_transfer/paired_predictions.csv"
MEASUREMENTS = ROOT / "data/ionic_database/normalized/measurements.csv"


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def main():
    historic = {r["inchikey"]: r for r in read(FROZEN) if r["stratum"] == "salt"}
    comparisons = []
    for row in read(MEASUREMENTS):
        key = row["frozen_inchikey"] or row["salt_id"]
        if key not in historic or row["doi"] == historic[key]["doi"]:
            continue
        if abs(float(row["T_K"]) - float(historic[key]["temperature_K"])) > 0.01:
            continue
        old = historic[key]
        y, replacement = float(old["epsilon"]), float(row["value"])
        a, b, d = (
            float(old[column]) for column in ("prediction_A", "prediction_B", "prediction_D")
        )
        comparisons.append(
            {
                "frozen_inchikey": key,
                "salt_name": old["name"],
                "independent_doi": row["doi"],
                "measurement_id": row["measurement_id"],
                "epsilon_historical": y,
                "epsilon_independent": replacement,
                "delta_epsilon_independent_minus_historical": round(replacement - y, 6),
                "legacy_x0_prediction": a,
                "legacy_ionic_dipole_prediction": b,
                "legacy_mu_mae_gain_historical": abs(a - y) - abs(b - y),
                "legacy_mu_mae_gain_independent": abs(a - replacement) - abs(b - replacement),
                "legacy_combined_ad": old["in_ad_D"],
                "legacy_combined_prediction": d,
                "scope": "Same identity and T, water not controlled; no refit",
            }
        )
    if comparisons:
        with (OUT / "frozen_independent_label_swap.csv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=list(comparisons[0]))
            writer.writeheader()
            writer.writerows(comparisons)
    summary = {
        "frozen_salt_denominator": len(historic),
        "frozen_structure_ad_in": sum(
            row["in_ad_A"].lower() == "true" for row in historic.values()
        ),
        "frozen_combined_ad_in": sum(row["in_ad_D"].lower() == "true" for row in historic.values()),
        "matched_frozen_salts": len({r["frozen_inchikey"] for r in comparisons}),
        "independent_label_rows": len(comparisons),
        "abs_label_gap_min": min(
            (abs(r["delta_epsilon_independent_minus_historical"]) for r in comparisons),
            default=None,
        ),
        "abs_label_gap_max": max(
            (abs(r["delta_epsilon_independent_minus_historical"]) for r in comparisons),
            default=None,
        ),
        "mean_abs_label_gap": statistics.mean(
            abs(r["delta_epsilon_independent_minus_historical"]) for r in comparisons
        )
        if comparisons
        else None,
        "mu_gain_sign_changes": sum(
            (r["legacy_mu_mae_gain_historical"] > 0) != (r["legacy_mu_mae_gain_independent"] > 0)
            for r in comparisons
        ),
        "causal_attribution_status": "NOT_TESTABLE",
        "reason": "Sparse same-salt overlap, unmatched water and no balanced domain-source-mechanism design",
    }
    (OUT / "frozen_transfer_diagnostic.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
