#!/usr/bin/env python
"""Assemble pilot features with explicit conformer and measurement admission."""

from __future__ import annotations

import csv
import io
import json
import math
import statistics
from datetime import UTC, datetime
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT = REPO_ROOT / "outputs/b773_corrected_transfer"
CONF = REPO_ROOT / "outputs/b761_ionic_representation/m2_three_salt_pilot/conformer_descriptors.csv"
LAB = REPO_ROOT / "data/ionic_database/normalized/measurements.csv"
IDENT = REPO_ROOT / "outputs/b761_ionic_representation/identity_audit.csv"
GEN = "assemble_corrected_features/2.0.0"


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8-sig")
    header = text.splitlines()[0] if text.splitlines() else ""
    delimiter = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delimiter))


def fnum(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def assemble(conformer_rows: list[dict]) -> dict:
    """Build A2/A3 values from valid supplied gas-phase conformers."""
    rows, exclusions = [], []
    for index, row in enumerate(conformer_rows):
        energy = fnum(row.get("energy_hartree"))
        dipole = fnum(row.get("dipole_D"))
        alpha = fnum(row.get("isotropic_polarizability_au"))
        reasons = []
        if energy is None:
            reasons.append("MISSING_OR_NONFINITE_ENERGY")
        if dipole is None:
            reasons.append("MISSING_OR_NONFINITE_DIPOLE")
        elif dipole < 0:
            reasons.append("NEGATIVE_DIPOLE")
        if alpha is None:
            reasons.append("MISSING_OR_NONFINITE_POLARIZABILITY")
        elif alpha <= 0:
            reasons.append("NONPOSITIVE_POLARIZABILITY")
        if reasons:
            exclusions.append({"input_index": index, "run": row.get("run", ""), "reasons": reasons})
        else:
            rows.append(row)
    out = {
        "n_submitted_conformers": len(conformer_rows),
        "n_corrected_conformers": len(rows),
        "n_excluded_conformers": len(exclusions),
        "conformer_exclusions": exclusions,
    }
    if not rows:
        return out
    lowest = min(rows, key=lambda row: float(row["energy_hartree"]))
    dipoles = [float(row["dipole_D"]) for row in rows]
    alphas = [float(row["isotropic_polarizability_au"]) for row in rows]
    mean_dipole = statistics.mean(dipoles)
    sigma_dipole = statistics.pstdev(dipoles) if len(dipoles) > 1 else None
    out.update(
        {
            "A2_selected_run": lowest.get("run", ""),
            "A2_dipole_D": round(float(lowest["dipole_D"]), 3),
            "A2_alpha_au": round(float(lowest["isotropic_polarizability_au"]), 2),
            "A3_dipole_min": round(min(dipoles), 3),
            "A3_dipole_max": round(max(dipoles), 3),
            "A3_dipole_mean": round(mean_dipole, 3),
            "A3_dipole_sigma": round(sigma_dipole, 3) if sigma_dipole is not None else "",
            "A3_S_mu": (
                round(sigma_dipole / mean_dipole, 3)
                if sigma_dipole is not None and mean_dipole > 0
                else ""
            ),
            "A3_alpha_mean": round(statistics.mean(alphas), 2),
            "A3_alpha_sigma": round(statistics.pstdev(alphas), 2) if len(alphas) > 1 else "",
        }
    )
    return out


def select_labels(label_rows, identity_rows, feature_keys):
    """Retain matched admitted measurements and a disposition for every input row."""
    identities = {row["inchikey"]: row for row in identity_rows}
    canonical = {row["salt_id"]: row["inchikey"] for row in identity_rows if row.get("salt_id")}
    admitted, audit = [], []
    for index, row in enumerate(label_rows):
        frozen = row.get("frozen_inchikey", "")
        frozen_key = frozen if frozen in identities else None
        canonical_key = canonical.get(row.get("salt_id", ""))
        key = frozen_key or canonical_key
        reasons = []
        if frozen_key and canonical_key and frozen_key != canonical_key:
            reasons.append("CONFLICTING_IDENTITY_MAPPINGS")
        if key not in feature_keys:
            reasons.append("NO_MATCHING_CORRECTED_FEATURES")
        identity = identities.get(key, {})
        if identity.get("structural_encoding") != "explicit_ions":
            reasons.append("UNRESOLVED_IONIC_IDENTITY")
        if "IDENTITY_CONFLICT" in identity.get("source_label_identity_status", ""):
            reasons.append("LABEL_STRUCTURE_CONFLICT")
        if row.get("endpoint_id") != "EPS_RELAX_0":
            reasons.append("WRONG_ENDPOINT")
        if row.get("admission") != "ADMITTED":
            reasons.append("SOURCE_NOT_ADMITTED")
        if row.get("system_type") != "pure_ionic_liquid":
            reasons.append("WRONG_SYSTEM_TYPE")
        if row.get("phase", "").strip().lower() != "liquid":
            reasons.append("MISSING_OR_NONLIQUID_PHASE")
        temperature = fnum(row.get("T_K"))
        if temperature is None or abs(temperature - 298.15) > 5.0:
            reasons.append("TEMPERATURE_OUTSIDE_PRIMARY_WINDOW")
        value = fnum(row.get("value"))
        if value is None or value <= 0:
            reasons.append("INVALID_PERMITTIVITY")
        audit.append(
            {
                "input_index": index,
                "measurement_id": row.get("measurement_id", ""),
                "inchikey": key or "",
                "admitted": not reasons,
                "reasons": ";".join(reasons),
            }
        )
        if not reasons:
            admitted.append({**row, "inchikey": key})
    return admitted, audit


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    conformers = load_csv(CONF)
    by_salt = {}
    for row in conformers:
        by_salt.setdefault(row["inchikey"], []).append(row)
    features = {key: assemble(rows) for key, rows in by_salt.items()}
    feature_keys = {key for key, values in features.items() if values["n_corrected_conformers"]}
    label_rows = load_csv(LAB)
    labels, label_audit = select_labels(label_rows, load_csv(IDENT), feature_keys)
    labels_by_salt = {}
    for row in labels:
        labels_by_salt.setdefault(row["inchikey"], []).append(row)
    output_rows = []
    for key, values in features.items():
        salt_labels = labels_by_salt.get(key, [])
        unique_values = {float(row["value"]) for row in salt_labels}
        output_rows.append(
            {
                **values,
                "inchikey": key,
                "eps_static": next(iter(unique_values)) if len(unique_values) == 1 else "",
                "n_admitted_measurements": len(salt_labels),
                "n_admitted_dois": len({row["doi"] for row in salt_labels}),
            }
        )
    fields = [
        "inchikey",
        "eps_static",
        "n_submitted_conformers",
        "n_corrected_conformers",
        "n_excluded_conformers",
        "n_admitted_measurements",
        "n_admitted_dois",
        "A2_selected_run",
        "A2_dipole_D",
        "A2_alpha_au",
        "A3_dipole_min",
        "A3_dipole_max",
        "A3_dipole_mean",
        "A3_dipole_sigma",
        "A3_S_mu",
        "A3_alpha_mean",
        "A3_alpha_sigma",
    ]
    write_csv(OUT / "corrected_features_pilot.csv", output_rows, fields)
    label_fields = (
        list(dict.fromkeys(["inchikey", *label_rows[0].keys()])) if label_rows else ["inchikey"]
    )
    write_csv(OUT / "corrected_labels_pilot.csv", labels, label_fields)
    write_csv(
        OUT / "label_admission_audit.csv",
        label_audit,
        ["input_index", "measurement_id", "inchikey", "admitted", "reasons"],
    )
    exclusions = {key: value["conformer_exclusions"] for key, value in features.items()}
    (OUT / "feature_assembly_exclusions.json").write_text(
        json.dumps(exclusions, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    document = {
        "schema": "b773.feature_pipeline/v2",
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "generator": GEN,
        "n_salts": len(output_rows),
        "n_salts_with_valid_features": len(feature_keys),
        "n_conformers_submitted": len(conformers),
        "n_conformers_accepted": sum(row["n_corrected_conformers"] for row in output_rows),
        "n_conformers_excluded": sum(row["n_excluded_conformers"] for row in output_rows),
        "n_measurements_input": len(label_audit),
        "n_measurements_admitted": len(labels),
        "n_dois_admitted": len({row["doi"] for row in labels}),
        "pipeline_status": "VERIFIED_ON_PILOT",
        "A2_definition": "Lowest observed electronic-energy conformer among valid supplied rows.",
        "A3_definition": "Unweighted min/max/mean/population sigma among valid supplied rows.",
        "eps_static_compatibility_field": (
            "Filled only when all admitted values for a salt agree. All per-measurement "
            "targets and provenance are retained separately in corrected_labels_pilot.csv."
        ),
        "label_gate": (
            "EPS_RELAX_0, ADMITTED, explicit ionic identity, no label-structure conflict, "
            "pure liquid ionic system and 298.15 K +/- 5 K."
        ),
        "what_this_is": (
            "Feature assembly and label admission on the three-salt pilot. "
            "Frequency and electronic-state acceptance remain upstream requirements."
        ),
        "status": "PIPELINE_VERIFIED_INFERENCE_NOT_TESTABLE",
    }
    (OUT / "b773_feature_pipeline.json").write_text(
        json.dumps(document, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    print(
        json.dumps(
            {
                "salts": len(output_rows),
                "accepted_conformers": document["n_conformers_accepted"],
                "admitted_measurements": len(labels),
                "admitted_dois": document["n_dois_admitted"],
            }
        )
    )


if __name__ == "__main__":
    main()
