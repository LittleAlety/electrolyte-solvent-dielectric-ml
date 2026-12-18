"""Recover checked EAN/PAN tables from the cached Sonnleitner dissertation."""

import csv
import hashlib
import json
import math
import re
from pathlib import Path

import pymupdf

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b771_independent_data"
PDF = OUT / "pdf_cache/10_5283_epub_29499.pdf"
SOURCE_URL = "https://epub.uni-regensburg.de/29499/1/Sonnleitner_Dissertation.pdf"
PAPER_DOI = "10.1021/jp502935t"
CARRIER_DOI = "10.5283/epub.29499"
UPPER = [
    ("epsilon_static", "1"),
    ("S_alpha", "1"),
    ("beta_CD", "1"),
    ("tau_alpha", "ps"),
    ("S_DHO1", "1"),
    ("gamma_DHO1", "THz"),
    ("nu0_DHO1", "THz"),
    ("S_G1", "1"),
    ("gamma_G1", "THz"),
    ("nu0_G1", "THz"),
]
LOWER = [
    ("S_G2", "1"),
    ("gamma_G2", "THz"),
    ("nu0_G2", "THz"),
    ("S_G3", "1"),
    ("gamma_G3", "THz"),
    ("nu0_G3", "THz"),
    ("S_DHO2", "1"),
    ("gamma_DHO2", "THz"),
    ("epsilon_infinity", "1"),
    ("chi2_reduced", "1"),
]
NUMBER = re.compile(r"([-+]?\d+(?:\.\d+)?)([bcd]?)$")
TEMPERATURE = re.compile(r"[23]\d\d\.15$")


def read_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def save_csv(path, rows):
    with path.open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def page_rows(page, x_min, x_max, y_min, y_max):
    words = page.get_text("words")
    temperatures = sorted(
        [
            w
            for w in words
            if x_min < w[0] < x_max and y_min < w[1] < y_max and TEMPERATURE.fullmatch(w[4])
        ],
        key=lambda w: w[1],
    )
    rows = []
    for temperature in temperatures:
        y = (temperature[1] + temperature[3]) / 2
        cells = sorted(
            [
                w
                for w in words
                if w[0] > temperature[0] + 1
                and abs((w[1] + w[3]) / 2 - y) < 2
                and (NUMBER.fullmatch(w[4]) or w[4] == "—")
            ],
            key=lambda w: w[0],
        )
        rows.append((temperature, cells))
    return rows


def is_italic(page, word):
    x = (word[0] + word[2]) / 2
    y = (word[1] + word[3]) / 2
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]:
                a, b, c, d = span["bbox"]
                if a <= x <= c and b <= y <= d:
                    return bool(span["flags"] & 2)
    raise ValueError("Cell font provenance unavailable")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256(PDF.read_bytes()).hexdigest()
    document = pymupdf.open(PDF)
    if document.page_count != 199:
        raise ValueError("Unexpected dissertation version")
    scalar_rows, wide_rows = [], []
    for salt, page_number, table, top_range, bottom_range in [
        ("EAN", 67, "3.4", (294, 390), (485, 582)),
        ("PAN", 68, "3.5", (338, 435), (485, 582)),
        ("d3-EAN", 67, "3.4", (410, 430), (600, 620)),
    ]:
        page = document[page_number - 1]
        if f"Table {table}:" not in page.get_text():
            raise ValueError("Table locator mismatch")
        x_range = (120, 126) if salt != "PAN" else (73, 78)
        top = page_rows(page, *x_range, *top_range)
        bottom = page_rows(page, *x_range, *bottom_range)
        expected = 1 if salt == "d3-EAN" else 7
        if len(top) != expected or len(bottom) != expected:
            raise ValueError("Temperature row count mismatch")
        for upper_row, lower_row in zip(top, bottom, strict=True):
            temperature = upper_row[0][4]
            if temperature != lower_row[0][4] or len(upper_row[1]) != 10 or len(lower_row[1]) != 10:
                raise ValueError("Column or temperature mismatch")
            base = {
                "source_name": salt,
                "T_K": temperature,
                "source_doi": PAPER_DOI,
                "carrier_doi": CARRIER_DOI,
                "experimental_source_cluster": PAPER_DOI,
                "carrier_relation": "EARLIER_CARRIER_OF_SAME_EXPERIMENT",
                "team_id": "regensburg_buchner",
                "experiment_id": "regensburg_sonnleitner_" + salt,
                "source_url": SOURCE_URL,
                "source_sha256": digest,
                "table": table,
                "pdf_page": page_number,
                "printed_page": page_number - 10,
                "cohort": "ISOTOPE_CONTROL" if salt == "d3-EAN" else "NEAT_EAN_PAN",
                "row_uncertainty": "",
                "uncertainty_status": "NOT_REPORTED_PER_PARAMETER",
            }
            wide = dict(base)
            for (parameter, unit), word in zip(
                UPPER + LOWER, upper_row[1] + lower_row[1], strict=True
            ):
                match = NUMBER.fullmatch(word[4])
                raw, footnote = match.groups()
                value = float(raw) / 10000 if parameter == "chi2_reduced" else float(raw)
                italic = is_italic(page, word)
                fixed_headers = {
                    "beta_CD": "b",
                    "gamma_DHO1": "b",
                    "nu0_DHO1": "c",
                    "S_DHO2": "b",
                    "gamma_DHO2": "b",
                }
                if salt == "PAN":
                    fixed_headers = {
                        "gamma_DHO1": "b",
                        "nu0_DHO1": "b",
                        "S_DHO2": "b",
                        "gamma_DHO2": "b",
                    }
                effective_footnote = footnote or fixed_headers.get(parameter, "")
                scalar_rows.append(
                    {
                        **base,
                        "parameter": parameter,
                        "value": value,
                        "unit": unit,
                        "raw_value": word[4],
                        "raw_chi2_scale": "times_1e4" if parameter == "chi2_reduced" else "",
                        "interpolated": italic,
                        "fixed_parameter": bool(effective_footnote),
                        "fixed_scope": {
                            "b": "FIXED",
                            "c": "FIXED_TO_OKE_FIT",
                            "d": "FIXED_TO_EAN",
                        }.get(effective_footnote, ""),
                        "cell_bbox_pdf_points": json.dumps([round(x, 4) for x in word[:4]]),
                    }
                )
                wide[parameter + ("_ps" if unit == "ps" else "_THz" if unit == "THz" else "")] = (
                    value
                )
            wide_rows.append(wide)
    save_csv(OUT / "sonnleitner_table34_35_parameters_long.csv", scalar_rows)
    save_csv(OUT / "sonnleitner_table34_35_parameters_wide.csv", wide_rows)

    properties = []
    page = document[57]
    for temperature, cells in page_rows(page, 118, 123, 420, 615):
        if len(cells) != 5:
            raise ValueError("Property table column mismatch")
        specs = [
            ("EAN", "DENSITY", "g/cm3", "kg/m3", 1000.0, "REPORTED_PRECISION", 0.000005, "", 0.01),
            (
                "EAN",
                "VISCOSITY",
                "mPa s",
                "Pa s",
                0.001,
                "REPORTED_REPRODUCIBILITY",
                "",
                0.005,
                0.05,
            ),
            (
                "EAN",
                "CONDUCTIVITY",
                "S/m",
                "S/m",
                1.0,
                "OVERALL_RELATIVE_UNCERTAINTY",
                "",
                0.005,
                0.01,
            ),
            ("PAN", "DENSITY", "g/cm3", "kg/m3", 1000.0, "REPORTED_PRECISION", 0.000005, "", 0.01),
            (
                "PAN",
                "VISCOSITY",
                "mPa s",
                "Pa s",
                0.001,
                "REPORTED_REPRODUCIBILITY",
                "",
                0.005,
                0.05,
            ),
        ]
        for word, spec in zip(cells, specs, strict=True):
            if word[4] == "—":
                continue
            salt, endpoint, unit, si_unit, factor, error_kind, error_abs, error_rel, t_error = spec
            properties.append(
                {
                    "source_name": salt,
                    "T_K": temperature[4],
                    "endpoint_id": endpoint,
                    "raw_value": word[4],
                    "raw_unit": unit,
                    "value": float(word[4]) * factor,
                    "unit": si_unit,
                    "reported_error_kind": error_kind,
                    "reported_error_abs_original_unit": error_abs,
                    "reported_error_relative": error_rel,
                    "standard_uncertainty": "",
                    "temperature_control_K": t_error,
                    "source_doi": PAPER_DOI,
                    "carrier_doi": CARRIER_DOI,
                    "experimental_source_cluster": PAPER_DOI,
                    "carrier_relation": "EARLIER_CARRIER_OF_SAME_EXPERIMENT",
                    "experiment_id": "regensburg_sonnleitner_" + salt,
                    "team_id": "regensburg_buchner",
                    "source_url": SOURCE_URL,
                    "source_sha256": digest,
                    "table": "3.1",
                    "pdf_page": 58,
                    "printed_page": 48,
                    "uncertainty_locator": "Printed pp. 47–48 (PDF pp. 57–58)",
                    "cell_bbox_pdf_points": json.dumps([round(x, 4) for x in word[:4]]),
                }
            )
    if len(properties) != 52:
        raise ValueError("Unexpected property denominator")
    save_csv(OUT / "sonnleitner_table31_liquid_properties.csv", properties)

    existing_primary = read_csv(ROOT / "outputs/b760_ionic_data/primary_sources_measurements.csv")
    normalized = read_csv(ROOT / "data/ionic_database/normalized/measurements.csv")
    old_aux = read_csv(ROOT / "outputs/b760_ionic_data/primary_sources_liquid_properties.csv")
    base_static = {
        (r["source_name"], r["T_K"]): r
        for r in existing_primary
        if r["doi"] == PAPER_DOI and r["endpoint_id"] == "EPS_RELAX_0"
    }
    normalized_static = {
        (r["source_name"], r["T_K"]): r
        for r in normalized
        if r["doi"] == PAPER_DOI and r["endpoint_id"] == "EPS_RELAX_0"
    }
    old_property = {}
    for row in old_aux:
        if row["doi"] != PAPER_DOI:
            continue
        for column, endpoint in [("density_g_cm3", "DENSITY"), ("viscosity_mPa_s", "VISCOSITY")]:
            if row[column]:
                old_property[row["source_name"], row["T_K"], endpoint] = float(row[column])
    for row in existing_primary:
        if (
            row["doi"] == PAPER_DOI
            and row["source_name"] == "EAN"
            and row.get("conductivity_dc_S_m")
        ):
            old_property[row["source_name"], row["T_K"], "CONDUCTIVITY"] = float(
                row["conductivity_dc_S_m"]
            )
    duplicates = []
    for row in wide_rows:
        if row["cohort"] != "NEAT_EAN_PAN":
            continue
        key = row["source_name"], row["T_K"]
        for scope, existing in [
            ("PRIMARY_SOURCE_LAYER", base_static),
            ("NORMALIZED_PRIMARY_WINDOW", normalized_static),
        ]:
            match = existing.get(key)
            agrees = match is not None and math.isclose(
                row["epsilon_static"], float(match["value"]), abs_tol=1e-10
            )
            if match is not None and not agrees:
                raise ValueError("Cross-carrier static permittivity conflict")
            duplicates.append(
                {
                    "kind": "EPS_RELAX_0",
                    "salt": key[0],
                    "T_K": key[1],
                    "scope": scope,
                    "already_present": match is not None,
                    "values_agree": agrees,
                    "existing_measurement_id": match["measurement_id"] if match else "",
                }
            )
    for row in properties:
        key = row["source_name"], row["T_K"], row["endpoint_id"]
        value = old_property.get(key)
        agrees = value is not None and math.isclose(float(row["raw_value"]), value, abs_tol=1e-10)
        if value is not None and not agrees:
            raise ValueError("Cross-carrier liquid property conflict")
        duplicates.append(
            {
                "kind": row["endpoint_id"],
                "salt": key[0],
                "T_K": key[1],
                "scope": "EXISTING_PRIMARY_SOURCE_OBSERVABLES",
                "already_present": value is not None,
                "values_agree": agrees,
                "existing_measurement_id": "",
            }
        )
    for row in duplicates:
        row.update(
            source_doi=PAPER_DOI,
            carrier_doi=CARRIER_DOI,
            team_id="regensburg_buchner",
            experimental_source_cluster=PAPER_DOI,
            experiment_id="regensburg_sonnleitner_" + row["salt"],
            carrier_relation="EARLIER_CARRIER_OF_SAME_EXPERIMENT",
            source_pdf_sha256=digest,
        )
    save_csv(OUT / "sonnleitner_carrier_deduplication.csv", duplicates)
    summary = {
        "source_doi": PAPER_DOI,
        "carrier_doi": CARRIER_DOI,
        "source_url": SOURCE_URL,
        "team_id": "regensburg_buchner",
        "experimental_source_cluster": PAPER_DOI,
        "carrier_relation": "EARLIER_CARRIER_OF_SAME_EXPERIMENT",
        "experiment_ids": ["regensburg_sonnleitner_EAN", "regensburg_sonnleitner_PAN"],
        "source_pdf_sha256": digest,
        "n_verified_dielectric_tables": 2,
        "n_verified_property_tables": 1,
        "n_neat_salt_temperature_rows": 14,
        "n_isotope_control_rows": 1,
        "n_fit_parameter_cells": len(scalar_rows),
        "n_property_observations": len(properties),
        "n_static_duplicates_in_existing_source_layer": sum(
            r["kind"] == "EPS_RELAX_0"
            and r["scope"] == "PRIMARY_SOURCE_LAYER"
            and r["already_present"]
            for r in duplicates
        ),
        "n_static_duplicates_in_normalized_primary_window": sum(
            r["kind"] == "EPS_RELAX_0"
            and r["scope"] == "NORMALIZED_PRIMARY_WINDOW"
            and r["already_present"]
            for r in duplicates
        ),
        "n_new_static_observations_in_repository": 0,
        "n_new_primary_window_observations": 0,
        "n_new_original_dois": 0,
        "n_new_teams": 0,
        "n_property_duplicates": sum(
            r["scope"] == "EXISTING_PRIMARY_SOURCE_OBSERVABLES" and r["already_present"]
            for r in duplicates
        ),
        "n_additional_property_rows_vs_existing_primary_tables": sum(
            r["scope"] == "EXISTING_PRIMARY_SOURCE_OBSERVABLES" and not r["already_present"]
            for r in duplicates
        ),
        "lineage": "The dissertation is an earlier carrier of the same Sonnleitner experimental study; count neither a new DOI cluster nor a new team.",
        "main_database_modified": False,
    }
    (OUT / "sonnleitner_table_recovery_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf8"
    )
    registry = {
        "schema": "b771.manually_verified_tables/v1",
        "records": [
            {
                "carrier_doi": CARRIER_DOI,
                "source_doi": PAPER_DOI,
                "pdf_sha256": digest,
                "experimental_source_cluster": PAPER_DOI,
                "team_id": "regensburg_buchner",
                "carrier_relation": "EARLIER_CARRIER_OF_SAME_EXPERIMENT",
                "pdf_file": "pdf_cache/10_5283_epub_29499.pdf",
                "pdf_page": page,
                "table": table,
                "kind": kind,
                "verified_by": "text extraction and rendered PDF table check",
                "source_url": SOURCE_URL,
            }
            for page, table, kind in [
                (67, "3.4", "DIELECTRIC_FIT_PARAMETERS"),
                (68, "3.5", "DIELECTRIC_FIT_PARAMETERS"),
                (58, "3.1", "LIQUID_PROPERTIES"),
            ]
        ],
    }
    (OUT / "verified_table_registry.json").write_text(
        json.dumps(registry, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
