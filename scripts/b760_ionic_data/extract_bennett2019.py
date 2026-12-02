"""Extract the published Bennett et al. (2019) Tables 2–6 on a fixed endpoint grid."""

import argparse
import csv
import hashlib
import re
from pathlib import Path

ARTICLE_SHA256 = "615e4d3c6e3e9ef5a105c46317d36949b9be2c1b1b26eb6845c2ddbc7370168e"
DOI = "10.1016/j.molliq.2019.111571"
TEAM_ID = "liverpool_bennett_song_huang_xiao_2019"
TABLE_COUNTS = {2: 28, 3: 11, 4: 8, 5: 9, 6: 8}
TABLE_START = re.compile(r"^\s*Table ([2-6])$")
DATA_ROW = re.compile(r"^\s*(.*?)\s+((?:\d+\.\d+\s+){18}\d+\.\d+)\s*$")
FIELDS = (
    "doi",
    "team_id",
    "table_number",
    "paper_page",
    "salt_label",
    "temperature_K_table",
    "sample_type",
    "frequency_Hz",
    "endpoint_id",
    "epsilon_real",
    "method",
    "water_content_mass_fraction",
    "measurement_uncertainty",
    "admit_eps_relax_0",
    "flag",
)


def canonicalize_label(label):
    """Remove only page-neighbor text and explicit footnote markers."""
    label = re.sub(r"^ɛ\s+", "", label)
    return {"[Ch] HCO2 b": "[Ch] HCO2", "[Ch]Cl/Ureac": "[Ch]Cl/Urea", "DIMCARBb": "DIMCARB"}.get(
        label, label
    )


def extract_tables(path):
    """Read the exact published PDF, failing on unexpected layouts or counts."""
    import pymupdf

    if hashlib.sha256(path.read_bytes()).hexdigest() != ARTICLE_SHA256:
        raise ValueError("Source PDF differs from the registered Heriot-Watt version of record")
    tables = {}
    with pymupdf.open(path) as pdf:
        for page_index in range(4, 8):
            table = None
            for line in pdf[page_index].get_text(sort=True).splitlines():
                header = TABLE_START.fullmatch(line)
                if header:
                    table = int(header[1])
                    tables[table] = []
                elif "All measurements" in line:
                    table = None
                elif table is not None and (match := DATA_ROW.fullmatch(line)):
                    label = canonicalize_label(match[1])
                    values = tuple(float(value) for value in match[2].split())
                    if not all(value > 0 for value in values):
                        raise ValueError(f"Nonpositive epsilon found for {label}")
                    tables[table].append((page_index, label, values))

    if {table: len(rows) for table, rows in tables.items()} != TABLE_COUNTS:
        raise ValueError("Unexpected sample counts in published tables")
    labels = [label for rows in tables.values() for _, label, _ in rows]
    if len(set(labels)) != len(labels):
        raise ValueError("Duplicate sample labels in published tables")
    return tables


def measurements(tables):
    for table, rows in tables.items():
        for page, label, values in rows:
            temperature = 311 if label == "[Ch] HCO2" else 298
            sample_type = {
                "[Ch]Cl/Urea": "choline_chloride_urea_1_to_2_DES",
                "DIMCARB": "dimethylammonium_dimethylcarbamate_1_to_1_as_reported",
            }.get(label, "nominal_neat_ionic_liquid")
            finite_flag = "FINITE_FREQUENCY_ONLY"
            if label == "[Ch]Cl/Urea":
                finite_flag = "SEPARATE_DES_TRACK"
            elif temperature == 311:
                finite_flag = "OUTSIDE_AMBIENT_WINDOW"
            for ghz, value in enumerate(values):
                yield (
                    DOI,
                    TEAM_ID,
                    table,
                    page,
                    label,
                    temperature,
                    sample_type,
                    ghz * 1_000_000_000,
                    "EPS_REAL_F" if ghz else "EPS_POLY_EXTRAP_0",
                    f"{value:g}",
                    "OPEN_ENDED_COAXIAL_PROBE" if ghz else "MATLAB2017_POLYNOMIAL_EXTRAPOLATION",
                    "",
                    "",
                    "false",
                    finite_flag if ghz else "DC_AND_ELECTRODE_TREATMENT_UNRESOLVED",
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("article_pdf", type=Path)
    parser.add_argument("output_csv", type=Path)
    args = parser.parse_args()

    tables = extract_tables(args.article_pdf)
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(measurements(tables))


if __name__ == "__main__":
    main()
