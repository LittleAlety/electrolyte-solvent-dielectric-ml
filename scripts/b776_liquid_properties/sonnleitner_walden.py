"""Within-salt fractional Walden analysis of Sonnleitner Table 3.1 (SI units)."""
import csv
import math
from pathlib import Path
from statistics import linear_regression

SOURCE = Path("outputs/b771_independent_data/sonnleitner_table31_liquid_properties.csv")
OUTPUT = Path("outputs/b776_liquid_properties/sonnleitner_walden.csv")
UNITS = {"DENSITY": "kg/m3", "VISCOSITY": "Pa s", "CONDUCTIVITY": "S/m"}
# Ethyl- and propylammonium nitrate, C2H8N2O3 and C3H10N2O3 respectively.
MASS_KG_MOL = {"EAN": 0.108097, "PAN": 0.122124}


def match(rows):
    groups = {}
    for row in rows:
        key = (row["source_doi"], row["experiment_id"], row["source_name"], float(row["T_K"]))
        values = groups.setdefault(key, {})
        prop = row["endpoint_id"]
        value = float(row["value"])
        if prop in values or row["unit"] != UNITS[prop] or not math.isfinite(value) or value <= 0:
            raise ValueError(f"Invalid or duplicate observation at {key}, {prop}")
        values[prop] = value
    for (doi, experiment, salt, temperature), values in sorted(groups.items()):
        missing = sorted(UNITS.keys() - values.keys())
        conductivity = ""
        product = ""
        if not missing:
            conductivity = values["CONDUCTIVITY"] * MASS_KG_MOL[salt] / values["DENSITY"]
            product = conductivity * values["VISCOSITY"]
        yield dict(source_doi=doi, experiment_id=experiment, salt=salt, T_K=temperature,
                   eta_Pa_s=values.get("VISCOSITY", ""), lambda_S_m2_mol=conductivity,
                   walden_S_m2_Pa_s_mol=product, missing="|".join(missing))


def exponent(rows):
    return linear_regression([math.log(1 / r["eta_Pa_s"]) for r in rows],
                             [math.log(r["lambda_S_m2_mol"]) for r in rows]).slope


if __name__ == "__main__":
    with SOURCE.open() as source:
        rows = list(match(csv.DictReader(source)))
    with OUTPUT.open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for salt in MASS_KG_MOL:
        valid = [r for r in rows if r["salt"] == salt and not r["missing"]]
        if len(valid) > 2:
            loo = [exponent(valid[:i] + valid[i + 1:]) for i in range(len(valid))]
            print(salt, len(valid), exponent(valid), min(loo), max(loo))
