"""Audit temperature-matched, wavelength-specific liquid properties for CORE239."""

import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCAN = ROOT / "outputs/b740_expansion/thermoml/thermoml_local_scan.csv"
CORE = ROOT / "outputs/b700/orca_r2scan3c_opt_model.csv"


def read(path):
    with path.open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def number(value):
    try:
        value = float(value)
    except (ValueError, TypeError):
        return None
    return value if math.isfinite(value) else None


def safe_measurements(rows):
    result = defaultdict(list)
    for row in rows:
        if row["phase"] != "Liquid" or row["is_mixture"] != "false" or not row["doi"]:
            continue
        prop = row["property"]
        if prop not in ("density", "refractive_index"):
            continue
        if prop == "refractive_index" and "na d-line" not in row["property_raw"].lower():
            continue
        t, v = number(row["temperature_K"]), number(row["value"])
        if t is not None and v is not None and v > 0:
            result[row["inchikey"], prop].append((t, v, row["doi"], row["source_file"]))
    return result


def coverage(core, measurements, tolerance):
    result = []
    for compound in core:
        key, target = compound["inchikey"], number(compound["T_K"])
        if target is None:
            continue
        candidates = {
            prop: [m for m in measurements.get((key, prop), []) if abs(m[0] - target) <= tolerance]
            for prop in ("density", "refractive_index")
        }
        pairs = [
            (d, n)
            for d in candidates["density"]
            for n in candidates["refractive_index"]
            if abs(d[0] - n[0]) <= tolerance
        ]
        if pairs:
            density, nd = min(
                pairs, key=lambda p: (max(abs(m[0] - target) for m in p), p[0][2] != p[1][2], p)
            )
            result.append({"inchikey": key, "target_T_K": target, "density": density, "nD": nd})
    return result


if __name__ == "__main__":
    core, scan = read(CORE), read(SCAN)
    measurements = safe_measurements(scan)
    panels = {str(t): coverage(core, measurements, t) for t in (0.01, 0.5, 1.0)}
    doc = {
        "core": len(core),
        "coverage": {t: len(rows) for t, rows in panels.items()},
        "panels": panels,
        "static_pure_phase_counts": dict(
            Counter(
                row["phase"]
                for row in scan
                if row["is_mixture"] == "false" and row["property"] == "dielectric_constant_static"
            )
        ),
    }
    out = ROOT / "outputs/b753_liquid"
    out.mkdir(exist_ok=True)
    (out / "temperature_match_audit.json").write_text(json.dumps(doc, indent=2), encoding="utf8")
    print(doc["coverage"], doc["static_pure_phase_counts"])
