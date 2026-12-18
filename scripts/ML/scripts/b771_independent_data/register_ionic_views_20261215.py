"""Register four lazy, source-hashed views without changing scientific admission."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = Path("outputs/b771_independent_data/dataset_views_20261215_v1")
CANDIDATE = "candidate_v3"
SOURCE_PATHS = {
    "static": "data/ionic_database/normalized/measurements.csv",
    "spectral": "outputs/b760_ionic_data/bennett2019_table_2_to_6.csv",
    "naka_observables": "outputs/b760_ionic_data/nakamura_liquid_observables.csv",
    "naka_context": "outputs/b760_ionic_data/nakamura_measurements.csv",
    "primary_properties": "outputs/b760_ionic_data/primary_sources_liquid_properties.csv",
    "primary_context": "outputs/b760_ionic_data/primary_sources_measurements.csv",
    "cohort_context": "outputs/b779_multiscale_evaluation/final/evidence_package_20261214_v1/candidate_v2/DATA_PROVENANCE.csv",
}
COUNTS = {"IONIC_STATIC_V77": 48, "IONIC_SPECTRAL_V77": 1152,
          "IONIC_LIQUID_PROPERTIES_V77": 78, "IONIC_STRUCTURE_DYNAMICS_V77": 93}
WATER_FIELDS = (
    "water_value", "water_ppm", "water_limit_reported", "water_method",
    "water_content_mass_fraction", "water_limit_ppm", "water_basis",
)
PARAMETERS = (
    ("tau1_ps", "RELAXATION_TIME_1", "ps"),
    ("tau2_ps", "RELAXATION_TIME_2", "ps"),
    ("tau3_ns", "RELAXATION_TIME_3", "ns"),
    ("cole_cole_beta", "COLE_COLE_BETA", "1"),
    ("relaxation_strength_1", "RELAXATION_STRENGTH_1", "1"),
    ("relaxation_strength_2", "RELAXATION_STRENGTH_2", "1"),
    ("relaxation_strength_3", "RELAXATION_STRENGTH_3", "1"),
    ("epsilon_high_frequency_fit", "FITTED_EPS_INF", "1"),
)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _sources(root, bindings=None):
    tables, actual = {}, {}
    if bindings is not None and set(bindings) != set(SOURCE_PATHS):
        raise ValueError("Source binding set differs")
    for key, relative in SOURCE_PATHS.items():
        path = (root / relative).resolve()
        if not path.is_relative_to(root.resolve()):
            raise ValueError("Source escapes repository")
        raw = path.read_bytes()
        actual[key] = {"path": relative, "sha256": sha(raw), "bytes": len(raw)}
        if bindings is not None and bindings[key] != actual[key]:
            raise ValueError(f"Source hash/path/size drift: {key}")
        tables[key] = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")))
    return tables, actual


def _unique(rows, key):
    result = {}
    for number, row in enumerate(rows, 1):
        if not row[key] or row[key] in result:
            raise ValueError(f"Missing or duplicate context identity: {key}")
        result[row[key]] = (number, row)
    return result


def _emit(source, number, row, endpoint, column, unit, *, parent=None,
          parent_ref=None, target_derived=False, cohort=None):
    context = parent or row
    if parent is not None:
        for key in ("doi", "salt_id", "T_K", "experiment_id"):
            if row.get(key) and parent.get(key) and row[key] != parent[key]:
                raise ValueError(f"Parent identity/condition mismatch: {key}")
    water = {key: context[key] for key in WATER_FIELDS if context.get(key)}
    water.update({key: row[key] for key in WATER_FIELDS if row.get(key)})
    frequency = (row.get("frequency_hz") or row.get("frequency_Hz") or None
                 if endpoint in {"EPS_RELAX_0", "EPS_REAL_F"} else None)
    curve = None
    if endpoint == "EPS_REAL_F":
        curve = json.dumps([row[key] for key in (
            "doi", "table_number", "paper_page", "salt_label", "temperature_K_table")])
    return {
        "trace_id": f"{source}:{number}:{column}", "source_id": source,
        "csv_record_number": number, "value_column": column,
        "value": row[column], "endpoint_id": endpoint, "unit": unit,
        "source_row": dict(row), "context_source": parent_ref,
        "original_measurement_id": row.get("measurement_id") or row.get("parent_measurement_id"),
        "experiment_id": context.get("experiment_id") or None,
        "doi": row.get("doi") or context.get("doi"),
        "team_id": row.get("team_id") or context.get("team_id") or None,
        "temperature_K": row.get("T_K") or row.get("temperature_K_table") or context.get("T_K"),
        "frequency_hz": frequency, "source_curve_group": curve,
        "phase": row.get("phase") or context.get("phase") or None,
        "water_statement": water, "water_status": "REPORTED_AS_STATED" if water else "UNKNOWN_NOT_ZERO",
        "original_locator": (row.get("conductivity_note") if column == "conductivity_dc_S_m" else None)
                            or row.get("original_locator") or context.get("original_locator") or (
            f"Table {row['table_number']}, paper page {row['paper_page']}" if "table_number" in row else None),
        "source_url": row.get("source_url") or context.get("source_url") or None,
        "source_pdf_sha256_as_reported": row.get("source_sha256") or context.get("source_sha256") or None,
        "mirror_of": row.get("mirror_of") or "NOT_REPORTED",
        "reuses_sample_of": row.get("reuses_sample_of") or "NOT_REPORTED",
        "derived_from": {"source_id": source, "csv_record_number": number,
                         "relation": "JOINT_DIELECTRIC_FIT" if target_derived else "DIRECT_SOURCE_FIELD"},
        "source_lineage_note": context.get("lineage_note") or context.get("independence_scope") or None,
        "target_derived_feature": target_derived,
        "predictive_use": "FORBIDDEN_FOR_SAME_RESPONSE_PREDICTION" if target_derived
                          else "NOT_AUTOMATIC_MODEL_ADMISSION",
        "cohort_context": dict(cohort or {}),
    }


def _assemble(name, tables):
    if name not in COUNTS:
        raise ValueError("Unknown dataset")
    result = []
    if name == "IONIC_STATIC_V77":
        context = _unique([x for x in tables["cohort_context"]
                           if x["record_kind"] == "static_input_measurement"], "measurement_id")
        for number, row in enumerate(tables["static"], 1):
            _, parent = context[row["measurement_id"]]
            if row["endpoint_id"] != "EPS_RELAX_0" or any(parent[key] != value for key, value in row.items()):
                raise ValueError("Static context is not the same frozen source row")
            result.append(_emit("static", number, row, "EPS_RELAX_0", "value", "1", cohort={
                key: parent[key] for key in (
                    "formal_eligible", "formal_reason", "historical_eligible", "gas_admitted",
                    "carrier_relation", "carrier_source_doi", "carrier_new_independent_experiments")}))
    elif name == "IONIC_SPECTRAL_V77":
        for number, row in enumerate(tables["spectral"], 1):
            if row["endpoint_id"] == "EPS_REAL_F":
                if not float(row["frequency_Hz"]) > 0:
                    raise ValueError("Real-frequency row has no positive frequency")
                result.append(_emit("spectral", number, row, "EPS_REAL_F", "epsilon_real", "1"))
            elif row["endpoint_id"] != "EPS_POLY_EXTRAP_0":
                raise ValueError("Unexpected spectral endpoint; do not silently discard")
    else:
        naka = _unique(tables["naka_context"], "experiment_id")
        for number, row in enumerate(tables["naka_observables"], 1):
            is_nmr = row["endpoint_id"] == "NMR_ROTATIONAL_TIME"
            if is_nmr != (name == "IONIC_STRUCTURE_DYNAMICS_V77"):
                continue
            index, parent = naka[row["experiment_id"]]
            result.append(_emit("naka_observables", number, row, row["endpoint_id"], "value", row["unit"],
                                parent=parent, parent_ref={"source_id": "naka_context", "csv_record_number": index}))
        for number, row in enumerate(tables["naka_context"], 1):
            fields = PARAMETERS if name == "IONIC_STRUCTURE_DYNAMICS_V77" else (
                ("conductivity_S_per_m", "CONDUCTIVITY_DC", "S/m"),)
            for field, endpoint, unit in fields:
                if row[field]:
                    result.append(_emit("naka_context", number, row, endpoint, field, unit,
                                        target_derived=name == "IONIC_STRUCTURE_DYNAMICS_V77"))
        if name == "IONIC_LIQUID_PROPERTIES_V77":
            primary = _unique(tables["primary_context"], "measurement_id")
            seen = set()
            for number, row in enumerate(tables["primary_properties"], 1):
                index, parent = primary[row["parent_measurement_id"]]
                parent_ref = {"source_id": "primary_context", "csv_record_number": index}
                for field, endpoint, unit in (("density_g_cm3", "DENSITY", "g/cm3"),
                                               ("viscosity_mPa_s", "VISCOSITY", "mPa s")):
                    if row[field]:
                        result.append(_emit("primary_properties", number, row, endpoint, field, unit,
                                            parent=parent, parent_ref=parent_ref))
                if index in seen:
                    raise ValueError("Repeated primary context would duplicate conductivity")
                seen.add(index)
                if parent["conductivity_dc_S_m"]:
                    result.append(_emit("primary_context", index, parent, "CONDUCTIVITY_DC",
                                        "conductivity_dc_S_m", "S/m"))
    if len(result) != COUNTS[name] or len({x["trace_id"] for x in result}) != len(result):
        raise ValueError("Dataset count or source-field uniqueness differs")
    return result


def load_view(root, name, directory=None):
    """Materialize a source-backed view in memory; no source files are written."""
    if name not in COUNTS:
        raise ValueError("Unknown dataset")
    root = Path(root)
    directory = Path(directory) if directory is not None else root / BASE / CANDIDATE
    registry = json.loads((directory / "DATASET_REGISTRY.json").read_bytes())
    if (registry["schema"] != "v77.ionic_view_registry/20261215-v1"
            or registry["status"] != "LOCAL_SOURCE_VIEWS_PENDING_INDEPENDENT_REVIEW"
            or set(registry["views"]) != set(COUNTS)
            or registry["generator_sha256"] != sha(Path(__file__).read_bytes())):
        raise ValueError("Snapshot registry/generator drift")
    record = registry["views"][name]
    raw = (directory / f"{name}.json").read_bytes()
    if (record["file"] != f"{name}.json" or record["record_count"] != COUNTS[name]
            or record["sha256"] != sha(raw)):
        raise ValueError("Snapshot view metadata hash drift")
    data = json.loads(raw)
    if (data["schema"] != "v77.ionic_source_view/20261215-v1" or data["name"] != name
            or data["recipe"] != name or data["record_count"] != COUNTS[name]
            or data["status"] != "LOCAL_SOURCE_VIEW_PENDING_INDEPENDENT_REVIEW"
            or data["new_repository_measurements"] != 0):
        raise ValueError("Dataset schema/recipe/count differs")
    tables, _ = _sources(root, data["sources"])
    return _assemble(name, tables)


def build(root, output):
    root, output = Path(root), Path(output)
    if output.exists():
        raise ValueError("Immutable view directory already exists")
    tables, bindings = _sources(root)
    views = {}
    for name in COUNTS:
        rows = _assemble(name, tables)
        views[name] = {"schema": "v77.ionic_source_view/20261215-v1", "name": name,
            "status": "LOCAL_SOURCE_VIEW_PENDING_INDEPENDENT_REVIEW", "recipe": name,
            "sources": bindings, "record_count": len(rows), "new_repository_measurements": 0,
            "endpoint_counts": dict(Counter(x["endpoint_id"] for x in rows)),
            "water_unknown_records": sum(not x["water_statement"] for x in rows),
            "phase_unknown_records": sum(x["phase"] is None for x in rows),
            "target_derived_feature_records": sum(x["target_derived_feature"] for x in rows),
            "policy": "Lazy source-field views, not additional independent experiments or formal model admission. "
                      "Missing phase/water stays unknown; raw values/units remain unchanged; datasets overlap. "
                      "EPS_POLY_EXTRAP_0 excluded from measured spectral view and never added to static view. "
                      "NMR rotational times are not translational self-diffusion. Joint dielectric-fit parameters "
                      "are forbidden as predictors of the same static response.",
            "spectral_excluded_extrapolation_rows": 64 if name == "IONIC_SPECTRAL_V77" else None}
    _sources(root, bindings)
    output.mkdir(parents=True)
    for name, data in views.items():
        with (output / f"{name}.json").open("x", encoding="utf8", newline="\n") as stream:
            stream.write(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    registry = {"schema": "v77.ionic_view_registry/20261215-v1",
                "status": "LOCAL_SOURCE_VIEWS_PENDING_INDEPENDENT_REVIEW",
                "new_repository_measurements": 0, "counts_are_not_additive_experiments": True,
                "generator_sha256": sha(Path(__file__).read_bytes()),
                "views": {name: {"file": f"{name}.json", "sha256": sha((output / f"{name}.json").read_bytes()),
                                  "record_count": data["record_count"]} for name, data in views.items()}}
    with (output / "DATASET_REGISTRY.json").open("x", encoding="utf8", newline="\n") as stream:
        stream.write(json.dumps(registry, ensure_ascii=False, indent=2) + "\n")
    return registry


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / BASE / CANDIDATE)
    args = parser.parse_args()
    print(json.dumps(build(ROOT, args.output), ensure_ascii=False, indent=2))
