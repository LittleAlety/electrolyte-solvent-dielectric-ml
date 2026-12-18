import csv
import importlib.util
from pathlib import Path

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def load_module(filename):
    path = ROOT / "scripts/b760_ionic_data" / filename
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


database = load_module("build_database.py")
huang = load_module("audit_huang.py")


def observation(**overrides):
    row = {
        "measurement_id": "measurement",
        "experiment_id": "event",
        "doi": "10.0000/source",
        "team_id": "team",
        "salt_id": "salt",
        "frozen_inchikey": "",
        "original_locator": "Table 1, row 1",
        "phase": "Liquid",
        "measurement_method": "dielectric dispersion fit",
        "dc_treatment": "subtracted",
        "electrode_treatment": "excluded",
        "system_type": "pure_ionic_liquid",
        "endpoint_id": "EPS_RELAX_0",
        "admission": "ADMITTED",
        "value": "13.0",
        "T_K": "298.15",
    }
    return {**row, **overrides}


def test_admission_distinguishes_static_from_finite_frequency_and_melt(tmp_path):
    rows = [
        observation(),
        observation(endpoint_id="EPS_REAL_F"),
        observation(system_type="molten_salt"),
        observation(system_type="electrolyte_solution"),
        observation(endpoint_id="EPS_POLY_0"),
        observation(electrode_treatment=""),
        observation(value="NaN"),
        observation(T_K="310"),
    ]
    source = tmp_path / "input.csv"
    database.write(source, rows, tuple(rows[0]))
    actual = list(database.normalize([source]))
    assert sum(not reason for _, reason in actual) == 1
    assert "MISSING_REQUIRED:electrode_treatment" == actual[5][1]


def test_overlap_counts_independent_teams_and_conditions():
    source = observation(doi="a", team_id="a", experiment_id="a")
    mirror = observation(doi="b", team_id="b", experiment_id="a")
    same_team = observation(doi="c", team_id="a", experiment_id="c")
    new = observation(doi="d", team_id="d", experiment_id="d", value="14.2")
    warm = observation(doi="e", team_id="e", experiment_id="e", T_K="299")
    matched = list(database.overlaps([source, mirror, same_team, new, warm]))
    assert not any(r["doi_1"] == "a" and r["doi_2"] in {"b", "c", "e"} for r in matched)
    assert any(
        r["doi_1"] == "a" and r["doi_2"] == "d" and r["epsilon_2_minus_1"] == 1.2 for r in matched
    )


def test_frozen_thermoml_primary_label_conflict_is_retained():
    with huang.PREDICTIONS.open(encoding="utf-8", newline="") as stream:
        frozen = {
            row["inchikey"]: row for row in csv.DictReader(stream) if row["stratum"] == "salt"
        }
    rows = huang.audit(huang.XML, frozen)
    assert len(rows) == 27
    assert sum(r["admission"] == "QUARANTINED" for r in rows) == 1
    conflict = next(r for r in rows if "SULFONATE" in r["reason"])
    assert conflict["value"] == 30.0
    assert conflict["frozen_inchikey"] == "JYPJLAPMBJKRDG-UHFFFAOYSA-M"
