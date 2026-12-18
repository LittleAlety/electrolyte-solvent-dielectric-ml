"""Separate source-backed ionic views without changing model admission."""

import importlib.util
import json
import shutil
from collections import Counter
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCRIPT = ROOT / "scripts/b771_independent_data/register_ionic_views_20261215.py"


@pytest.fixture
def views():
    spec = importlib.util.spec_from_file_location("ionic_views_1215", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_four_views_have_explicit_bounded_record_counts(views):
    expected = {"IONIC_STATIC_V77": 48, "IONIC_SPECTRAL_V77": 1152,
                "IONIC_LIQUID_PROPERTIES_V77": 78, "IONIC_STRUCTURE_DYNAMICS_V77": 93}
    for name, count in expected.items():
        assert len(views.load_view(ROOT, name)) == count


def test_static_source_admission_does_not_bypass_formal_cohort_gate(views):
    rows = views.load_view(ROOT, "IONIC_STATIC_V77")
    assert len({x["source_row"]["measurement_id"] for x in rows}) == 48
    assert sum(x["cohort_context"]["formal_eligible"] == "True" for x in rows) == 19
    assert all(x["source_row"]["admission"] == "ADMITTED" for x in rows)
    for row in rows:
        assert row["value"] == row["source_row"]["value"]
        if not any(row["source_row"].get(k) for k in views.WATER_FIELDS):
            assert row["water_statement"] == {}
            assert row["water_status"] == "UNKNOWN_NOT_ZERO"


def test_spectral_extrapolations_and_source_mixtures_are_not_relabelled(views):
    rows = views.load_view(ROOT, "IONIC_SPECTRAL_V77")
    assert {x["endpoint_id"] for x in rows} == {"EPS_REAL_F"}
    assert all(float(x["frequency_hz"]) > 0 for x in rows)
    curves = Counter(x["source_curve_group"] for x in rows)
    assert len(curves) == 64 and set(curves.values()) == {18}
    assert sum(x["source_row"]["sample_type"] != "nominal_neat_ionic_liquid" for x in rows) == 36
    assert all(x["phase"] is None for x in rows)


def test_liquid_units_and_missing_cells_stay_as_reported(views):
    rows = views.load_view(ROOT, "IONIC_LIQUID_PROPERTIES_V77")
    assert Counter(x["endpoint_id"] for x in rows) == {
        "DENSITY": 24, "VISCOSITY": 25,
        "REFRACTIVE_INDEX_SQUARED": 11, "CONDUCTIVITY_DC": 18,
    }
    assert {x["unit"] for x in rows if x["endpoint_id"] == "VISCOSITY"} == {"Pa s", "mPa s"}
    for row in rows:
        assert row["value"] == row["source_row"][row["value_column"]]
        assert row["value"] != ""
        assert row["doi"] and row["team_id"] and row["original_locator"]


def test_dynamics_fit_parameters_are_not_independent_static_predictors(views):
    rows = views.load_view(ROOT, "IONIC_STRUCTURE_DYNAMICS_V77")
    target = [x for x in rows if x["target_derived_feature"]]
    nmr = [x for x in rows if x["endpoint_id"] == "NMR_ROTATIONAL_TIME"]
    assert len(target) == 82 and len(nmr) == 11
    assert all(x["predictive_use"] == "FORBIDDEN_FOR_SAME_RESPONSE_PREDICTION" for x in target)
    assert all(x["unit"] == "ps" and not x["target_derived_feature"] for x in nmr)
    assert not any("SELF_DIFFUSION" in x["endpoint_id"] for x in rows)


def test_source_byte_drift_rejects_before_materializing_view(views, monkeypatch):
    target = (ROOT / views.SOURCE_PATHS["static"]).resolve()
    original = Path.read_bytes

    def changed(path):
        raw = original(path)
        return raw + b"drift" if path.resolve() == target else raw

    monkeypatch.setattr(Path, "read_bytes", changed)
    with pytest.raises(ValueError, match="Source hash"):
        views.load_view(ROOT, "IONIC_STATIC_V77")


def test_unknown_dataset_never_becomes_an_arbitrary_source_reader(views):
    with pytest.raises(ValueError, match="Unknown dataset"):
        views.load_view(ROOT, "../../another-file")


def test_view_metadata_drift_is_rejected_before_source_materialization(views, tmp_path):
    source = ROOT / views.BASE / getattr(views, "CANDIDATE", "candidate_v1")
    directory = tmp_path / "altered_view"
    shutil.copytree(source, directory)
    path = directory / "IONIC_STATIC_V77.json"
    data = json.loads(path.read_bytes())
    data["status"] = "APPROVED_WITHOUT_INDEPENDENT_REVIEW"
    path.write_text(json.dumps(data), encoding="utf8")
    with pytest.raises(ValueError, match="Snapshot"):
        views.load_view(ROOT, "IONIC_STATIC_V77", directory)


def test_conductivity_uses_its_own_reported_locator_not_parent_dielectric_table(views):
    rows = [x for x in views.load_view(ROOT, "IONIC_LIQUID_PROPERTIES_V77")
            if x["source_id"] == "primary_context"]
    assert len(rows) == 7
    for row in rows:
        assert row["endpoint_id"] == "CONDUCTIVITY_DC"
        assert row["original_locator"] == row["source_row"]["conductivity_note"]
        assert "Supplement S1" in row["original_locator"]
