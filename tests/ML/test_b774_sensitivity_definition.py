"""The S_mu coefficient of variation and relative range have distinct definitions."""

import csv
import importlib.util
import json
import math
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SPEC = importlib.util.spec_from_file_location(
    "b774_sensitivity", ROOT / "scripts/b774_ionic_descriptors/build_ionic_descriptors.py"
)
DESCRIPTORS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(DESCRIPTORS)


def test_coefficient_of_variation_is_separate_from_range():
    result = DESCRIPTORS.dipole_statistics([1.0, 2.0, 3.0])
    assert result["dipole_sensitivity_S_mu"] == pytest.approx(math.sqrt(2 / 3) / 2, abs=5e-5)
    assert result["dipole_range_over_mean"] == 1.0


def test_zero_mean_has_undefined_normalized_sensitivity():
    result = DESCRIPTORS.dipole_statistics([0.0, 0.0])
    assert result["dipole_sensitivity_S_mu"] == ""
    assert result["dipole_range_over_mean"] == ""


def test_single_conformer_preserves_unknown_coefficient_of_variation():
    result = DESCRIPTORS.dipole_statistics([3.0])
    assert result["dipole_sensitivity_S_mu"] == ""
    assert result["dipole_range_over_mean"] == 0.0


@pytest.mark.parametrize("values", [[float("nan")], [float("inf")], [-1.0, 2.0]])
def test_invalid_dipole_magnitudes_are_rejected(values):
    with pytest.raises(ValueError, match="finite nonnegative"):
        DESCRIPTORS.dipole_statistics(values)


def test_pilot_table_and_schema_preserve_both_formulas():
    with (
        ROOT / "outputs/b761_ionic_representation/m2_three_salt_pilot/conformer_descriptors.csv"
    ).open(encoding="utf8", newline="") as stream:
        pilot = list(csv.DictReader(stream))
    with (ROOT / "outputs/b774_ionic_descriptors/ionic_multiscale_descriptors_v77.csv").open(
        encoding="utf8", newline=""
    ) as stream:
        rows = list(csv.DictReader(stream))
    for salt in {row["inchikey"] for row in pilot}:
        values = [float(row["dipole_D"]) for row in pilot if row["inchikey"] == salt]
        expected = DESCRIPTORS.dipole_statistics(values)
        actual = next(row for row in rows if row["inchikey"] == salt)
        assert actual["descriptor_schema"] == "b774.ionic_descriptors/v2"
        assert float(actual["dipole_sensitivity_S_mu"]) == expected["dipole_sensitivity_S_mu"]
        assert float(actual["dipole_range_over_mean"]) == expected["dipole_range_over_mean"]
    document = json.loads(
        (ROOT / "outputs/b774_ionic_descriptors/b774_summary.json").read_text(encoding="utf8")
    )
    assert document["schema"] == "b774.ionic_descriptors/v2"
    assert "ddof=0" in document["descriptor_definitions"]["dipole_sensitivity_S_mu"]
    assert "dipole_range_over_mean" in document["migration_from_v1"]
