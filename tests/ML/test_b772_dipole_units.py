"""Regression checks for ORCA dipole units using the printed Debye magnitude."""

import importlib.util
import math
from pathlib import Path

MODULE = (
    __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b772_multiconformer_orca/postprocess_orca.py"
)
SPEC = importlib.util.spec_from_file_location("b772_postprocess", MODULE)
PARSER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PARSER)


def test_atomic_unit_components_are_converted_to_debye(tmp_path):
    log = tmp_path / "job.out"
    log.write_text(
        "Total Dipole Moment : 1.000000 0.000000 0.000000\nMagnitude (Debye) : 2.541746473\n",
        encoding="utf8",
    )
    result = PARSER.parse_output(log)
    assert result["dipole_components_au"] == [1.0, 0.0, 0.0]
    assert math.isclose(result["dipole_components_D"][0], 2.541746473)
    assert math.isclose(result["dipole_magnitude_D"], 2.541746473)
    assert result["dipole_unit_consistent"] is True


def test_inconsistent_printed_magnitude_is_flagged(tmp_path):
    log = tmp_path / "job.out"
    log.write_text(
        "Total Dipole Moment : 1.000000 0.000000 0.000000\nMagnitude (Debye) : 1.000000\n",
        encoding="utf8",
    )
    assert PARSER.parse_output(log)["dipole_unit_consistent"] is False


def test_missing_printed_magnitude_uses_converted_vector(tmp_path):
    log = tmp_path / "job.out"
    log.write_text("Total Dipole Moment : 0.000000 2.000000 0.000000\n", encoding="utf8")
    result = PARSER.parse_output(log)
    assert math.isclose(result["dipole_magnitude_D"], 5.083492946)
    assert result["dipole_unit_consistent"] is None
