"""Regression cases for corrected conformer values and measurement admission."""

import importlib.util
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SPEC = importlib.util.spec_from_file_location(
    "b773_feature_assembly", ROOT / "scripts/b773_corrected_transfer/assemble_corrected_features.py"
)
ASSEMBLY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ASSEMBLY)


def conformer(**changes):
    return {
        "run": "salt_1",
        "energy_hartree": "-1.0",
        "dipole_D": "2.0",
        "isotropic_polarizability_au": "10.0",
        **changes,
    }


def identity(**changes):
    return {
        "inchikey": "salt-key",
        "salt_id": "canonical-salt",
        "structural_encoding": "explicit_ions",
        "source_label_identity_status": "SOURCE_ENDPOINT_ADMISSION_SEPARATE",
        **changes,
    }


def measurement(**changes):
    return {
        "measurement_id": "measurement-1",
        "frozen_inchikey": "salt-key",
        "salt_id": "canonical-salt",
        "endpoint_id": "EPS_RELAX_0",
        "admission": "ADMITTED",
        "system_type": "pure_ionic_liquid",
        "phase": "liquid",
        "T_K": "298.15",
        "value": "10.0",
        "doi": "10.test/source",
        **changes,
    }


def test_valid_zero_dipole_is_retained():
    result = ASSEMBLY.assemble([conformer(dipole_D="0")])
    assert result["A2_dipole_D"] == 0.0
    assert result["A3_dipole_mean"] == 0.0
    assert result["A3_S_mu"] == ""
    assert result["n_corrected_conformers"] == 1
    assert result["n_excluded_conformers"] == 0


@pytest.mark.parametrize(
    ("changes", "reason"),
    [
        ({"energy_hartree": "nan"}, "MISSING_OR_NONFINITE_ENERGY"),
        ({"energy_hartree": "inf"}, "MISSING_OR_NONFINITE_ENERGY"),
        ({"dipole_D": ""}, "MISSING_OR_NONFINITE_DIPOLE"),
        ({"dipole_D": "inf"}, "MISSING_OR_NONFINITE_DIPOLE"),
        ({"dipole_D": "-2"}, "NEGATIVE_DIPOLE"),
        ({"isotropic_polarizability_au": "nan"}, "MISSING_OR_NONFINITE_POLARIZABILITY"),
        ({"isotropic_polarizability_au": "0"}, "NONPOSITIVE_POLARIZABILITY"),
        ({"isotropic_polarizability_au": "-2"}, "NONPOSITIVE_POLARIZABILITY"),
    ],
)
def test_invalid_conformer_is_publicly_excluded(changes, reason):
    result = ASSEMBLY.assemble([conformer(**changes)])
    assert result["n_submitted_conformers"] == 1
    assert result["n_corrected_conformers"] == 0
    assert result["n_excluded_conformers"] == 1
    assert reason in result["conformer_exclusions"][0]["reasons"]
    assert "A2_dipole_D" not in result


def test_one_valid_mask_is_used_for_all_features():
    result = ASSEMBLY.assemble(
        [
            conformer(run="valid", energy_hartree="-1"),
            conformer(
                run="bad", energy_hartree="-10", dipole_D="", isotropic_polarizability_au="-3"
            ),
        ]
    )
    assert result["A2_selected_run"] == "valid"
    assert result["A2_dipole_D"] == 2.0
    assert result["A3_alpha_mean"] == 10.0
    assert result["n_submitted_conformers"] == 2
    assert result["n_corrected_conformers"] == 1
    assert result["n_excluded_conformers"] == 1


def test_existing_valid_feature_values_are_preserved():
    result = ASSEMBLY.assemble(
        [
            conformer(energy_hartree="-2", dipole_D="2", isotropic_polarizability_au="10"),
            conformer(energy_hartree="-1", dipole_D="4", isotropic_polarizability_au="14"),
        ]
    )
    assert result["A2_dipole_D"] == 2.0
    assert result["A2_alpha_au"] == 10.0
    assert result["A3_dipole_mean"] == 3.0
    assert result["A3_dipole_sigma"] == 1.0
    assert result["A3_S_mu"] == 0.333
    assert result["A3_alpha_mean"] == 12.0
    assert result["A3_alpha_sigma"] == 2.0


@pytest.mark.parametrize(
    ("changes", "reason"),
    [
        ({"endpoint_id": "EPS_REAL_F"}, "WRONG_ENDPOINT"),
        ({"admission": "QUARANTINED"}, "SOURCE_NOT_ADMITTED"),
        ({"system_type": "electrolyte_solution"}, "WRONG_SYSTEM_TYPE"),
        ({"phase": ""}, "MISSING_OR_NONLIQUID_PHASE"),
        ({"T_K": "310"}, "TEMPERATURE_OUTSIDE_PRIMARY_WINDOW"),
        ({"value": "nan"}, "INVALID_PERMITTIVITY"),
    ],
)
def test_label_admission_keeps_disposition_for_each_row(changes, reason):
    admitted, audit = ASSEMBLY.select_labels([measurement(**changes)], [identity()], {"salt-key"})
    assert admitted == []
    assert len(audit) == 1
    assert reason in audit[0]["reasons"]


def test_canonical_identity_links_a_label_without_frozen_key():
    admitted, audit = ASSEMBLY.select_labels(
        [measurement(frozen_inchikey="")], [identity()], {"salt-key"}
    )
    assert len(admitted) == 1
    assert admitted[0]["inchikey"] == "salt-key"
    assert audit[0]["admitted"] is True


def test_conflicting_identity_mappings_are_excluded():
    admitted, audit = ASSEMBLY.select_labels(
        [measurement(salt_id="other-canonical")],
        [identity(), identity(inchikey="other-key", salt_id="other-canonical")],
        {"salt-key", "other-key"},
    )
    assert admitted == []
    assert "CONFLICTING_IDENTITY_MAPPINGS" in audit[0]["reasons"]


def test_neutral_encoding_and_label_conflict_are_excluded():
    for changed, reason in [
        ({"structural_encoding": "neutral_fragment_pair"}, "UNRESOLVED_IONIC_IDENTITY"),
        (
            {"source_label_identity_status": "PRIMARY_LABEL_IDENTITY_CONFLICT"},
            "LABEL_STRUCTURE_CONFLICT",
        ),
    ]:
        admitted, audit = ASSEMBLY.select_labels(
            [measurement()], [identity(**changed)], {"salt-key"}
        )
        assert admitted == []
        assert reason in audit[0]["reasons"]


def test_multiple_source_measurements_are_retained():
    admitted, audit = ASSEMBLY.select_labels(
        [
            measurement(),
            measurement(measurement_id="measurement-2", value="12", doi="10.test/independent"),
        ],
        [identity()],
        {"salt-key"},
    )
    assert len(admitted) == 2
    assert {row["value"] for row in admitted} == {"10.0", "12"}
    assert all(row["admitted"] for row in audit)
