"""UER v1.0 physical contracts: independent destructive tests (WP UER014-023)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from uer.contracts import (  # noqa: E402
    ContractError, EV_PER_HARTREE, KCAL_PER_HARTREE, ExperimentalCondition,
    convert_density, convert_dipole, convert_energy, convert_viscosity,
    electron_count, eligible_for_primary, geometry_hash_is_well_formed,
    reject_target_contamination, roundtrip_ok, same_conformer,
    validate_composition, validate_electronic_state, validate_microstate_record,
    assert_no_salt_mixing, forbidden_mixing,
)


class TestElectronicState:
    def test_electron_count(self):
        # water: 8 + 2*1 = 10 electrons, neutral
        assert electron_count([8, 1, 1], 0) == 10
        assert electron_count([8, 1, 1], 1) == 9

    def test_multiplicity_parity_valid(self):
        validate_electronic_state(10, 1)   # closed shell singlet
        validate_electronic_state(9, 2)    # radical doublet
        validate_electronic_state(8, 3)    # triplet with 8 electrons OK? 8-2=6 even -> ok

    def test_multiplicity_parity_invalid(self):
        with pytest.raises(ContractError):
            validate_electronic_state(10, 2)   # singlet? 10-1=9 odd
        with pytest.raises(ContractError):
            validate_electronic_state(9, 1)    # 9-0 odd
        with pytest.raises(ContractError):
            validate_electronic_state(2, 5)    # more unpaired than electrons

    def test_negative_electrons_rejected(self):
        with pytest.raises(ContractError):
            electron_count([1], 2)


class TestIdentity:
    def test_microstate_record_ok(self):
        rec = {"microstate_id": "MS-1", "molecule_id": "MOL-1",
               "formal_charge": "0", "multiplicity": "1",
               "identity_status": "resolved"}
        assert validate_microstate_record(rec) == []

    def test_unknown_status_flagged(self):
        rec = {"microstate_id": "MS-1", "molecule_id": "MOL-1",
               "formal_charge": "0", "multiplicity": "1",
               "identity_status": "whatever"}
        assert validate_microstate_record(rec)

    def test_bad_charge_flagged(self):
        rec = {"microstate_id": "MS-1", "molecule_id": "MOL-1",
               "formal_charge": "x", "multiplicity": "1",
               "identity_status": "resolved"}
        assert validate_microstate_record(rec)

    def test_no_salt_mixing(self):
        rows = [{"molecule_id": "A", "entity_type": "neutral_single"},
                {"molecule_id": "B", "entity_type": "salt_or_ion_pair"}]
        assert assert_no_salt_mixing(rows) == ["B"]


class TestUnits:
    def test_energy_roundtrip(self):
        for v in [1.0, 5.5, 3.2]:
            assert roundtrip_ok(v, "eV", "kcal/mol", convert_energy)
            assert roundtrip_ok(v, "kcal/mol", "a.u.", convert_energy)
            assert roundtrip_ok(v, "a.u.", "eV", convert_energy)

    def test_known_energy_values(self):
        assert abs(convert_energy(1.0, "a.u.", "eV") - EV_PER_HARTREE) < 1e-9
        assert abs(convert_energy(1.0, "a.u.", "kcal/mol") - KCAL_PER_HARTREE) < 1e-9
        assert abs(convert_energy(1.0, "eV", "kcal/mol") - 23.0605478306) < 1e-6

    def test_dipole_roundtrip(self):
        assert roundtrip_ok(1.0, "D", "a.u.", convert_dipole)

    def test_viscosity_density(self):
        assert convert_viscosity(1.0, "cP", "Pa s") == pytest.approx(1e-3)
        assert convert_density(1.0, "g/cm3", "kg/m3") == pytest.approx(1000.0)

    def test_bad_unit_rejected(self):
        with pytest.raises(ContractError):
            convert_energy(1.0, "J", "eV")

    def test_geometry_hash(self):
        assert geometry_hash_is_well_formed("a" * 64)
        assert not geometry_hash_is_well_formed("abc")
        assert not geometry_hash_is_well_formed("g" * 64)


class TestConditions:
    def test_static_condition(self):
        c = ExperimentalCondition(T_K=298.15, pressure_Pa=101325.0,
                                  phase="liquid", frequency_semantics="static")
        assert c.is_static

    def test_finite_condition(self):
        c = ExperimentalCondition(T_K=300.0, phase="liquid",
                                  frequency_Hz=1e6, frequency_semantics="finite")
        assert not c.is_static

    def test_static_with_nonzero_frequency_rejected(self):
        with pytest.raises(ContractError):
            ExperimentalCondition(frequency_Hz=1e3, frequency_semantics="static")

    def test_finite_without_frequency_rejected(self):
        with pytest.raises(ContractError):
            ExperimentalCondition(frequency_semantics="finite")

    def test_bad_phase(self):
        with pytest.raises(ContractError):
            ExperimentalCondition(phase="plasma")

    def test_composition_mole_basis(self):
        validate_composition({"A": 0.3, "B": 0.7}, "mole")
        with pytest.raises(ContractError):
            validate_composition({"A": 0.3, "B": 0.7}, "mass")

    def test_composition_sum_not_one(self):
        with pytest.raises(ContractError):
            validate_composition({"A": 0.3, "B": 0.3}, "mole")

    def test_mole_volume_mixing_detected(self):
        assert forbidden_mixing({"A": 0.5, "B": 0.5}, "mole",
                                {"A": 0.2, "B": 0.8}, "volume")


class TestAdmission:
    def test_primary_eligible(self):
        assert eligible_for_primary("QC-A", True, "resolved")
        assert not eligible_for_primary("QC-B", True, "resolved")
        assert not eligible_for_primary("QC-A", False, "resolved")
        assert not eligible_for_primary("QC-A", True, "tautomer_conflict_unresolved")

    def test_target_contamination(self):
        recs = [{"feature_id": "f1", "uses_target": "false"},
                {"feature_id": "f2", "uses_target": "true"}]
        assert reject_target_contamination(recs) == ["f2"]

    def test_same_conformer(self):
        a = {"microstate_id": "MS1", "geometry_sha256": "a" * 64, "context_id": "C"}
        b = dict(a)
        c = dict(a, geometry_sha256="b" * 64)
        assert same_conformer(a, b)
        assert not same_conformer(a, c)
