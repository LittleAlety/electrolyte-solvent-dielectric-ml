"""Regression checks for protocol admission, grouped scaling, and proton ownership."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


TRANSFER = module("scripts/b773_corrected_transfer/run_a0_a1.py", "audited_transfer")
GEOMETRY = module("scripts/b772_multiconformer_orca/diagnose_preflight_rejections.py", "proton_gate")


def fixtures():
    identity = {"inchikey": "test-salt", "salt_id": "canonical-test-salt",
                "structural_encoding": "explicit_ions", "source_label_identity_status": "VERIFIED",
                "frozen_smiles": "[Na+].[Cl-]", "cation_family": "metal", "anion_family": "halide"}
    label = {"measurement_id": "m1", "experiment_id": "e1", "doi": "10.1/test",
             "team_id": "test", "salt_id": "canonical-test-salt", "frozen_inchikey": "",
             "system_type": "pure_ionic_liquid", "phase": "liquid",
             "endpoint_id": "EPS_RELAX_0", "admission": "ADMITTED", "T_K": "298.15", "value": "8.0"}
    ledger = {"inchikey": "test-salt", "dipole_D": "0", "polarizability_au": "10"}
    return identity, label, ledger


def test_zero_dipole_and_canonical_identity_alias_are_valid():
    identity, label, ledger = fixtures()
    included, excluded = TRANSFER.cohort([label], [identity], [ledger])
    assert len(included) == 1
    assert excluded == []
    assert included[0]["features"][-2] == 0


@pytest.mark.parametrize(("field", "value", "reason"), [
    ("admission", "QUARANTINED", "LABEL_NOT_ADMITTED"),
    ("T_K", "320", "OUTSIDE_TEMPERATURE_WINDOW"),
    ("endpoint_id", "EPS_REAL_F", "WRONG_ENDPOINT"),
    ("system_type", "electrolyte_solution", "WRONG_SYSTEM_TYPE"),
    ("phase", "unknown", "LIQUID_PHASE_UNVERIFIED"),
])
def test_label_gate_is_enforced(field, value, reason):
    identity, label, ledger = fixtures()
    label[field] = value
    included, excluded = TRANSFER.cohort([label], [identity], [ledger])
    assert included == []
    assert excluded[0]["reason"] == reason


def test_inner_scaling_and_salt_groups_are_isolated(monkeypatch):
    fit_sizes = []
    original_fit = TRANSFER.StandardScaler.fit
    original_split = TRANSFER.GroupKFold.split

    def fit(scaler, X, *args, **kwargs):
        assert np.max(X) < 1e6
        fit_sizes.append(len(X))
        return original_fit(scaler, X, *args, **kwargs)

    def split(cv, X, y=None, groups=None):
        assert groups is not None
        for train, validation in original_split(cv, X, y, groups):
            assert set(np.asarray(groups)[train]).isdisjoint(np.asarray(groups)[validation])
            yield train, validation

    monkeypatch.setattr(TRANSFER.StandardScaler, "fit", fit)
    monkeypatch.setattr(TRANSFER.GroupKFold, "split", split)
    TRANSFER.ridge_fit_predict(np.arange(12).reshape(6, 2), np.arange(6),
                              np.array([[1e6, 1e6]]), alphas=(1.0,),
                              groups=["a", "a", "b", "b", "c", "c"])
    assert 4 in fit_sizes
    assert 6 in fit_sizes


def test_proton_ownership_detects_a_source_distance_boundary_miss():
    molecule = Chem.AddHs(Chem.MolFromSmiles("[NH4+].[OH-]"))
    points = np.zeros((molecule.GetNumAtoms(), 3))
    points[1] = [2.6, 0, 0]
    donors = [atom.GetIdx() for atom in molecule.GetAtomWithIdx(0).GetNeighbors()]
    for index, position in zip(donors, [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, 0, 1]], strict=True):
        points[index] = position
    oxygen_h = molecule.GetAtomWithIdx(1).GetNeighbors()[0].GetIdx()
    points[oxygen_h] = [3.5, 0, 0]
    assert GEOMETRY.classify_proton_ownership(molecule, points, points) == []
    final = points.copy()
    final[donors[0]] = [1.5076, 0, 0]
    assert np.linalg.norm(final[donors[0]] - final[0]) < 1.5 * 1.02
    candidates = GEOMETRY.classify_proton_ownership(molecule, points, final)
    assert len(candidates) == 1
    assert candidates[0]["classification"] == "GAS_PHASE_PROTON_TRANSFER_CANDIDATE"
