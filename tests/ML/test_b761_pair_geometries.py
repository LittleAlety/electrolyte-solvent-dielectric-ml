import csv
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

SCRIPT = (
    __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
    / "scripts"
    / "b761_ionic_representation"
    / "audit_pair_geometries.py"
)
SPEC = importlib.util.spec_from_file_location("audit_pair_geometries", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_final_geometry_requires_explicit_stationary_point():
    block = (
        "CARTESIAN COORDINATES (ANGSTROEM)\n---\nCl 9 0 0\nNa 9 0 0\n"
        "THE OPTIMIZATION HAS CONVERGED\n"
        "FINAL ENERGY EVALUATION AT THE STATIONARY POINT\n"
        "---\nCARTESIAN COORDINATES (ANGSTROEM)\n---\nCl 0 0 0\nNa 2 0 0\n"
        "SCF CONVERGED AFTER 18 CYCLES\nFINAL SINGLE POINT ENERGY -100.0\n"
        "ORCA TERMINATED NORMALLY\n"
    )
    result = MODULE.read_stationary_geometry(block, 2)
    assert result.symbols == ("Cl", "Na")
    assert result.points.tolist() == [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
    with pytest.raises(ValueError):
        MODULE.read_stationary_geometry(block.replace(MODULE.FINAL_MARKER, ""), 2)


def test_final_trajectory_frame_is_used():
    frame_old = "2\nOld\nCl 9 0 0\nNa 8 0 0\n"
    frame_last = "2\nNew\nCl 0 0 0\nNa 2 0 0\n"
    assert MODULE.read_trajectory_tail(frame_old + frame_last, 2).points[1, 0] == 2.0
    with pytest.raises(ValueError):
        MODULE.read_trajectory_tail(frame_old + "2\n", 2)


def test_fragment_roles_and_geometry_invariance():
    molecule = Chem.MolFromSmiles("[Cl-].C[N+](C)(C)C")
    xyz = np.asarray(
        [
            [4.8, 0.0, 0.0],
            [1.43, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [-1.43, 0.0, 0.0],
            [0.0, 1.43, 0.0],
            [0.0, -1.43, 0.0],
        ]
    )
    cation, anion = MODULE.charged_fragments(molecule)
    assert anion == [0]
    groups = (cation, anion)
    distances, changed, ratio = MODULE.topology_diagnostics(molecule, xyz, xyz, groups)
    assert changed == []
    assert ratio > 0.8
    first = MODULE.geometry_features(molecule, xyz, distances, cation, anion)
    rotated = xyz[:, [1, 2, 0]] + np.asarray([2.0, 5.0, 1.0])
    second = MODULE.geometry_features(molecule, rotated, distances, cation, anion)
    assert first == pytest.approx(second)
    broken = xyz.copy()
    broken[1, 0] = 4.0
    _, changed, _ = MODULE.topology_diagnostics(molecule, xyz, broken, groups)
    assert changed[0]["optimized_angstrom"] == 4.0
    assert changed[0]["atom_i_1based"] == 2


def test_historical_newline_normalization_does_not_hide_changed_payload():
    MODULE.normalize_historical_hash(b"first\nsecond\n", MODULE.digest(b"first\r\nsecond\r\n"))
    with pytest.raises(ValueError):
        MODULE.normalize_historical_hash(b"first\nwrong\n", MODULE.digest(b"first\r\nsecond\r\n"))


def test_all_frozen_salts_accounted_for_without_feature_contamination():
    out = MODULE.ROOT / MODULE.OUT
    with (out / "pair_geometry_audit.csv").open(encoding="utf-8", newline="") as file:
        audit = list(csv.DictReader(file))
    with (out / "pair_geometry_features.csv").open(encoding="utf-8", newline="") as file:
        features = list(csv.DictReader(file))
    assert len(audit) == 27
    assert len({row["inchikey"] for row in audit}) == 27
    assert {row["inchikey"] for row in features} == {
        row["inchikey"] for row in audit if row["status"] == "GEOMETRY_PROXY_READY"
    }
    assert sum(row["status"] == "EXCLUDED_NEUTRAL_FRAGMENT_ENCODING" for row in audit) == 5
