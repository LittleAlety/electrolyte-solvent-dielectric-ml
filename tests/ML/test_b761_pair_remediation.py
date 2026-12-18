import sys
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

SCRIPT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b761_ionic_representation"
sys.path.insert(0, str(SCRIPT))

from audit_pair_geometries import Geometry
from validate_pair_remediation import audit_result

MOL = Chem.MolFromSmiles("[Cl-].[Na+]")
INITIAL = Geometry(("Cl", "Na"), np.array([[0.0, 0.0, 0.0], [2.4, 0.0, 0.0]]))


def log(distance):
    return (
        "THE OPTIMIZATION HAS CONVERGED\nFINAL ENERGY EVALUATION AT THE STATIONARY POINT\n"
        "CARTESIAN COORDINATES (ANGSTROEM)\n-----\nCl 0 0 0\n"
        f"Na {distance} 0 0\nSCF CONVERGED AFTER 12 CYCLES\n"
        "FINAL SINGLE POINT ENERGY -20.5\nORCA TERMINATED NORMALLY\n"
    )


def xyz(path, distance):
    path.write_text(f"2\nlegacy fixture\nCl 0 0 0\nNa {distance} 0 0\n", encoding="utf8")


def test_missing_log_and_normal_exit_without_convergence_remain_distinct(tmp_path):
    assert audit_result(tmp_path, INITIAL, MOL)[0]["status"] == "AWAITING_LOG"
    out = tmp_path / "job.out"
    out.write_text("SCF ITERATIONS\n", encoding="utf8")
    assert audit_result(tmp_path, INITIAL, MOL)[0]["status"] == "INCOMPLETE_OR_ABNORMAL_LOG"
    out.write_text("ORCA TERMINATED NORMALLY\n", encoding="utf8")
    assert (
        audit_result(tmp_path, INITIAL, MOL)[0]["status"]
        == "REJECTED_NUMERICAL_OR_GEOMETRY_EVIDENCE"
    )


def test_native_geometry_and_trajectory_must_agree(tmp_path):
    (tmp_path / "job.out").write_text(log(2.5), encoding="utf8")
    assert audit_result(tmp_path, INITIAL, MOL)[0]["status"] == "AWAITING_NATIVE_XYZ"
    xyz(tmp_path / "job.xyz", 2.4)
    assert audit_result(tmp_path, INITIAL, MOL)[1] is None
    xyz(tmp_path / "job.xyz", 2.5)
    xyz(tmp_path / "job_trj.xyz", 2.4)
    info, features = audit_result(tmp_path, INITIAL, MOL)
    assert "job_trj.xyz disagrees" in info["reason"]
    assert features is None
    xyz(tmp_path / "job_trj.xyz", 2.5)
    info, features = audit_result(tmp_path, INITIAL, MOL)
    assert info["status"] == "ACCEPTED_GEOMETRY_PROXY"
    assert info["energy_hartree"] == -20.5
    assert len(info["output_sha256"]) == 3
    assert features["m2_nearest_interionic_atom_A"] == pytest.approx(2.5)


def test_numerically_converged_overlapping_ions_are_rejected(tmp_path):
    (tmp_path / "job.out").write_text(log(0.8), encoding="utf8")
    xyz(tmp_path / "job.xyz", 0.8)
    info, features = audit_result(tmp_path, INITIAL, MOL)
    assert info["status"] == "REJECTED_SOURCE_CONNECTIVITY_SCREEN"
    assert features is None
