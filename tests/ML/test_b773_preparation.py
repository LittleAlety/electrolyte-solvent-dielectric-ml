"""Regression checks for B773 tensor recovery and novel-salt fold preparation."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b773_corrected_transfer"))
from prepare_transfer import plan_folds, tensor_values


def printed(tensor):
    eigen = np.linalg.eigvalsh(tensor)
    return "\n".join(
        [
            "FINAL ENERGY EVALUATION AT THE STATIONARY POINT",
            "The raw cartesian tensor (atomic units):",
            *[" ".join(str(value) for value in row) for row in tensor],
            "diagonalized tensor:",
            " ".join(str(value) for value in eigen),
            f"Isotropic polarizability : {eigen.mean():.5f}",
            "ORCA TERMINATED NORMALLY",
        ]
    )


def test_rotated_tensor():
    matrix = np.diag([1.0, 2.0, 4.0])
    q, _ = np.linalg.qr(np.array([[1.0, 2.0, 3.0], [2.0, -1.0, 4.0], [3.0, -1.0, 2.0]]))
    for tensor in [matrix, q @ matrix @ q.T]:
        values = tensor_values(printed(tensor), 2.33333)
        assert values["alpha_anisotropy_au"] == pytest.approx(np.sqrt(7))
        assert values["alpha_iso_au"] == pytest.approx(7 / 3)


def test_isotropic_and_invalid_reference():
    log = printed(np.eye(3))
    assert tensor_values(log, 1)["alpha_anisotropy_au"] == 0
    for reference in [float("nan"), 2.0]:
        with pytest.raises(ValueError):
            tensor_values(log, reference)


def test_no_salt_overlap_for_held_out_source():
    rows = [
        {
            "measurement_id": i,
            "inchikey": k,
            "source_cluster": s,
            "team_id": s,
            "cation_family": "C",
            "anion_family": "A",
        }
        for i, k, s in [
            ("a", "salt1", "source1"),
            ("b", "salt1", "source2"),
            ("c", "salt2", "source2"),
        ]
    ]
    split = next(
        f for f in plan_folds(rows) if f["field"] == "source_cluster" and f["held_out"] == "source1"
    )
    assert split["test_measurement_ids"] == ["a"]
    assert split["train_measurement_ids"] == ["c"]
    assert split["purged_same_salt_ids"] == ["b"]
    assert not split["inner_cv_feasible"]
