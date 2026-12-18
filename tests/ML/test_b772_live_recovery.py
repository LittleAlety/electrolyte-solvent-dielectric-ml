"""Reject displaced Hessians and invalid atom identities at the admission boundary."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
SPEC = importlib.util.spec_from_file_location(
    "live_audit", ROOT / "scripts/b772_multiconformer_orca/audit_live_recovery.py")
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)
SUBMIT_SPEC = importlib.util.spec_from_file_location(
    "bridge_submit", ROOT / "scripts/b772_multiconformer_orca/submit_live_followup_bridge.py")
SUBMIT = importlib.util.module_from_spec(SUBMIT_SPEC)
SUBMIT_SPEC.loader.exec_module(SUBMIT)


def test_hessian_coordinates_must_match_stationary_point():
    geometry = AUDIT.read_xyz("2\n\nH 0 0 0\nH 0 0 0.529177210903\n")
    hessian = "$atoms\n2\nH 1.0 0 0 0\nH 1.0 0 0 1\n$end\n"
    assert AUDIT.hessian_geometry_check(hessian, geometry)


@pytest.mark.parametrize("row", ["H 1.0 0 0 1.1", "F 19.0 0 0 1", "H 1.0 0 0 nan"])
def test_mismatched_hessian_is_rejected(row):
    geometry = AUDIT.read_xyz("2\n\nH 0 0 0\nH 0 0 0.529177210903\n")
    with pytest.raises(ValueError, match="Hessian geometry"):
        AUDIT.hessian_geometry_check(f"$atoms\n2\nH 1.0 0 0 0\n{row}\n$end\n", geometry)


def test_hessian_count_cannot_be_incomplete():
    geometry = AUDIT.read_xyz("2\n\nH 0 0 0\nH 0 0 1\n")
    with pytest.raises(ValueError, match="atom count"):
        AUDIT.hessian_geometry_check("$atoms\n2\nH 1.0 0 0 0\n$end\n", geometry)


def test_symmetry_comparison_preserves_proper_rotations():
    # A labelled chiral set cannot be collapsed by a reflection.
    points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
    assert AUDIT.aligned_rmsd(points, points + 10, [(0, 1, 2, 3)]) < 1e-10
    assert AUDIT.aligned_rmsd(points, -points, [(0, 1, 2, 3)]) > 0.1


@pytest.mark.parametrize("index", [1, 2, 3])
def test_proton_reference_is_preoptimization_start_not_historical_geometry(index):
    key = "LZJIBRSVPKKOSI-UHFFFAOYSA-O"
    run = f"{key}_{index}"
    initial = AUDIT.preflight_reference(run, key)
    final = AUDIT.read_xyz((ROOT / "outputs/b772_multiconformer_orca/proton_frequency_inputs"
                           / run / "geom.xyz").read_text())
    # Obtain the frozen graph to preserve its atom order instead of reparsing a synonym.
    originals = AUDIT.json.loads((ROOT / AUDIT.PACKAGE / "manifest.json").read_bytes())["jobs"]
    molecule = AUDIT.Chem.AddHs(AUDIT.Chem.MolFromSmiles(
        next(j["smiles"] for j in originals if j["inchikey"] == key)))
    assert len(AUDIT.classify_proton_ownership(molecule, initial.points, final.points)) == 1


@pytest.mark.parametrize("payload", [b"A\r\nB\r\n", b"B\nA\n", b"A\n", b"\xef\xbb\xbfA\nB\n"])
def test_bridge_rejects_joblist_before_remote_submission(payload):
    with pytest.raises(ValueError, match="Joblist"):
        SUBMIT.validate_joblist(payload, [{"run": "A"}, {"run": "B"}])


def test_bridge_accepts_exact_lf_manifest_order():
    SUBMIT.validate_joblist(b"A\nB\n", [{"run": "A"}, {"run": "B"}])
