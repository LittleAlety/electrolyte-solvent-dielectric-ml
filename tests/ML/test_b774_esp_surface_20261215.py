"""Analytic surface integrals and fail-closed cube/geometry checks."""

import gzip
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SPEC = importlib.util.spec_from_file_location(
    "esp_surface", ROOT / "scripts/b774_ionic_descriptors/esp_surface_metrics_20261215.py"
)
ESP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ESP)


@pytest.mark.parametrize("n", [2, 4, 5])
def test_exact_linear_potential_on_plane_is_area_weighted(n):
    x, y, z = np.meshgrid(*([np.linspace(0, 1, n)]*3), indexing="ij")
    result = ESP.surface_moments(1-x, y+2*z, np.eye(3)/(n-1), 0.5, require_closed=False)
    assert result["surface_area_bohr2"] == pytest.approx(1)
    assert result["surface_area_weighted_mean_V_au"] == pytest.approx(1.5)
    assert result["surface_area_weighted_std_V_au"] == pytest.approx(math.sqrt(5/12))
    assert result["V_min_au"] == pytest.approx(0)
    assert result["V_max_au"] == pytest.approx(3)


def test_area_respects_nonorthogonal_grid_axes():
    x, y, z = np.meshgrid(*([np.linspace(0, 1, 4)]*3), indexing="ij")
    axes = np.array([[2, 0, 0], [0.2, 3, 0], [0, 0, 4]])/3
    result = ESP.surface_moments(1-x, y+2*z, axes, 0.5, require_closed=False)
    assert result["surface_area_bohr2"] == pytest.approx(4*math.sqrt(9.04))
    assert result["surface_area_weighted_std_V_au"] == pytest.approx(math.sqrt(5/12))


def test_closed_sphere_area_and_esp_moments_converge_to_analytic_values():
    errors = []
    for n in (17, 33):
        x, y, z = np.meshgrid(*([np.linspace(-1.5, 1.5, n)]*3), indexing="ij")
        result = ESP.surface_moments(np.exp(-x*x-y*y-z*z), z, np.eye(3)*3/(n-1), math.exp(-1))
        errors.append(abs(result["surface_area_bohr2"]-4*math.pi))
        assert abs(result["surface_area_weighted_mean_V_au"]) < 0.001
        assert result["surface_area_weighted_std_V_au"] == pytest.approx(1/math.sqrt(3), abs=0.01)
        assert result["V_min_au"] == pytest.approx(-1, abs=0.01)
        assert result["V_max_au"] == pytest.approx(1, abs=0.01)
    assert errors[1] < errors[0]
    assert errors[1]/(4*math.pi) < 0.01


def test_closed_surface_guard_rejects_plane_at_box_boundary():
    x, _, _ = np.meshgrid(*([np.linspace(0, 1, 3)]*3), indexing="ij")
    with pytest.raises(ValueError, match="boundary"):
        ESP.surface_moments(1-x, x, np.eye(3), 0.5)


def test_nonfinite_field_and_unbracketed_isovalue_rejected():
    density = np.zeros((3, 3, 3))
    density[1, 1, 1] = 1
    potential = np.zeros_like(density)
    potential[0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="Finite"):
        ESP.surface_moments(density, potential, np.eye(3), 0.5)
    with pytest.raises(ValueError, match="bracketed"):
        ESP.surface_moments(density, np.zeros_like(density), np.eye(3), 2)


def cube_text(values="0 1 2 3 4 5 6 7", x_count=2):
    return ("density\nscalar cube\n1 0 0 0\n"
            f"{x_count} 1 0 0\n2 0 1 0\n2 0 0 1\n1 1 0 0 1\n{values}\n")


def test_cube_order_gzip_fortran_exponent_and_atom_units(tmp_path):
    path = tmp_path / "density.cube.gz"
    with gzip.open(path, "wt", encoding="ascii") as stream:
        stream.write(cube_text("0D0 1D0 2D0 3D0 4D0 5D0 6D0 7D0"))
    cube = ESP.load_cube(path)
    assert cube["values"][0, 1, 0] == 2
    assert cube["values"][1, 0, 0] == 4
    assert cube["coordinate_unit"] == "bohr"
    xyz = tmp_path / "reviewed.xyz"
    xyz.write_text(f"1\nreviewed\nH 0 0 {ESP.BOHR_ANGSTROM}\n", encoding="ascii")
    assert ESP.check_native_geometry(cube, xyz) == 0
    xyz.write_text("1\nwrong displacement\nH 0 0 0.6\n", encoding="ascii")
    with pytest.raises(ValueError, match="nuclei differ"):
        ESP.check_native_geometry(cube, xyz)


@pytest.mark.parametrize("values", ["0 1 2 3 4 5 6", "0 1 2 3 4 5 6 7 8", "0 1 2 3 4 5 6 junk", "0 1 2 3 4 5 6 nan"])
def test_cube_truncation_extra_values_junk_and_nan_rejected(tmp_path, values):
    path = tmp_path / "invalid.cube"
    path.write_text(cube_text(values), encoding="ascii")
    with pytest.raises(ValueError, match="scalar"):
        ESP.load_cube(path)


def test_negative_count_units_rejected(tmp_path):
    path = tmp_path / "angstrom.cube"
    path.write_text(cube_text(x_count=-2), encoding="ascii")
    with pytest.raises(ValueError, match="Positive voxel counts"):
        ESP.load_cube(path)


def test_mismatched_cube_frame_cannot_be_combined(tmp_path):
    path = tmp_path / "density.cube"
    path.write_text(cube_text(), encoding="ascii")
    density, potential = ESP.load_cube(path), ESP.load_cube(path)
    ESP.check_matching_frames(density, potential)
    potential["origin"][0] += 0.1
    with pytest.raises(ValueError, match="origin differ"):
        ESP.check_matching_frames(density, potential)


def test_transfer_manifest_is_lf_bytes_and_rejects_control_characters(tmp_path):
    spec = importlib.util.spec_from_file_location(
        "esp_transfer", ROOT / "scripts/b774_ionic_descriptors/esp_transfer_inputs_20261215.py"
    )
    transfer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(transfer)
    expected = b"a"*64 + b"  /project/test/job.gbw\n"
    raw = transfer.checksum_manifest_bytes({"/project/test/job.gbw": "a"*64})
    path = tmp_path / "source_hashes.sha256"
    path.write_bytes(raw)
    assert path.read_bytes() == expected
    assert b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf")
    for bad in ("/project/test/job.gbw\r", "/project/../job.gbw", "/project/a b"):
        with pytest.raises(ValueError, match="path"):
            transfer.checksum_manifest_bytes({bad: "a"*64})
    incomplete = {"/project/test/job.gbw": "a"*64, "/project/test/job.densities": "b"*64}
    with pytest.raises(ValueError, match="density companion"):
        transfer.density_input_hashes("/project/test", incomplete)
    complete = {**incomplete, "/project/test/job.densitiesinfo": "c"*64}
    assert transfer.density_input_hashes("/project/test", complete) == complete
