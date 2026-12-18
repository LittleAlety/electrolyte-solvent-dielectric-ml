"""Receipt, compression, and fixed-grid convergence guards for ESP recovery."""

import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SPEC = importlib.util.spec_from_file_location(
    "esp_pilot_validation", ROOT / "scripts/b774_ionic_descriptors/validate_esp_pilot_20261215.py"
)
PILOT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PILOT)


def metrics():
    return dict(zip(PILOT.METRICS, [100.0, -0.05, 0.1, -1.0, 1.0]))


def test_relative_convergence_uses_absolute_scale_and_extrema_range():
    fine = metrics()
    coarse = {**fine, "surface_area_weighted_mean_V_au": -0.0505, "V_min_au": -1.04}
    result = PILOT.compare_grids(coarse, fine)
    assert result["status"] == "PASS"
    assert result["metrics"]["surface_area_weighted_mean_V_au"]["relative_difference"] == pytest.approx(0.01)
    assert result["metrics"]["V_min_au"]["relative_difference"] == pytest.approx(0.02)
    result = PILOT.compare_grids({**coarse, "surface_area_bohr2": 103}, fine)
    assert result["status"] == "NOT_CONVERGED_FIXED_GRIDS"
    assert result["metrics"]["surface_area_bohr2"]["pass"] is False


def test_zero_scale_does_not_hide_a_nonzero_difference_or_emit_infinity():
    fine = {**metrics(), "surface_area_weighted_mean_V_au": 0.0}
    result = PILOT.compare_grids({**fine, "surface_area_weighted_mean_V_au": 1e-8}, fine)
    assert result["status"] == "NOT_CONVERGED_FIXED_GRIDS"
    assert result["metrics"]["surface_area_weighted_mean_V_au"]["relative_difference"] is None
    json.dumps(result, allow_nan=False)
    assert PILOT.compare_grids(fine, fine)["status"] == "PASS"


def compressed_fixture(folder, wrong_raw=False):
    raw_lines, compressed_lines = [], []
    for name in ("job.eldens.cube", "job.scfp.esp.cube"):
        payload = b"test scalar cube bytes\n"
        compressed = gzip.compress(payload, mtime=0)
        (folder / (name+".gz")).write_bytes(compressed)
        digest = "0"*64 if wrong_raw else hashlib.sha256(payload).hexdigest()
        raw_lines.append(f"{digest}  {name}\n")
        compressed_lines.append(f"{hashlib.sha256(compressed).hexdigest()}  {name}.gz\n")
    (folder / "raw_cubes.sha256").write_bytes("".join(raw_lines).encode("ascii"))
    (folder / "compressed_cubes.sha256").write_bytes("".join(compressed_lines).encode("ascii"))


def test_both_compressed_and_uncompressed_cube_hashes_are_checked(tmp_path):
    compressed_fixture(tmp_path)
    raw, compressed = PILOT.verify_cube_compression(tmp_path)
    assert len(raw) == len(compressed) == 2
    path = tmp_path / "job.eldens.cube.gz"
    path.write_bytes(path.read_bytes()+b"tampered")
    with pytest.raises(ValueError, match="Compressed cube"):
        PILOT.verify_cube_compression(tmp_path)


def test_lossless_decompression_must_match_recorded_raw_cube(tmp_path):
    compressed_fixture(tmp_path, wrong_raw=True)
    with pytest.raises(ValueError, match="Raw cube checksum"):
        PILOT.verify_cube_compression(tmp_path)


def test_checksum_duplicate_and_unregistered_file_rejected(tmp_path):
    path = tmp_path / "checksums"
    path.write_bytes((("a"*64 + "  test.cube\n")*2).encode("ascii"))
    with pytest.raises(ValueError, match="duplicate"):
        PILOT.parse_checksums(path, ["test.cube"])
    path.write_bytes(("a"*64 + "  other.cube\n").encode("ascii"))
    with pytest.raises(ValueError, match="inventory"):
        PILOT.parse_checksums(path, ["test.cube"])


@pytest.fixture
def minimal_recovery(tmp_path, monkeypatch):
    base = tmp_path / "source"
    base.mkdir()
    (base / "PROTOCOL.json").write_bytes((PILOT.BASE / "PROTOCOL.json").read_bytes())
    (base / "REMOTE_IDENTITY.json").write_text('{"pilot": {}}', encoding="utf-8")
    monkeypatch.setattr(PILOT, "BASE", base)
    recovery = tmp_path / "recovery"
    recovery.mkdir()
    return recovery, tmp_path / "uncreated_output"


@pytest.mark.parametrize("state,exit_code", [("RUNNING", "0:0"), ("PENDING", "0:0"), ("FAILED", "64:0"), ("COMPLETED", "1:0")])
def test_only_verified_successful_terminal_job_can_be_analyzed(minimal_recovery, state, exit_code):
    recovery, output = minimal_recovery
    receipt = {"job_id": "5122917", "state": state, "exit_code": exit_code, "remote_file_sha256": {}}
    (recovery / "RECOVERY_MANIFEST.json").write_text(json.dumps(receipt), encoding="utf-8")
    with pytest.raises(ValueError, match="successful terminal"):
        PILOT.analyze(recovery, output)
    assert not output.exists()


def test_success_state_does_not_replace_complete_native_inventory(minimal_recovery):
    recovery, output = minimal_recovery
    receipt = {"job_id": "5122917", "state": "COMPLETED", "exit_code": "0:0", "remote_file_sha256": {}}
    (recovery / "RECOVERY_MANIFEST.json").write_text(json.dumps(receipt), encoding="utf-8")
    with pytest.raises(ValueError, match="recovery inventory"):
        PILOT.analyze(recovery, output)
    assert not output.exists()


def test_existing_analysis_is_not_overwritten(tmp_path):
    target = tmp_path / "immutable"
    target.mkdir()
    evidence = target / "old.txt"
    evidence.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        PILOT.analyze(tmp_path / "unused", target)
    assert evidence.read_bytes() == b"keep"


def test_complete_synthetic_recovery_integrates_known_sphere_without_admission(tmp_path, monkeypatch):
    """A mock terminal job in TEMP exercises the complete positive path."""
    original_protocol = (PILOT.BASE / "PROTOCOL.json").read_bytes()
    base, recovery, output = tmp_path / "frozen", tmp_path / "native", tmp_path / "analysis"
    base.mkdir()
    recovery.mkdir()
    (base / "retry_v3").mkdir()
    native_xyz = tmp_path / "reviewed.xyz"
    native_xyz.write_bytes(b"1\nSYNTHETIC TEST ONLY\nH 0 0 0\n")
    binary_inputs = {"job.gbw": "a"*64, "job.densities": "b"*64, "job.densitiesinfo": "c"*64}
    native = {"verified_remote_directory": "/project/frozen", "local_xyz": "reviewed.xyz",
              "local_xyz_sha256": PILOT.sha(native_xyz), "remote_hashes": binary_inputs}
    (base / "PROTOCOL.json").write_bytes(original_protocol)
    (base / "REMOTE_IDENTITY.json").write_text(json.dumps({"pilot": native}), encoding="utf-8")
    (base / "DENSITY_COMPANIONS.json").write_text(json.dumps({"files": {"/project/frozen/job.densitiesinfo": "c"*64}}), encoding="utf-8")
    for name, raw in {"PROTOCOL.json": original_protocol, "plot_64.stdin": b"64\n", "plot_96.stdin": b"96\n",
                      "source_hashes.sha256": b"SYNTHETIC\n", "submitted.sbatch": b"# SYNTHETIC - NEVER SUBMIT\n"}.items():
        (recovery / name).write_bytes(raw)
    frozen_inputs = {("pilot.sbatch" if n == "submitted.sbatch" else n): PILOT.sha(recovery/n)
                     for n in ("submitted.sbatch", "PROTOCOL.json", "plot_64.stdin", "plot_96.stdin", "source_hashes.sha256")}
    pre = (json.dumps({"files": frozen_inputs})+"\n").encode("utf-8")
    (base / "retry_v3/PRE_SUBMISSION.json").write_bytes(pre)
    (recovery / "PRE_SUBMISSION.json").write_bytes(pre)
    paths = ["/project/frozen/"+n for n in ("job.out", "job.xyz", "job.gbw", "job.densities", "job.densitiesinfo")]
    paths += ["/home/pengqihang/project/soft/orca/"+n for n in ("orca", "orca_plot", "env.sh")]
    checks = "".join(p+": OK\n" for p in paths).encode("ascii")
    for name in ("source_check_before.log", "source_check_after.log"):
        (recovery / name).write_bytes(checks)
    (recovery / "JOB_EXIT_STATUS.txt").write_bytes(b"0\n")
    (recovery / "POSTPROCESS_STATUS.txt").write_bytes(b"SYNTHETIC COMPLETE\n")
    (recovery / "b774-esp-5122917.out").write_bytes(b"SYNTHETIC TEST ONLY\n")
    for n in (64, 96):
        folder = recovery / f"grid_{n}"
        folder.mkdir()
        (folder / "plot.log").write_bytes(b"Selected density: job.scfp\n")
        (folder / "copied_inputs.sha256").write_bytes("".join(h+"  "+p+"\n" for p, h in binary_inputs.items()).encode("ascii"))
        step = 3/(n-1)
        x, y, z = np.meshgrid(*([np.linspace(-1.5, 1.5, n)]*3), indexing="ij")
        fields = {"job.eldens.cube": 0.001*np.exp(1-x*x-y*y-z*z), "job.scfp.esp.cube": z+0.1}
        raw_hashes, compressed_hashes = [], []
        for name, field in fields.items():
            text = (f"SYNTHETIC\nSCALAR TEST\n1 -1.5 -1.5 -1.5\n{n} {step:.17g} 0 0\n"
                    f"{n} 0 {step:.17g} 0\n{n} 0 0 {step:.17g}\n1 1 0 0 0\n")
            raw = (text+" ".join(f"{v:.17g}" for v in field.ravel())+"\n").encode("ascii")
            compressed = gzip.compress(raw, mtime=0)
            (folder / (name+".gz")).write_bytes(compressed)
            raw_hashes.append(hashlib.sha256(raw).hexdigest()+"  "+name+"\n")
            compressed_hashes.append(hashlib.sha256(compressed).hexdigest()+"  "+name+".gz\n")
        (folder / "raw_cubes.sha256").write_bytes("".join(raw_hashes).encode("ascii"))
        (folder / "compressed_cubes.sha256").write_bytes("".join(compressed_hashes).encode("ascii"))
    manifest = {"job_id": "5122917", "state": "COMPLETED", "exit_code": "0:0",
                "remote_file_sha256": {p.relative_to(recovery).as_posix(): PILOT.sha(p) for p in recovery.rglob("*") if p.is_file()}}
    (recovery / "RECOVERY_MANIFEST.json").write_text(json.dumps(manifest), encoding="utf-8")
    monkeypatch.setattr(PILOT, "ROOT", tmp_path)
    monkeypatch.setattr(PILOT, "BASE", base)
    PILOT.analyze(recovery, output)
    result = json.loads((output / "VALIDATION.json").read_text(encoding="utf-8"))
    assert result["convergence"]["status"] == "PASS"
    assert result["formal_feature_admission"] is False
    fine = result["grids"]["96"]["metrics"]
    assert fine["surface_area_bohr2"] == pytest.approx(4*np.pi, rel=0.002)
    assert fine["surface_area_weighted_mean_V_au"] == pytest.approx(0.1, abs=1e-10)
    assert fine["surface_area_weighted_std_V_au"] == pytest.approx(1/np.sqrt(3), rel=0.002)
