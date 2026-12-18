"""Validate a terminal ESP pilot recovery without admitting formal features."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import re
from pathlib import Path

import numpy as np

_SPEC = importlib.util.spec_from_file_location(
    "b774_esp_surface_metrics", Path(__file__).with_name("esp_surface_metrics_20261215.py")
)
surface = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(surface)

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b774_ionic_descriptors/esp_surface_20261215_v1"
PROTOCOL_SHA = "f4ee232a0fa107373b44fd501ccd683b31f28e96dc132f19ff24843b7fea86c7"
METRICS = ("surface_area_bohr2", "surface_area_weighted_mean_V_au",
           "surface_area_weighted_std_V_au", "V_min_au", "V_max_au")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parse_checksums(path, expected_names):
    result = {}
    for line in Path(path).read_text(encoding="ascii").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.]+)", line)
        if not match or match[2] in result:
            raise ValueError("Malformed or duplicate checksum record")
        result[match[2]] = match[1]
    if set(result) != set(expected_names):
        raise ValueError("Checksum file inventory mismatch")
    return result


def verify_cube_compression(folder):
    names = ("job.eldens.cube", "job.scfp.esp.cube")
    raw = parse_checksums(folder / "raw_cubes.sha256", names)
    compressed = parse_checksums(folder / "compressed_cubes.sha256", [n+".gz" for n in names])
    for name in names:
        path = folder / (name+".gz")
        if sha(path) != compressed[name+".gz"]:
            raise ValueError("Compressed cube checksum mismatch")
        digest = hashlib.sha256()
        with gzip.open(path, "rb") as stream:
            while chunk := stream.read(1024*1024):
                digest.update(chunk)
        if digest.hexdigest() != raw[name]:
            raise ValueError("Raw cube checksum mismatch after lossless decompression")
    return raw, compressed


def compare_grids(coarse, fine):
    """Literal relative-scale diagnostics; a zero fine scale never hides error."""
    result = {}
    span = fine["V_max_au"] - fine["V_min_au"]
    for name in METRICS:
        delta = abs(coarse[name]-fine[name])
        scale = abs(fine[name]) if name not in ("V_min_au", "V_max_au") else span
        threshold = 0.02 if name not in ("V_min_au", "V_max_au") else 0.05
        relative = delta/scale if scale > 0 else (0.0 if delta == 0 else None)
        result[name] = {"absolute_difference": delta, "fine_grid_scale": scale,
                        "relative_difference": relative, "threshold": threshold,
                        "pass": relative is not None and relative <= threshold}
    return {"status": "PASS" if all(r["pass"] for r in result.values()) else "NOT_CONVERGED_FIXED_GRIDS",
            "metrics": result, "interpretation": "numerical grid comparison only, not electronic-method accuracy"}



RECOVERY_MANIFEST_SHA = "38b5b2c9ff9a16b56390f491063207a8c8fa11d84b2f0c765211a4ed5e28ec6b"
SCHEDULER_QUERY = Path("outputs/b774_ionic_descriptors/esp_surface_20261215_v1/retry_v3/state_followup7.log")
REMOTE_ROOT = "/project/pengqihang/b742/b774_esp_20261215_v3"
SUBMITTED_SCRIPT = "/home/pengqihang/project/jobs/pilot_20261215-024504.sbatch"


def parse_terminal_scheduler(text, job_id="5122917"):
    rows = [line.split("|") for line in text.splitlines() if re.match(r"^\d+(?:\.\w+)?\|", line)]
    if any(len(row) != 6 or row[0].split(".")[0] != job_id for row in rows):
        raise ValueError("Scheduler query contains unexpected or malformed jobs")
    base = [row for row in rows if row[0] == job_id]
    if len(base) != 1 or any(row[2:4] != ["COMPLETED", "0:0"] for row in rows):
        raise ValueError("Scheduler query does not uniquely prove completed0:0")
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("Duplicate scheduler identities")
    return {"job_id": job_id, "state": base[0][2], "exit_code": base[0][3], "rows": rows}


def verify_recovery_provenance(recovery, receipt, required):
    recovery = Path(recovery)
    sources = {}

    def verified(path, expected):
        path = Path(path).resolve()
        if sha(path) != expected:
            raise ValueError(f"Declared recovery provenance drift: {path}")
        sources[str(path)] = expected
        return path.read_bytes()

    scheduler_path = ROOT / SCHEDULER_QUERY
    if Path(receipt["scheduler_query"]).as_posix() != SCHEDULER_QUERY.as_posix():
        raise ValueError("Unexpected scheduler query binding")
    scheduler = parse_terminal_scheduler(verified(scheduler_path, receipt["scheduler_query_sha256"]).decode("utf8"))
    plan = json.loads(verified(recovery / "TRANSFER_PLAN.json", receipt["transfer_plan_sha256"]))
    if not isinstance(plan, list) or len(plan) != len(required):
        raise ValueError("Transfer plan inventory differs")
    expected = {name: SUBMITTED_SCRIPT if name == "submitted.sbatch" else REMOTE_ROOT + "/" + name for name in required}
    if (any(not isinstance(row, dict) or set(row) != {"local_relative", "remote"} for row in plan)
            or len({row["local_relative"] for row in plan}) != len(plan)
            or len({row["remote"] for row in plan}) != len(plan)
            or {row["local_relative"]: row["remote"] for row in plan} != expected):
        raise ValueError("Transfer plan local/remote mappings differ from fixed23 files")
    expected_hashes = {remote: receipt["remote_file_sha256"][name] for name, remote in expected.items()}
    snapshots = {}
    for label, field in (("before", "remote_before_sha256"), ("after", "remote_after_sha256")):
        raw = verified(recovery / f"remote_hashes_{label}.log", receipt[field]).decode("ascii")
        records = {}
        for line in raw.splitlines():
            match = re.fullmatch(r"([0-9a-f]{64})  (/[^\s]+)", line)
            if not match or match[2] in records:
                raise ValueError("Malformed or duplicate remote hash record")
            records[match[2]] = match[1]
        if records != expected_hashes:
            raise ValueError("Remote hash inventory differs from fixed plan/native23")
        snapshots[label] = records
    if (receipt["remote_before_after_hashes_identical"] is not True
            or receipt["local_remote_matches"] != len(required)
            or snapshots["before"] != snapshots["after"]):
        raise ValueError("Remote transfer consistency declaration differs")
    for name, expected_sha in receipt["remote_file_sha256"].items():
        verified(recovery / name, expected_sha)
    return {"scheduler": scheduler, "transfer_files": len(plan), "fixed_local_remote_mapping": expected,
            "remote_before_after_native_hashes_match": True, "source_hashes": sources}


def analyze(recovery, output):
    recovery, output = Path(recovery), Path(output)
    if output.exists():
        raise FileExistsError(output)
    if sha(BASE / "PROTOCOL.json") != PROTOCOL_SHA:
        raise ValueError("Frozen protocol changed")
    protocol = json.loads((BASE / "PROTOCOL.json").read_text(encoding="utf-8"))
    native = json.loads((BASE / "REMOTE_IDENTITY.json").read_text(encoding="utf-8"))["pilot"]
    if sha(recovery / "RECOVERY_MANIFEST.json") != RECOVERY_MANIFEST_SHA:
        raise ValueError("Frozen recovery manifest drift")
    receipt = json.loads((recovery / "RECOVERY_MANIFEST.json").read_text(encoding="utf-8"))
    if receipt["job_id"] != "5122917" or receipt["state"] != "COMPLETED" or receipt["exit_code"] != "0:0":
        raise ValueError("Pilot is not a verified successful terminal job")
    required = {"JOB_EXIT_STATUS.txt", "source_check_before.log", "source_check_after.log",
                "POSTPROCESS_STATUS.txt", "b774-esp-5122917.out", "submitted.sbatch",
                "plot_64.stdin", "plot_96.stdin", "PROTOCOL.json", "source_hashes.sha256", "PRE_SUBMISSION.json"}
    for grid in protocol["grids"]:
        required.update(f"grid_{grid}/{name}" for name in ("raw_cubes.sha256", "compressed_cubes.sha256", "plot.log",
                                                         "copied_inputs.sha256", "job.eldens.cube.gz", "job.scfp.esp.cube.gz"))
    if set(receipt["remote_file_sha256"]) != required:
        raise ValueError("Incomplete or unexpected remote recovery inventory")
    for name, digest in receipt["remote_file_sha256"].items():
        path = (recovery / name).resolve()
        if not path.is_relative_to(recovery.resolve()) or sha(path) != digest:
            raise ValueError("Recovered native file drift or path escape")
    provenance = verify_recovery_provenance(recovery, receipt, required)
    if sha(recovery / "PROTOCOL.json") != PROTOCOL_SHA:
        raise ValueError("Remote protocol drift")
    frozen_inputs = json.loads((BASE / "retry_v3/PRE_SUBMISSION.json").read_text(encoding="utf-8"))["files"]
    for name, digest in frozen_inputs.items():
        actual = "submitted.sbatch" if name == "pilot.sbatch" else name
        if sha(recovery / actual) != digest:
            raise ValueError("Submitted pilot input drift")
    if sha(recovery / "PRE_SUBMISSION.json") != sha(BASE / "retry_v3/PRE_SUBMISSION.json"):
        raise ValueError("Remote pre-submission record drift")
    if (recovery / "JOB_EXIT_STATUS.txt").read_text(encoding="ascii").strip() != "0":
        raise ValueError("Batch exit-status evidence is not zero")
    source_paths = [(native["verified_remote_directory"] + "/" + n) for n in ("job.out", "job.xyz", "job.gbw", "job.densities", "job.densitiesinfo")]
    source_paths += ["/home/pengqihang/project/soft/orca/"+n for n in ("orca", "orca_plot", "env.sh")]
    expected_checks = {name+": OK" for name in source_paths}
    for name in ("source_check_before.log", "source_check_after.log"):
        checks = (recovery / name).read_text(encoding="utf-8").splitlines()
        if len(checks) != len(expected_checks) or set(checks) != expected_checks:
            raise ValueError("Original source before/after checks incomplete or failed")
    xyz = ROOT / native["local_xyz"]
    if sha(xyz) != native["local_xyz_sha256"]:
        raise ValueError("Reviewed native geometry drift")
    results = {}
    companion = json.loads((BASE / "DENSITY_COMPANIONS.json").read_text(encoding="utf-8"))["files"]
    expected_binary_inputs = {name: native["remote_hashes"][name] for name in ("job.gbw", "job.densities")}
    expected_binary_inputs["job.densitiesinfo"] = companion[native["verified_remote_directory"]+"/job.densitiesinfo"]
    for grid in protocol["grids"]:
        folder = recovery / f"grid_{grid}"
        if parse_checksums(folder / "copied_inputs.sha256", expected_binary_inputs) != expected_binary_inputs:
            raise ValueError("Copied binary inputs differ from pinned originals")
        raw, compressed = verify_cube_compression(folder)
        log = (folder / "plot.log").read_text(encoding="utf-8")
        if "Selected density: job.scfp" not in log or "FATAL ERROR" in log:
            raise ValueError("Selected SCF state density not confirmed, or fatal error in plot log")
        rho, esp = (surface.load_cube(folder / (n+".gz")) for n in ("job.eldens.cube", "job.scfp.esp.cube"))
        surface.check_matching_frames(rho, esp)
        if rho["values"].shape != (grid, grid, grid):
            raise ValueError("Fixed grid dimensions not respected")
        geometry_delta = surface.check_native_geometry(rho, xyz, protocol["geometry_gate_max_abs_angstrom"])
        if np.min(rho["values"]) < -1e-10:
            raise ValueError("Unexpected negative electron density")
        metrics = surface.surface_moments(rho["values"], esp["values"], rho["axes"], protocol["surface_density_e_per_bohr3"])
        results[str(grid)] = {"metrics": metrics, "geometry_max_abs_difference_angstrom": geometry_delta,
                              "shape": list(rho["values"].shape), "origin_bohr": rho["origin"].tolist(),
                              "axes_bohr": rho["axes"].tolist(), "density_state": "job.scfp",
                              "raw_cube_sha256": raw, "compressed_cube_sha256": compressed,
                              "density_range": [float(np.min(rho["values"])), float(np.max(rho["values"]))],
                              "potential_range_on_grid": [float(np.min(esp["values"])), float(np.max(esp["values"]))]}
    coarse, fine = [results[str(g)] for g in protocol["grids"]]
    extents = []
    for r in (coarse, fine):
        extents.append((np.array(r["shape"])-1)[:, None] * np.array(r["axes_bohr"]))
    if not np.allclose(coarse["origin_bohr"], fine["origin_bohr"], rtol=0, atol=1e-5) or not np.allclose(extents[0], extents[1], rtol=0, atol=1e-4):
        raise ValueError("Fixed-grid boxes differ")
    convergence = compare_grids(coarse["metrics"], fine["metrics"])
    result = {"schema": "b774.esp_pilot_validation/20261216-v1", "status": "LOCAL_DIAGNOSTIC_PENDING_INDEPENDENT_REVIEW",
              "job_id": "5122917", "pilot": protocol["pilot_run"], "protocol_sha256": PROTOCOL_SHA,
              "geometry_density_frame_and_closed_surface_checks": "PASS", "grids": results,
              "convergence": convergence, "formal_feature_admission": False,
              "independent_review": False, "recovery_manifest_sha256": sha(recovery / "RECOVERY_MANIFEST.json"),
              "generator_sha256": sha(__file__), "surface_generator_sha256": sha(surface.__file__)}
    result["recovery_provenance"] = provenance
    source_paths = [recovery / "RECOVERY_MANIFEST.json", BASE / "PROTOCOL.json", BASE / "REMOTE_IDENTITY.json",
                    BASE / "DENSITY_COMPANIONS.json", BASE / "retry_v3/PRE_SUBMISSION.json", xyz,
                    Path(__file__), Path(surface.__file__)]
    result["source_hashes"] = {**provenance["source_hashes"], **{str(p.resolve()): sha(p) for p in source_paths}}
    if any(sha(path) != expected for path, expected in result["source_hashes"].items()):
        raise ValueError("Provenance source drift before publication")
    output.mkdir(parents=True)
    (output / "VALIDATION.json").write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode("utf-8"))
    print(json.dumps({"status": result["status"], "convergence": convergence["status"], "formal_feature_admission": False}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recovery", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    analyze(args.recovery, args.output)
