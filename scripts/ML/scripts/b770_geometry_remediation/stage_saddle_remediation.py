"""Stage two-sided reoptimization of the strongest pilot instability per salt."""

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b770_geometry_remediation"
OUT = BASE / "saddle_remediation_inputs"
BOHR_TO_ANGSTROM = 0.529177210903
MAX_ATOM_DISPLACEMENT_A = 0.15
SPEC = (
    b"! r2SCAN-3c TightOpt NumFreq\n\n%pal nprocs 4 end\n%maxcore 2000\n"
    b"%geom MaxIter 300 end\n%elprop Polar 1 end\n\n* xyzfile 0 1 geom.xyz\n"
)


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def section(hessian, name):
    return hessian.split(f"${name}\n", 1)[1].split("\n$", 1)[0].strip().splitlines()


def displacement(hessian, xyz, expected_frequency):
    atoms = section(hessian, "atoms")
    n_atoms = int(atoms[0])
    hess_atoms = [line.split() for line in atoms[1:]]
    coordinates = [line.split() for line in xyz.splitlines()[2:] if line.strip()]
    if int(xyz.splitlines()[0]) != n_atoms or len(hess_atoms) != n_atoms:
        raise ValueError("Hessian and input atom counts differ")
    symbols = [atom[0] for atom in coordinates]
    original = np.array([atom[1:] for atom in coordinates], dtype=float)
    reference = np.array([atom[2:] for atom in hess_atoms], dtype=float) * BOHR_TO_ANGSTROM
    if symbols != [atom[0] for atom in hess_atoms] or not np.allclose(
        original, reference, atol=2e-6, rtol=0
    ):
        raise ValueError("Hessian geometry does not match original input")
    dimension = 3 * n_atoms
    frequencies = section(hessian, "vibrational_frequencies")
    if int(frequencies[0]) != dimension:
        raise ValueError("Unexpected Hessian frequency dimension")
    frequency_rows = [line.split() for line in frequencies[1:]]
    if [int(row[0]) for row in frequency_rows] != list(range(dimension)):
        raise ValueError("Unexpected Hessian frequency indices")
    index, frequency = min(
        ((int(row), float(value)) for row, value in frequency_rows[6:]), key=lambda row: row[1]
    )
    if abs(frequency - expected_frequency) > 0.01:
        raise ValueError("Hessian and accepted log frequencies disagree")

    modes = section(hessian, "normal_modes")
    if list(map(int, modes[0].split())) != [dimension, dimension]:
        raise ValueError("Unexpected mode dimensions")
    for offset in range(1, len(modes), dimension + 1):
        columns = list(map(int, modes[offset].split()))
        if index not in columns:
            continue
        rows = [line.split() for line in modes[offset + 1 : offset + 1 + dimension]]
        if [int(row[0]) for row in rows] != list(range(dimension)):
            raise ValueError("Unexpected mode row indices")
        column = columns.index(index) + 1
        mode = np.array([float(row[column]) for row in rows]).reshape(n_atoms, 3)
        maximum = np.linalg.norm(mode, axis=1).max()
        if not np.isfinite(maximum) or maximum == 0:
            raise ValueError("Invalid displacement mode")
        return symbols, original, mode * (MAX_ATOM_DISPLACEMENT_A / maximum), index, frequency
    raise ValueError("Missing mode column")


def main():
    acceptance = json.loads((BASE / "frequency_acceptance.json").read_bytes())
    source = BASE / "frequency_inputs"
    source_jobs = {
        row["run"]: row for row in json.loads((source / "manifest.json").read_bytes())["jobs"]
    }
    raw = Path(f"E:/workspace/b77-frequency-return-{acceptance['job_id']}")
    candidates = sorted(
        (row for row in acceptance["runs"] if row["status"] == "REJECTED_IMAGINARY_MODE"),
        key=lambda row: row["minimum_vibrational_cm_inverse"],
    )
    jobs, seen = [], set()
    for row in candidates:
        parent, key = row["run"], row["inchikey"]
        if key in seen or row["scheduler_state"] != "COMPLETED" or row["exit_code"] != "0:0":
            continue
        seen.add(key)
        hessian = (raw / parent / "job.hess").read_bytes()
        xyz = (source / parent / "geom.xyz").read_bytes()
        if digest(hessian) != row["output_sha256"]["job.hess"]:
            raise ValueError(f"Hessian checksum mismatch for {parent}")
        if digest(xyz) != source_jobs[parent]["geometry_sha256"]:
            raise ValueError(f"Parent input checksum mismatch for {parent}")
        symbols, original, mode, index, frequency = displacement(
            hessian.decode("ascii"), xyz.decode("ascii"), row["minimum_vibrational_cm_inverse"]
        )
        for number, sign in [(1, -1), (2, 1)]:
            run = f"{parent}_mode{index}_{number}"
            positions = original + sign * mode
            lines = [
                f"{symbol:2s} {x:17.10f} {y:17.10f} {z:17.10f}"
                for symbol, (x, y, z) in zip(symbols, positions, strict=True)
            ]
            geometry = (
                f"{len(lines)}\n{parent}, mode {index}, direction {sign:+d}\n"
                + "\n".join(lines)
                + "\n"
            ).encode("ascii")
            folder = OUT / run
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "geom.xyz").write_bytes(geometry)
            (folder / "job.inp").write_bytes(SPEC)
            jobs.append(
                {
                    "run": run,
                    "inchikey": key,
                    "parent_run": parent,
                    "parent_frequency_job_id": acceptance["job_id"],
                    "parent_hessian_sha256": digest(hessian),
                    "parent_geometry_sha256": digest(xyz),
                    "mode_index": index,
                    "frequency_cm_inverse": frequency,
                    "direction": sign,
                    "max_atom_displacement_A": MAX_ATOM_DISPLACEMENT_A,
                    "geometry_sha256": digest(geometry),
                    "input_sha256": digest(SPEC),
                }
            )
    manifest = {"scope": "PILOT_SADDLE_REMEDIATION", "jobs": jobs}
    (OUT / "manifest.json").write_bytes((json.dumps(manifest, indent=2) + "\n").encode())
    print(json.dumps({"staged": len(jobs), "salts": len(seen)}))


if __name__ == "__main__":
    main()
