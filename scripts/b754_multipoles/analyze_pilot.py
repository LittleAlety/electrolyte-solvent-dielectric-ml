"""Validate the neutral quadrupole outputs and assess pilot-only predictive value."""

import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "b751_transfer"))
from run_full_cohort_transfer import historical, write_csv
from run_pilot import CONTROL, OUT, ROOT, ROTATION, SHIFT, read_json, sha

TRANSFER = ROOT / "outputs/b751_transfer/paired_predictions.csv"


def tensor(values):
    xx, yy, zz, xy, xz, yz = map(float, values)
    return np.asarray([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


def parse(text):
    evidence = (
        r"Program Version 6\.1\.1",
        r"\bR2SCAN-3C\b",
        r"Total Charge\s+Charge\s+\.+\s+0\b",
        r"Multiplicity\s*:\s*1\b",
        r"SCF CONVERGED AFTER",
        r"Choice of electric origin\s+\.+ Center of mass",
        r"ORCA TERMINATED NORMALLY",
    )
    if not all(re.search(pattern, text, re.IGNORECASE) for pattern in evidence):
        raise ValueError("Missing method, charge, SCF, origin, or normal termination evidence")
    sections = re.split(r"(?m)^QUADRUPOLE MOMENT\s*$", text)
    if len(sections) != 2:
        raise ValueError("Expected one quadrupole tensor")
    block = sections[1]
    total = re.search(r"(?m)^\s*TOT\s+([^\n]+)\s+\(a\.u\.\)", block)
    diagonal = re.search(r"diagonalized tensor:\s*([^\n]+)\s+\(a\.u\.\)", block)
    origins = re.findall(
        r"Position of electric origin\s+\.+\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", text
    )
    if total is None or diagonal is None or not origins or "XX" not in block:
        raise ValueError("Incomplete Cartesian quadrupole metadata")
    q = tensor(total[1].split())
    eig = np.linalg.eigvalsh(q)
    if not np.isfinite(q).all() or not np.allclose(
        eig, sorted(map(float, diagonal[1].split())), atol=1e-7
    ):
        raise ValueError("Quadrupole eigenvalue mismatch")
    return q, np.asarray(origins[-1], dtype=float) * 0.529177210903


def evaluate(records):
    prediction = historical.baseline.load_csv(TRANSFER)
    by_key = historical.unique_by_identity(prediction, "transfer prediction")
    rows = [r for r in records if r["inchikey"] in by_key]
    q = np.asarray([[r["isotropic_au"], r["traceless_norm_au"]] for r in rows])
    y = np.asarray([float(by_key[r["inchikey"]]["epsilon"]) for r in rows])
    frozen = np.asarray([float(by_key[r["inchikey"]]["prediction_D"]) for r in rows])
    residuals = y - frozen
    offset = np.zeros(len(rows))
    extra = np.zeros(len(rows))
    for i in range(len(rows)):
        train = np.arange(len(rows)) != i
        offset[i] = residuals[train].mean()
        extra[i] = historical.baseline.fit_predict(q[train], residuals[train], q[i : i + 1])[0]
    gain = np.abs(y - frozen - offset) - np.abs(y - frozen - extra)
    doi = np.asarray([by_key[r["inchikey"]]["doi"] for r in rows])
    return {
        "n": len(y),
        "population": "12 prespecified neutral pilot molecules with 298 K label when available",
        "design": "LOO calibration of frozen D residuals, intercept vs intercept plus quadrupole invariants, Ridge 1",
        "offset_only_mae": float(np.abs(y - frozen - offset).mean()),
        "quadrupole_mae": float(np.abs(y - frozen - extra).mean()),
        "paired_mae_gain": float(gain.mean()),
        "leave_one_doi_out_gain": {
            d: float(gain[doi != d].mean()) for d in np.unique(doi) if np.any(doi != d)
        },
        "transfer_prediction_sha256": sha(TRANSFER),
    }


def run():
    manifest = read_json(OUT / "manifest.json")
    collection = {r["job"]: r for r in read_json(OUT / "collection.json")}
    records, failures, matrices, origins = [], [], {}, {}
    for item in manifest["jobs"]:
        job = item["job"]
        state = collection[job]
        output = OUT / "results" / job / "job.out"
        try:
            if (
                state["state"] != "COMPLETED"
                or not output.exists()
                or sha(output) != state["files"].get("job.out")
            ):
                raise ValueError("Missing verified completed output")
            q, origin = parse(output.read_text(encoding="utf8", errors="replace"))
        except ValueError as error:
            failures.append({"job": job, "slurm_state": state["state"], "reason": str(error)})
            continue
        matrices[job], origins[job] = q, origin
        isotropic = float(np.trace(q) / 3)
        if not job.endswith("_frame_check"):
            records.append(
                {
                    "inchikey": item["inchikey"],
                    "name": item["compound"],
                    "family": item["group"],
                    "output_sha256": sha(output),
                    "origin_angstrom": origin.tolist(),
                    "tensor_e_bohr2": q.tolist(),
                    "isotropic_au": isotropic,
                    "traceless_norm_au": float(np.linalg.norm(q - np.eye(3) * isotropic)),
                }
            )
    control = f"{CONTROL}_frame_check"
    frame_check = {"status": "WAITING"}
    if control in matrices and CONTROL in matrices:
        error = float(np.max(np.abs(matrices[control] - ROTATION @ matrices[CONTROL] @ ROTATION.T)))
        origin_error = float(
            np.max(np.abs(origins[control] - (ROTATION @ origins[CONTROL] + SHIFT)))
        )
        frame_check = {
            "status": "PASS" if error <= 0.002 and origin_error <= 1e-5 else "FAIL",
            "tensor_max_abs_error_au": error,
            "origin_max_abs_error_angstrom": origin_error,
        }
    summary = {
        "tensor_definition": "ORCA Cartesian total second moments, e bohr^2; center of mass",
        "frame_check": frame_check,
        "n_requested": manifest["n_molecules"],
        "n_valid": len(records),
        "failures": failures,
        "pilot_gain": evaluate(records)
        if len(records) == 12 and frame_check["status"] == "PASS"
        else None,
    }
    if records:
        write_csv(OUT / "quadrupole_tensors.csv", records)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    print(json.dumps(summary))


if __name__ == "__main__":
    run()
