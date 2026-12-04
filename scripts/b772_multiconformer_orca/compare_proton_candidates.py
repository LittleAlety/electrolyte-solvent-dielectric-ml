"""Pairwise geometry and composite energy of archived ethanolammonium nitrate candidates."""
import csv
import hashlib
import json
import re
from itertools import combinations
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parents[2] / "outputs/b772_multiconformer_orca/preflight"
SALT = "LZJIBRSVPKKOSI-UHFFFAOYSA-O"
HEAVY = ["C", "C", "O", "N", "N", "O", "O", "O"]
HARTREE_KJ_MOL = 2625.49964


def proper_rmsd(a, b):
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    correction = np.diag([1., 1., np.linalg.det(u @ vt)])
    residual = a @ u @ correction @ vt - b
    return float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))


def candidate_geometry(row):
    raw = (BASE / "raw_completed" / row["run"] / "job.xyz").read_bytes()
    if hashlib.sha256(raw).hexdigest() != row["output_sha256"]["job.xyz"]:
        raise ValueError("Final XYZ hash mismatch")
    count, comment, *atoms = raw.decode().strip().splitlines()
    atoms = [line.split() for line in atoms]
    if int(count) != len(atoms) or [a[0] for a in atoms] != HEAVY + ["H"] * 8:
        raise ValueError("Unexpected atom map")
    transfers = row["proton_ownership_candidates"]
    if len(transfers) != 1 or transfers[0]["acceptor_atom_1based"] != 8:
        raise ValueError("Review candidate proton ownership before comparing")
    log = (BASE / "raw_completed" / row["run"] / "job.out").read_bytes()
    if hashlib.sha256(log).hexdigest() != row["output_sha256"]["job.out"]:
        raise ValueError("Native log hash mismatch")
    before, separator, tail = log.rpartition(b"FINAL SINGLE POINT ENERGY")
    if not separator or b"ORCA TERMINATED NORMALLY" not in tail:
        raise ValueError("Missing final composite energy or normal termination")
    block = before.rsplit(b"DFTD4 V", 1)[-1]
    corrections = [float(re.search(label + rb"\s+([-+0-9.]+)", block)[1])
                   for label in (b"Dispersion correction", b"gCP correction")]
    final = float(tail.split()[0])
    scf = row["numerical_gate"]["scf_total_energy_hartree"]
    if abs(final - scf - sum(corrections)) > 2e-9 or abs(final - row["energy_hartree"]) > 1e-9:
        raise ValueError("SCF + D4 + gCP inconsistent with final energy")
    energy = row["energy_hartree"]
    if "including D4 and gCP" not in row["canonical_energy_definition"] or abs(
        float(comment.split()[-1]) - energy
    ) > 1e-9:
        raise ValueError("Stationary-point composite energy mismatch")
    return np.array([a[1:] for a in atoms[:8]], dtype=float), energy


def compare(rows):
    geometries = {r["run"]: candidate_geometry(r) for r in rows
                  if r["inchikey"] == SALT and r["status"] == "GAS_PHASE_PROTON_TRANSFER_CANDIDATE"}
    for first, second in combinations(sorted(geometries), 2):
        a, ea = geometries[first]
        b, eb = geometries[second]
        # Only the two unprotonated nitrate oxygens share a heavy-atom role.
        rmsd = min(proper_rmsd(a, b), proper_rmsd(a, b[[0, 1, 2, 3, 4, 6, 5, 7]]))
        yield [first, second, f"{rmsd:.6f}", f"{(eb-ea)*HARTREE_KJ_MOL:.6f}"]


def main():
    rows = json.loads((BASE / "acceptance.json").read_bytes())["runs"]
    result = list(compare(rows))
    with (BASE / "proton_candidate_pairwise.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["first_run", "second_run", "heavy_atom_RMSD_A", "E_second_minus_first_kJ_mol"])
        writer.writerows(result)


if __name__ == "__main__":
    main()
