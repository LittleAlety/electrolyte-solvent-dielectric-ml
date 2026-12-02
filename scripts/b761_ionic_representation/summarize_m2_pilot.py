"""Summarize the B761 geometry pilot by salt, with ORCA provenance checks."""

import argparse
import csv
import itertools
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from audit_pair_geometries import PACKAGE, ROOT, digest, read_xyz
from rdkit import Chem

BASE = ROOT / "outputs/b761_ionic_representation"
LABELS = ROOT / "data/ionic_database/normalized/measurements.csv"
HARTREE_TO_KJ_MOL = 2625.499639
GEOMETRY = (
    "m2_center_of_mass_separation_A",
    "m2_nearest_interionic_atom_A",
    "m2_nearest_interionic_heavy_atom_A",
    "m2_heavy_contacts_lt_3p5_A",
)
FEATURES = (*GEOMETRY, "dipole_D", "isotropic_polarizability_au")
FLOAT = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?)"


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def unique_property(text, label):
    matches = re.findall(r"(?m)^\s*" + label + r"\s*:\s*" + FLOAT + r"\s*$", text)
    if len(matches) != 1:
        raise ValueError(f"Expected one final {label}, found {len(matches)}")
    value = float(matches[0].replace("D", "E").replace("d", "e"))
    if not np.isfinite(value) or value < 0:
        raise ValueError(f"Invalid {label}")
    return value


def aligned_rmsd(left, right, permutations):
    a = left - left.mean(axis=0)
    best = float("inf")
    for perm in permutations:
        b = right[list(perm)]
        b = b - b.mean(axis=0)
        u, _, vt = np.linalg.svd(a.T @ b)
        if np.linalg.det(u @ vt) < 0:
            u[:, -1] *= -1
        residual = a @ (u @ vt) - b
        best = min(best, np.sqrt(np.mean(np.sum(residual**2, axis=1))))
    return float(best)


def load_batch(name, raw, graphs, accepted, exposure):
    directory = BASE / name
    document = json.loads((directory / "acceptance.json").read_bytes())
    rows = read_csv(directory / "accepted_geometry_proxies.csv")
    if len(document["runs"]) != document["submitted"]:
        raise ValueError(f"Incorrect run denominator: {name}")
    passed = {
        (row["run"], row["inchikey"]): row
        for row in document["runs"]
        if row["status"] == "ACCEPTED_GEOMETRY_PROXY"
    }
    if len(rows) != len(passed) or {(r["run"], r["inchikey"]) for r in rows} != set(passed):
        raise ValueError(f"Feature table and acceptance ledger disagree: {name}")
    for row in rows:
        label, salt = row["run"], row["inchikey"]
        if label in accepted:
            raise ValueError(f"Duplicate accepted start: {label}")
        proof = passed[label, salt]
        log = (raw / label / "job.out").read_bytes()
        xyz = (raw / label / "job.xyz").read_bytes()
        expected = proof["output_sha256"]
        if digest(log) != expected["job.out"] or digest(xyz) != expected["job.xyz"]:
            raise ValueError(f"Output hash mismatch: {label}")
        text = log.decode(errors="replace")
        if "Program Version 6.1.1" not in text or "! r2SCAN-3c Opt" not in text:
            raise ValueError(f"Unexpected ORCA protocol: {label}")
        stationary = text.rsplit("FINAL ENERGY EVALUATION AT THE STATIONARY POINT", 1)[1]
        mu = unique_property(stationary, r"Magnitude \(Debye\)")
        alpha = unique_property(stationary, "Isotropic polarizability")
        if alpha <= 0:
            raise ValueError(f"Nonpositive polarizability: {label}")
        geometry = read_xyz(xyz.decode())
        heavy = Chem.MolFromSmiles(graphs[salt])
        molecule = Chem.AddHs(heavy)
        if geometry.symbols != tuple(atom.GetSymbol() for atom in molecule.GetAtoms()):
            raise ValueError(f"Unexpected atom order: {label}")
        values = {field: float(row[field]) for field in (*GEOMETRY, "energy_hartree")}
        if (
            not all(np.isfinite(v) for v in values.values())
            or values["energy_hartree"] != proof["energy_hartree"]
        ):
            raise ValueError(f"Invalid descriptor values: {label}")
        accepted[label] = (
            {
                "run": label,
                "inchikey": salt,
                "slurm_job_id": document["job_id"],
                **values,
                "dipole_D": mu,
                "isotropic_polarizability_au": alpha,
                "log_sha256": digest(log),
                "geometry_sha256": digest(xyz),
            },
            geometry.points[: heavy.GetNumAtoms()],
        )
    for row in document["runs"]:
        exposure[row["run"]].append({"job_id": document["job_id"], "status": row["status"]})


def run(original, continuation, output, *, remaining=None):
    graphs = {
        j["inchikey"]: j["smiles"]
        for j in json.loads((ROOT / PACKAGE / "manifest.json").read_bytes())["jobs"]
    }
    exposure = defaultdict(list)
    accepted = {}
    load_batch("pair_remediation_acceptance", original, graphs, accepted, exposure)
    load_batch("pair_remediation_continuation_acceptance", continuation, graphs, accepted, exposure)
    if remaining is not None:
        load_batch("pair_remediation_remaining_acceptance", remaining, graphs, accepted, exposure)
    if len(exposure) != 9:
        raise ValueError("Expected nine original starts after merging the retry")
    labels = defaultdict(list)
    for row in read_csv(LABELS):
        key = row["frozen_inchikey"] or row["salt_id"]
        if (
            row["admission"] == "ADMITTED"
            and row["endpoint_id"] == "EPS_RELAX_0"
            and row["system_type"] == "pure_ionic_liquid"
            and row["T_K"]
            and abs(float(row["T_K"]) - 298.15) <= 0.01
        ):
            labels[key].append(
                {
                    k: row[k]
                    for k in ("measurement_id", "doi", "team_id", "source_name", "value", "T_K")
                }
            )
    by_salt = defaultdict(list)
    for row, points in accepted.values():
        by_salt[row["inchikey"]].append((row, points))
    summary = {}
    for salt, items in sorted(by_salt.items()):
        heavy = Chem.MolFromSmiles(graphs[salt])
        permutations = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True)
        comparisons = [
            {"a": a["run"], "b": b["run"], "heavy_atom_rmsd_A": aligned_rmsd(x, y, permutations)}
            for (a, x), (b, y) in itertools.combinations(items, 2)
        ]
        rows = [r for r, _ in items]
        low = min(rows, key=lambda r: r["energy_hartree"])
        for row in rows:
            row["relative_energy_kJ_mol"] = (
                row["energy_hartree"] - low["energy_hartree"]
            ) * HARTREE_TO_KJ_MOL
        summary[salt] = {
            "accepted_starts": len(rows),
            "lowest_observed_energy_start": low["run"],
            "energetic_span_kJ_mol": max(row["relative_energy_kJ_mol"] for row in rows),
            "descriptor_min_max": {
                k: [min(r[k] for r in rows), max(r[k] for r in rows)] for k in FEATURES
            },
            "same_salt_rmsd": comparisons,
            "experimental_observations": labels[salt],
        }
    same_doi_contrasts = []
    for left, right in itertools.combinations(sorted(summary), 2):
        for a, b in itertools.product(labels[left], labels[right]):
            if a["doi"] == b["doi"] and abs(float(a["T_K"]) - float(b["T_K"])) <= 0.01:
                same_doi_contrasts.append(
                    {
                        "left_salt": left,
                        "right_salt": right,
                        "doi": a["doi"],
                        "left_measurement_id": a["measurement_id"],
                        "right_measurement_id": b["measurement_id"],
                        "epsilon_right_minus_left": round(float(b["value"]) - float(a["value"]), 8),
                    }
                )
    output.mkdir(parents=True, exist_ok=True)
    rows = sorted((r for r, _ in accepted.values()), key=lambda r: r["run"])
    with (output / "conformer_descriptors.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report = {
        "status": "EXPLORATORY",
        "original_starts": len(exposure),
        "accepted_starts": len(accepted),
        "salts": len(summary),
        "independent_salt_count": len(summary),
        "label_count": sum(len(r["experimental_observations"]) for r in summary.values()),
        "model_increment": "NOT_TESTABLE_WITH_THREE_SALTS",
        "by_salt": summary,
        "same_doi_temperature_matched_contrasts": same_doi_contrasts,
        "attempts_by_start": dict(exposure),
        "label_registry_sha256": digest(LABELS.read_bytes()),
        "scope": "Gas-phase conformer proxies; relative energies only within salt. Accepted starts are not independent samples.",
    }
    (output / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-raw", required=True, type=Path)
    parser.add_argument("--continuation-raw", required=True, type=Path)
    parser.add_argument("--remaining-raw", type=Path)
    parser.add_argument("--output", type=Path, default=BASE / "m2_three_salt_pilot")
    args = parser.parse_args()
    run(args.original_raw, args.continuation_raw, args.output, remaining=args.remaining_raw)


if __name__ == "__main__":
    main()
