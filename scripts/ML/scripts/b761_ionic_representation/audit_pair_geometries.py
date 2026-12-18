"""Audit frozen gas-phase ion-pair geometries and emit topology-screened M2 proxies."""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import pathlib
from typing import NamedTuple

import numpy as np
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
LEDGER = pathlib.Path("outputs/b751_transfer/orca_acceptance_ledger.csv")
PACKAGE = pathlib.Path("outputs/b740_expansion/dft_expansion/package_opt")
OUT = pathlib.Path("outputs/b761_ionic_representation")
FINAL_MARKER = "FINAL ENERGY EVALUATION AT THE STATIONARY POINT"
CARTESIAN_MARKER = "CARTESIAN COORDINATES (ANGSTROEM)"
MAX_BOND_RATIO = 1.50
MIN_BOND_RATIO = 0.70
MAX_NONBOND_RATIO = 0.80
HEAVY_CONTACT_ANGSTROM = 3.5


class Geometry(NamedTuple):
    symbols: tuple[str, ...]
    points: np.ndarray


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def normalize_historical_hash(payload, expected):
    """Frozen text evidence can differ in newline representation after checkout."""
    lf = payload.replace(b"\r\n", b"\n")
    if expected not in {digest(payload), digest(lf), digest(lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Frozen geometry hash mismatch")


def atom_rows(lines, count):
    coordinates = []
    symbols = []
    for line in lines:
        parts = line.split()
        if len(parts) != 4 or parts[0] not in _ELEMENTS:
            raise ValueError("Invalid coordinate row")
        symbols.append(parts[0])
        coordinates.append([float(value) for value in parts[1:]])
    points = np.asarray(coordinates, dtype=float)
    if points.shape != (count, 3) or not np.isfinite(points).all():
        raise ValueError("Incomplete or non-finite coordinates")
    return Geometry(tuple(symbols), points)


_PERIODIC_TABLE = Chem.GetPeriodicTable()
_ELEMENTS = {_PERIODIC_TABLE.GetElementSymbol(i) for i in range(1, 119)}


def read_xyz(text):
    lines = text.splitlines()
    count = int(lines[0])
    return atom_rows(lines[2:], count)


def read_stationary_geometry(text, count):
    stationary = text.rfind(FINAL_MARKER)
    converged = text.rfind("THE OPTIMIZATION HAS CONVERGED", 0, stationary)
    terminal = text.rfind("ORCA TERMINATED NORMALLY")
    if not 0 <= converged < stationary < terminal:
        raise ValueError("Missing accepted optimization or stationary-point markers")
    final_evaluation = text[stationary:terminal]
    if (
        "SCF CONVERGED AFTER" not in final_evaluation
        or "FINAL SINGLE POINT ENERGY" not in final_evaluation
    ):
        raise ValueError("Missing final stationary-point SCF or energy")
    block = text.index(CARTESIAN_MARKER, stationary, terminal)
    first_rows = text[block:terminal].splitlines()[2 : 2 + count]
    return atom_rows(first_rows, count)


def read_trajectory_tail(text, count):
    lines = text.splitlines()
    frame_length = count + 2
    if len(lines) < frame_length or len(lines) % frame_length:
        raise ValueError("Missing or incomplete final trajectory frame")
    return read_xyz("\n".join(lines[-frame_length:]))


def charged_fragments(mol):
    by_sign = {}
    for indices in Chem.GetMolFrags(mol):
        formal_charge = sum(mol.GetAtomWithIdx(index).GetFormalCharge() for index in indices)
        if formal_charge == 0 or formal_charge in by_sign:
            raise ValueError("Need one explicitly charged fragment per role")
        by_sign[formal_charge] = list(indices)
    if len(by_sign) != 2 or sum(by_sign) != 0:
        raise ValueError("Expected an electroneutral two-fragment pair")
    return next(by_sign[q] for q in by_sign if q > 0), next(by_sign[q] for q in by_sign if q < 0)


def topology_diagnostics(mol, initial, optimized, groups):
    distances = np.linalg.norm(optimized[:, None, :] - optimized[None, :, :], axis=-1)
    radii = np.asarray(
        [_PERIODIC_TABLE.GetRcovalent(atom.GetAtomicNum()) for atom in mol.GetAtoms()]
    )
    changed_bonds = []
    for bond in mol.GetBonds():
        i = bond.GetBeginAtomIdx()
        j = bond.GetEndAtomIdx()
        actual = distances[i, j]
        reference = np.linalg.norm(initial[i] - initial[j])
        radius_sum = radii[i] + radii[j]
        if actual > MAX_BOND_RATIO * radius_sum or actual < MIN_BOND_RATIO * radius_sum:
            changed_bonds.append(
                {
                    "atom_i_1based": i + 1,
                    "atom_j_1based": j + 1,
                    "element_i": mol.GetAtomWithIdx(i).GetSymbol(),
                    "element_j": mol.GetAtomWithIdx(j).GetSymbol(),
                    "initial_angstrom": round(float(reference), 6),
                    "optimized_angstrom": round(float(actual), 6),
                    "covalent_radius_sum_angstrom": round(float(radius_sum), 6),
                }
            )
    i, j = np.ix_(*groups)
    interionic_ratio = distances[i, j] / (radii[i] + radii[j])
    return distances, changed_bonds, float(interionic_ratio.min())


def geometry_features(mol, points, distances, cation, anion):
    weights = np.asarray([atom.GetMass() for atom in mol.GetAtoms()])
    center_positive = np.average(points[cation], weights=weights[cation], axis=0)
    center_negative = np.average(points[anion], weights=weights[anion], axis=0)
    heavy_cation = [i for i in cation if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
    heavy_anion = [i for i in anion if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
    heavy_pairs = distances[np.ix_(heavy_cation, heavy_anion)]
    return {
        "m2_center_of_mass_separation_A": float(np.linalg.norm(center_positive - center_negative)),
        "m2_nearest_interionic_atom_A": float(distances[np.ix_(cation, anion)].min()),
        "m2_nearest_interionic_heavy_atom_A": float(heavy_pairs.min()),
        "m2_heavy_contacts_lt_3p5_A": int(np.sum(heavy_pairs < HEAVY_CONTACT_ANGSTROM)),
    }


def parse_one(root, row, member):
    key = row["inchikey"]
    smiles = member["smiles"]
    if smiles != row["smiles"]:
        raise ValueError("Ledger and package SMILES disagree")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or Chem.MolToInchiKey(mol) != key:
        raise ValueError("Frozen SMILES is not verified against its key")
    mol = Chem.AddHs(mol)
    cation, anion = charged_fragments(mol)
    ordered = tuple(atom.GetSymbol() for atom in mol.GetAtoms())
    initial_path = root / PACKAGE / "jobs" / key / "geom.xyz"
    initial_bytes = initial_path.read_bytes()
    normalize_historical_hash(initial_bytes, member["geom_sha256"])
    initial = read_xyz(initial_bytes.decode())
    output_path = root / row["source_output"]
    output_bytes = output_path.read_bytes()
    if digest(output_bytes) != row["output_sha256"]:
        raise ValueError("Accepted-job output hash mismatch")
    optimized = read_stationary_geometry(output_bytes.decode(errors="replace"), member["n_atoms"])
    if initial.symbols != ordered or optimized.symbols != ordered:
        raise ValueError("RDKit, frozen original input, and ORCA element order disagree")
    xyz_path = output_path.with_suffix(".xyz")
    xyz_verified = False
    if xyz_path.exists():
        xyz = read_xyz(xyz_path.read_text())
        if xyz.symbols != ordered or not np.allclose(
            xyz.points, optimized.points, rtol=0, atol=2e-6
        ):
            raise ValueError("Recovered final XYZ disagrees with stationary-point log coordinates")
        xyz_verified = True
    trajectory_path = output_path.with_name("job_trj.xyz")
    trajectory_verified = False
    if trajectory_path.exists():
        final_frame = read_trajectory_tail(trajectory_path.read_text(), member["n_atoms"])
        if final_frame.symbols != ordered or not np.allclose(
            final_frame.points, optimized.points, rtol=0, atol=2e-6
        ):
            raise ValueError(
                "Recovered trajectory tail disagrees with stationary-point log coordinates"
            )
        trajectory_verified = True
    _, initial_bond_failures, initial_interionic_ratio = topology_diagnostics(
        mol, initial.points, initial.points, (cation, anion)
    )
    distances, damaged, minimum_ratio = topology_diagnostics(
        mol, initial.points, optimized.points, (cation, anion)
    )
    evidence = {
        "initial_geom_sha256_frozen": member["geom_sha256"],
        "source_output_sha256": row["output_sha256"],
        "cation_atom_indices_1based": " ".join(str(i + 1) for i in cation),
        "anion_atom_indices_1based": " ".join(str(i + 1) for i in anion),
        "recovered_xyz_verified": xyz_verified,
        "recovered_trajectory_tail_verified": trajectory_verified,
        "initial_min_interionic_covalent_radius_ratio": round(initial_interionic_ratio, 6),
        "initial_graph_bond_outliers": len(initial_bond_failures),
        "min_interionic_covalent_radius_ratio": round(minimum_ratio, 6),
        "changed_bonds": json.dumps(damaged),
    }
    if damaged:
        return "REJECTED_SOURCE_GRAPH_BOND_INTEGRITY", evidence, None
    if minimum_ratio < MAX_NONBOND_RATIO:
        return "REJECTED_INTERIONIC_CONTACT_TOO_SHORT", evidence, None
    return (
        "GEOMETRY_PROXY_READY",
        evidence,
        geometry_features(mol, optimized.points, distances, cation, anion),
    )


def write_csv(path, rows, columns):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, columns)
        writer.writeheader()
        writer.writerows(rows)


def run(root, out):
    with (root / LEDGER).open(encoding="utf-8", newline="") as file:
        frozen = list(csv.DictReader(file))
    salts = [row for row in frozen if row["fragment_stratum"] == "salt"]
    jobs = json.loads((root / PACKAGE / "manifest.json").read_text())["jobs"]
    manifest = {entry["inchikey"]: entry for entry in jobs}
    if len(frozen) != 67 or len(manifest) != 67 or len(salts) != 27:
        raise ValueError("Unexpected frozen transfer cohort cardinality")
    evidence_records = []
    features = []
    for row in salts:
        key = row["inchikey"]
        evidence = {
            "inchikey": key,
            "name": row["name"],
            "structural_encoding": row["structural_encoding"],
            "source_output": row["source_output"],
        }
        if row["structural_encoding"] != "explicit_ions":
            status = "EXCLUDED_NEUTRAL_FRAGMENT_ENCODING"
        elif row["status"] != "ACCEPTED":
            status = "EXCLUDED_ORCA_GATE"
        else:
            try:
                status, details, proxy = parse_one(root, row, manifest[key])
            except (ValueError, OSError, IndexError) as exc:
                status = "REJECTED_GEOMETRY_PROVENANCE"
                evidence["error"] = str(exc)
            else:
                evidence.update(details)
                if proxy is not None:
                    features.append({"inchikey": key, "salt_id": key, **proxy})
        evidence_records.append({**evidence, "status": status})
    out.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for row in evidence_records for k in row))
    write_csv(out / "pair_geometry_audit.csv", evidence_records, fields)
    feature_names = [
        "inchikey",
        "salt_id",
        "m2_center_of_mass_separation_A",
        "m2_nearest_interionic_atom_A",
        "m2_nearest_interionic_heavy_atom_A",
        "m2_heavy_contacts_lt_3p5_A",
    ]
    write_csv(out / "pair_geometry_features.csv", features, feature_names)
    summary = {
        "salt_count": len(salts),
        "status_counts": dict(collections.Counter(row["status"] for row in evidence_records)),
        "geometry_source": "Original manifest geometry atom order plus the accepted ORCA stationary-point geometries.",
        "explicit_initial_contact_ratio_below_0p8": sum(
            0 <= row.get("initial_min_interionic_covalent_radius_ratio", 1.0) < MAX_NONBOND_RATIO
            for row in evidence_records
        ),
        "explicit_native_xyz_crossvalidated": sum(
            bool(row.get("recovered_xyz_verified")) for row in evidence_records
        ),
        "explicit_native_trajectory_crossvalidated": sum(
            bool(row.get("recovered_trajectory_tail_verified")) for row in evidence_records
        ),
        "explicit_initial_bond_outliers": sum(
            bool(row.get("initial_graph_bond_outliers")) for row in evidence_records
        ),
        "historical_ledger_sha256": digest((root / LEDGER).read_bytes()),
        "geometry_screen": {
            "max_source_graph_bond_ratio_to_covalent_radii": MAX_BOND_RATIO,
            "min_source_graph_bond_ratio_to_covalent_radii": MIN_BOND_RATIO,
            "min_interionic_ratio_to_covalent_radii": MAX_NONBOND_RATIO,
        },
        "scope": (
            "Single gas-phase stationary geometry. Bond-distance screening does not certify "
            "electronic state, binding energy, conformer populations, or liquid association."
        ),
    }
    (out / "pair_geometry_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary["status_counts"], sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=pathlib.Path, default=ROOT)
    parser.add_argument("--out", type=pathlib.Path)
    args = parser.parse_args()
    run(args.root, args.out or args.root / OUT)
