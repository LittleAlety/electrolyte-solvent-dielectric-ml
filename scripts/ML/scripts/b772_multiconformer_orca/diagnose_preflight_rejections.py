"""Diagnose proton ownership and other close contacts without changing the source-graph gate."""

import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b772_multiconformer_orca/preflight"
INPUT = ROOT / "outputs/b770_geometry_remediation/preflight_nonimidazolium/jobs"
RAW = Path("E:/workspace/b772-preflight-return-4818135")
TABLE = Chem.GetPeriodicTable()


def classify_proton_ownership(molecule, initial_points, final_points):
    """Return geometric candidates for an N/O-bound H relocating to another fragment's N/O.

    Candidates require a shorter new N/O-H contact in covalent-distance range,
    an initial geometry favouring the original donor, and a final distance
    difference above 0.1 A. The result is a candidate, with the liquid state unresolved.
    Atom indices in the returned records are one-based.
    """
    fragments = Chem.GetMolFrags(molecule)
    fragment_of = {i: part for part, atoms in enumerate(fragments) for i in atoms}
    evidence = []
    for hydrogen in molecule.GetAtoms():
        h = hydrogen.GetIdx()
        if hydrogen.GetAtomicNum() != 1:
            continue
        donors = [a for a in hydrogen.GetNeighbors() if a.GetSymbol() in {"N", "O"}]
        if len(donors) != 1:
            continue
        donor = donors[0].GetIdx()
        foreign = [
            a.GetIdx()
            for a in molecule.GetAtoms()
            if a.GetSymbol() in {"N", "O"} and fragment_of[a.GetIdx()] != fragment_of[h]
        ]
        if not foreign:
            continue
        acceptor = min(foreign, key=lambda i: np.linalg.norm(final_points[h] - final_points[i]))
        initial_donor = float(np.linalg.norm(initial_points[h] - initial_points[donor]))
        initial_acceptor = float(np.linalg.norm(initial_points[h] - initial_points[acceptor]))
        final_donor = float(np.linalg.norm(final_points[h] - final_points[donor]))
        final_acceptor = float(np.linalg.norm(final_points[h] - final_points[acceptor]))
        radius_sum = TABLE.GetRcovalent(
            molecule.GetAtomWithIdx(acceptor).GetAtomicNum()
        ) + TABLE.GetRcovalent(1)
        if (
            initial_acceptor > initial_donor + 0.1
            and final_acceptor < final_donor - 0.1
            and final_acceptor <= 1.3 * radius_sum
        ):
            evidence.append(
                {
                    "hydrogen_atom_1based": h + 1,
                    "donor_atom_1based": donor + 1,
                    "acceptor_atom_1based": acceptor + 1,
                    "initial_donor_H_A": initial_donor,
                    "initial_acceptor_H_A": initial_acceptor,
                    "final_donor_H_A": final_donor,
                    "final_acceptor_H_A": final_acceptor,
                    "new_contact_radius_ratio": final_acceptor / radius_sum,
                    "ownership_coordinate_A": final_donor - final_acceptor,
                    "classification": "GAS_PHASE_PROTON_TRANSFER_CANDIDATE",
                }
            )
    return evidence


def read_xyz(path):
    lines = path.read_text().splitlines()
    count = int(lines[0])
    rows = [line.split() for line in lines[2 : 2 + count]]
    return tuple(row[0] for row in rows), np.array([[float(x) for x in row[1:]] for row in rows])


def trajectory_frames(path):
    lines = path.read_text().splitlines()
    frames, cursor = [], 0
    while cursor < len(lines):
        if not lines[cursor].strip():
            cursor += 1
            continue
        count = int(lines[cursor])
        rows = [line.split() for line in lines[cursor + 2 : cursor + 2 + count]]
        frames.append(np.array([[float(x) for x in row[1:]] for row in rows]))
        cursor += count + 2
    return frames


def mayer_bonds(text):
    stationary = text.rsplit("FINAL ENERGY EVALUATION AT THE STATIONARY POINT", 1)[-1]
    section = stationary.split("MAYER POPULATION ANALYSIS", 1)[-1].split("TIMINGS", 1)[0]
    pattern = r"B\(\s*(\d+)-\w+\s*,\s*(\d+)-\w+\s*\)\s*:\s*([0-9.]+)"
    return {
        tuple(sorted((int(i) + 1, int(j) + 1))): float(order)
        for i, j, order in re.findall(pattern, section)
    }


def write_csv(path, records):
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]) if records else ["run"])
        writer.writeheader()
        writer.writerows(records)


def main():
    acceptance = json.loads((OUT / "acceptance.json").read_bytes())
    package = json.loads(
        (ROOT / "outputs/b740_expansion/dft_expansion/package_opt/manifest.json").read_bytes()
    )
    graphs = {row["inchikey"]: row["smiles"] for row in package["jobs"]}
    completed, contacts, protons = [], [], []
    for row in acceptance["runs"]:
        run, key = row["run"], row["inchikey"]
        final_path = RAW / run / "job.xyz"
        if not row.get("output_sha256") or not final_path.exists():
            continue
        for filename, expected in row["output_sha256"].items():
            if hashlib.sha256((RAW / run / filename).read_bytes()).hexdigest() != expected:
                raise ValueError("Recovered output SHA mismatch")
        molecule = Chem.AddHs(Chem.MolFromSmiles(graphs[key]))
        symbols, initial = read_xyz(INPUT / run / "geom.xyz")
        final_symbols, final = read_xyz(final_path)
        if symbols != final_symbols or symbols != tuple(a.GetSymbol() for a in molecule.GetAtoms()):
            raise ValueError("Atom order mismatch")
        text = (RAW / run / "job.out").read_text(errors="replace")
        mayer = mayer_bonds(text)
        candidates = classify_proton_ownership(molecule, initial, final)
        frames = trajectory_frames(RAW / run / "job_trj.xyz")
        for candidate in candidates:
            h = candidate["hydrogen_atom_1based"] - 1
            donor = candidate["donor_atom_1based"] - 1
            acceptor = candidate["acceptor_atom_1based"] - 1
            candidate.update(
                run=run,
                inchikey=key,
                original_geometry_screen_status=row.get("geometry_screen_status", row["status"]),
                donor_H_Mayer=mayer.get(tuple(sorted((donor + 1, h + 1)))),
                acceptor_H_Mayer=mayer.get(tuple(sorted((acceptor + 1, h + 1)))),
                trajectory_frames=len(frames),
                first_candidate_frame_1based=next(
                    (
                        i + 1
                        for i, frame in enumerate(frames)
                        if any(
                            record["hydrogen_atom_1based"] == h + 1
                            for record in classify_proton_ownership(molecule, initial, frame)
                        )
                    ),
                    None,
                ),
            )
            protons.append(candidate)
        source = {
            tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in molecule.GetBonds()
        }
        new_contacts = []
        for i in range(molecule.GetNumAtoms()):
            for j in range(i + 1, molecule.GetNumAtoms()):
                if (i, j) in source:
                    continue
                a, b = molecule.GetAtomWithIdx(i), molecule.GetAtomWithIdx(j)
                radius = TABLE.GetRcovalent(a.GetAtomicNum()) + TABLE.GetRcovalent(b.GetAtomicNum())
                distance = float(np.linalg.norm(final[i] - final[j]))
                if distance <= 1.3 * radius:
                    contact = {
                        "run": run,
                        "atom_i_1based": i + 1,
                        "atom_j_1based": j + 1,
                        "elements": a.GetSymbol() + "-" + b.GetSymbol(),
                        "initial_A": float(np.linalg.norm(initial[i] - initial[j])),
                        "final_A": distance,
                        "radius_ratio": distance / radius,
                        "Mayer_order_if_printed_above_0p1": mayer.get((i + 1, j + 1)),
                    }
                    new_contacts.append(contact)
                    contacts.append(contact)
        stationary = text.rsplit("FINAL ENERGY EVALUATION AT THE STATIONARY POINT", 1)[-1]
        number = r"([-+]?[0-9]+\.[0-9]+)"
        scf = re.findall(r"Total Energy\s*:\s*" + number + r"\s+Eh", stationary)
        dispersion = re.findall(r"Dispersion correction\s+" + number, stationary)
        gcp = re.findall(r"gCP correction\s+" + number, stationary)
        final_energies = re.findall(r"FINAL SINGLE POINT ENERGY\s+" + number, stationary)
        components = [
            float(values[-1]) if values else None
            for values in (scf, dispersion, gcp, final_energies)
        ]
        residual = (
            sum(components[:3]) - components[3]
            if all(value is not None for value in components)
            else None
        )
        completed.append(
            {
                "run": run,
                "inchikey": key,
                "original_geometry_screen_status": row.get("geometry_screen_status", row["status"]),
                "proton_ownership_candidates": len(candidates),
                "new_close_contacts": len(new_contacts),
                "diagnostic_classification": (
                    "GAS_PHASE_PROTON_TRANSFER_CANDIDATE"
                    if candidates
                    else "NO_PROTON_TRANSFER_CANDIDATE_DETECTED"
                ),
                "SCF_energy_hartree": components[0],
                "D4_hartree": components[1],
                "gCP_hartree": components[2],
                "composite_final_hartree": components[3],
                "component_rounding_residual_hartree": residual,
            }
        )
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUT / "proton_transfer_candidates.csv", protons)
    write_csv(OUT / "diagnostic_new_contacts.csv", contacts)
    write_csv(OUT / "completed_identity_diagnosis.csv", completed)
    summary = {
        "completed_starts_diagnosed": len(completed),
        "proton_transfer_candidate_starts": len(protons),
        "scope": "Geometric candidates corroborated with Mayer orders; liquid speciation unresolved.",
        "geometry_gate_changed": False,
        "runs": completed,
    }
    (OUT / "rejection_diagnosis.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
