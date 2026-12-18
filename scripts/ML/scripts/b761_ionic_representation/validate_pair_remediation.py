"""Audit a recovered ORCA remediation batch without changing the frozen inputs."""

import argparse
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np
from audit_pair_geometries import (
    MAX_NONBOND_RATIO,
    PACKAGE,
    ROOT,
    charged_fragments,
    digest,
    geometry_features,
    read_stationary_geometry,
    read_trajectory_tail,
    read_xyz,
    topology_diagnostics,
    write_csv,
)
from rdkit import Chem

BASE = ROOT / "outputs/b761_ionic_representation"
ENERGY = re.compile(r"FINAL SINGLE POINT ENERGY\s+([-+0-9.eEdD]+)")


def stationary_energy(text):
    final = text.rsplit("FINAL ENERGY EVALUATION AT THE STATIONARY POINT", 1)[-1]
    matches = ENERGY.findall(final.split("ORCA TERMINATED NORMALLY", 1)[0])
    if not matches:
        raise ValueError("Missing stationary-point energy")
    value = float(matches[-1].replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError("Nonfinite stationary-point energy")
    return value


def crosscheck(reference, recovered, name):
    if recovered.symbols != reference.symbols or not np.allclose(
        recovered.points, reference.points, atol=2e-6, rtol=0
    ):
        raise ValueError(f"{name} disagrees with stationary-point log geometry")


def audit_result(folder, initial, molecule):
    files = {}
    for name in ("job.out", "job.xyz", "job_trj.xyz"):
        path = folder / name
        if path.is_file():
            files[name] = path.read_bytes()
    info = {"output_sha256": {name: digest(data) for name, data in files.items()}}
    if not files.get("job.out"):
        return {**info, "status": "AWAITING_LOG"}, None
    text = files["job.out"].decode(errors="replace")
    if "ORCA TERMINATED NORMALLY" not in text:
        return {**info, "status": "INCOMPLETE_OR_ABNORMAL_LOG"}, None
    try:
        count = len(initial.symbols)
        optimized = read_stationary_geometry(text, count)
        if optimized.symbols != initial.symbols:
            raise ValueError("Stationary-point atom order differs from submitted geometry")
        info["energy_hartree"] = stationary_energy(text)
        if "job.xyz" not in files:
            return {**info, "status": "AWAITING_NATIVE_XYZ"}, None
        crosscheck(optimized, read_xyz(files["job.xyz"].decode()), "job.xyz")
        if "job_trj.xyz" in files:
            crosscheck(
                optimized, read_trajectory_tail(files["job_trj.xyz"].decode(), count), "job_trj.xyz"
            )
    except (ValueError, IndexError) as exc:
        return {
            **info,
            "status": "REJECTED_NUMERICAL_OR_GEOMETRY_EVIDENCE",
            "reason": str(exc),
        }, None

    cation, anion = charged_fragments(molecule)
    distances, changed, ratio = topology_diagnostics(
        molecule, initial.points, optimized.points, (cation, anion)
    )
    info.update(min_interionic_radius_ratio=ratio, source_bond_outliers=changed)
    if changed or ratio < MAX_NONBOND_RATIO:
        info.update(status="REJECTED_SOURCE_CONNECTIVITY_SCREEN")
        return info, None
    info.update(status="ACCEPTED_GEOMETRY_PROXY")
    return info, geometry_features(molecule, optimized.points, distances, cation, anion)


def run(inputs, receipt_path, results, output):
    manifest = (inputs / "manifest.json").read_bytes()
    jobs = json.loads(manifest)["jobs"]
    receipt = json.loads(receipt_path.read_bytes())
    if (
        not jobs
        or len(jobs) != len({job["run"] for job in jobs})
        or len(jobs) != receipt["count"]
        or digest(manifest) != receipt["manifest_sha256"]
        or receipt["array_index"] != {str(i): job["run"] for i, job in enumerate(jobs, 1)}
    ):
        raise ValueError("Submission receipt does not identify this run manifest")

    original = {
        job["inchikey"]: job
        for job in json.loads((ROOT / PACKAGE / "manifest.json").read_bytes())["jobs"]
    }
    evidence, features = [], []
    for job in jobs:
        name, key = job["run"], job["inchikey"]
        if not re.fullmatch(r"(BMIM_BF4|BMIM_PF6|EMIM_EtSO4)_[123]", name):
            raise ValueError(f"Invalid run name: {name}")
        xyz = (inputs / name / "geom.xyz").read_bytes()
        inp = (inputs / name / "job.inp").read_bytes()
        if digest(xyz) != job["geometry_sha256"] or digest(inp) != job["input_sha256"]:
            raise ValueError(f"Submitted input checksum mismatch: {name}")
        initial = read_xyz(xyz.decode())
        molecule = Chem.AddHs(Chem.MolFromSmiles(original[key]["smiles"]))
        if Chem.MolToInchiKey(Chem.RemoveHs(molecule)) != key or initial.symbols != tuple(
            atom.GetSymbol() for atom in molecule.GetAtoms()
        ):
            raise ValueError(f"Identity or atom order mismatch: {name}")
        info, proxy = audit_result(results / name, initial, molecule)
        base = {"run": name, "inchikey": key, "geometry_sha256": job["geometry_sha256"]}
        evidence.append({**base, **info})
        if proxy is not None:
            features.append(
                {"run": name, "inchikey": key, "energy_hartree": info["energy_hartree"], **proxy}
            )

    output.mkdir(parents=True, exist_ok=True)
    statuses = dict(Counter(row["status"] for row in evidence))
    submitted_by_salt = Counter(row["inchikey"] for row in evidence)
    accepted_by_salt = Counter(row["inchikey"] for row in features)
    counts_by_salt = {
        key: {"submitted": submitted_by_salt[key], "accepted": accepted_by_salt[key]}
        for key in sorted(submitted_by_salt)
    }
    payload = {
        "job_id": receipt["job_id"],
        "submitted": len(jobs),
        "statuses": statuses,
        "by_salt": counts_by_salt,
        "runs": evidence,
        "scope": "Per-start gas-phase proxies; no conformer deduplication or liquid-state inference.",
    }
    (output / "acceptance.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    write_csv(
        output / "accepted_geometry_proxies.csv",
        features,
        [
            "run",
            "inchikey",
            "energy_hartree",
            "m2_center_of_mass_separation_A",
            "m2_nearest_interionic_atom_A",
            "m2_nearest_interionic_heavy_atom_A",
            "m2_heavy_contacts_lt_3p5_A",
        ],
    )
    return statuses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=BASE / "pair_remediation_inputs")
    parser.add_argument("--receipt", type=Path, default=BASE / "pair_remediation_submission.json")
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.inputs, args.receipt, args.results, args.output)))


if __name__ == "__main__":
    main()
