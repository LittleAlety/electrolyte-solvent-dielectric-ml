"""Audit historical salt inputs and stage v7.7 geometry and frequency jobs."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b761_ionic_representation"))
from audit_pair_geometries import (
    PACKAGE,
    charged_fragments,
    digest,
    normalize_historical_hash,
    read_xyz,
    topology_diagnostics,
    write_csv,
)
from stage_pair_remediation import separated, xyz_payload

BASE = ROOT / "outputs/b770_geometry_remediation"
PILOT_NAMES = {
    "LSBXQLQATZTAPE-UHFFFAOYSA-N": "BMIM_BF4",
    "IXQYBUDWDLYNMA-UHFFFAOYSA-N": "BMIM_PF6",
    "VRFOKYHDLYBVAL-UHFFFAOYSA-M": "EMIM_EtSO4",
}


def load_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def save_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf8")


def main():
    identities = load_csv(ROOT / "outputs/b761_ionic_representation/identity_audit.csv")
    geometry = {
        row["inchikey"]: row
        for row in load_csv(ROOT / "outputs/b761_ionic_representation/pair_geometry_audit.csv")
    }
    members = {
        row["inchikey"]: row
        for row in json.loads((ROOT / PACKAGE / "manifest.json").read_bytes())["jobs"]
    }
    registry, jobs, reused = [], [], []
    for row in identities:
        if row["fragment_stratum"] != "salt":
            continue
        key = row["inchikey"]
        record = {
            "inchikey": key,
            "name": row["name"],
            "frozen_smiles": row["frozen_smiles"],
            "structural_encoding": row["structural_encoding"],
            "label_identity_status": row["source_label_identity_status"],
            "historical_geometry_status": geometry[key]["status"],
            "cation_family": row["cation_family"],
            "anion_family": row["anion_family"],
            "charge": "",
            "multiplicity": "",
            "initial_bond_outliers": "",
            "original_geometry_sha256": "",
            "normalized_geometry_sha256": "",
        }
        if row["structural_encoding"] == "neutral_fragment_pair":
            record["action"] = "REQUIRES_LIQUID_SPECIATION_EVIDENCE"
            registry.append(record)
            continue
        member = members[key]
        if row["frozen_smiles"] != member["smiles"]:
            raise ValueError(f"SMILES mismatch {key}")
        mol = Chem.AddHs(Chem.MolFromSmiles(member["smiles"]))
        if Chem.MolToInchiKey(Chem.RemoveHs(mol)) != key:
            raise ValueError(f"Identity mismatch {key}")
        cation, anion = charged_fragments(mol)
        source = ROOT / PACKAGE / "jobs" / key
        xyz = (source / "geom.xyz").read_bytes()
        inp = (source / "job.inp").read_bytes()
        normalize_historical_hash(xyz, member["geom_sha256"])
        normalize_historical_hash(inp, member["inp_sha256"])
        initial = read_xyz(xyz.decode())
        if initial.symbols != tuple(a.GetSymbol() for a in mol.GetAtoms()):
            raise ValueError(f"Atom order mismatch {key}")
        spec = inp.decode().replace("\r\n", "\n")
        if "! r2SCAN-3c Opt" not in spec or "xyzfile 0 1 geom.xyz" not in spec:
            raise ValueError(f"Method/charge/multiplicity mismatch {key}")
        _, bad, _ = topology_diagnostics(mol, initial.points, initial.points, (cation, anion))
        record.update(
            charge=Chem.GetFormalCharge(mol),
            multiplicity=1,
            initial_bond_outliers=len(bad),
            original_geometry_sha256=member["geom_sha256"],
            normalized_geometry_sha256=digest(xyz.replace(b"\r\n", b"\n")),
        )
        if bad:
            raise ValueError(f"Internal fragment bonds failed {key}")
        if "IDENTITY_CONFLICT" in row["source_label_identity_status"]:
            record["action"] = "QUARANTINED_LABEL_STRUCTURE_CONFLICT"
        elif key in PILOT_NAMES:
            record["action"] = "REUSE_V76_THREE_STARTS_AWAIT_FREQUENCIES"
            reused.append(key)
        else:
            record["action"] = "STAGE_THREE_GAS_PHASE_STARTS"
            for orientation in range(3):
                tag = f"{key}_{orientation + 1}"
                points = separated(initial.points, cation, anion, orientation)
                payload = xyz_payload(initial.symbols, points, tag)
                rounded = read_xyz(payload.decode())
                distances, changed, ratio = topology_diagnostics(
                    mol, initial.points, rounded.points, (cation, anion)
                )
                contact = float(distances[np.ix_(cation, anion)].min())
                if changed or ratio < 1 or not math.isclose(contact, 2.4, abs_tol=1e-8):
                    raise ValueError(f"Preflight failed {tag}")
                folder = BASE / "optimization_inputs" / tag
                folder.mkdir(parents=True, exist_ok=True)
                # The electronic method, charge and multiplicity match the original inputs.
                staged = spec + "\n%geom\n  MaxIter 300\nend\n"
                (folder / "geom.xyz").write_bytes(payload)
                (folder / "job.inp").write_text(staged, encoding="utf8", newline="\n")
                jobs.append(
                    {
                        "run": tag,
                        "inchikey": key,
                        "orientation": orientation + 1,
                        "geometry_sha256": digest(payload),
                        "input_sha256": digest((folder / "job.inp").read_bytes()),
                        "source_geometry_sha256": member["geom_sha256"],
                        "min_interionic_A": contact,
                        "n_atoms": len(initial.symbols),
                        "status": "STAGED_NOT_SUBMITTED",
                    }
                )
        registry.append(record)
    BASE.mkdir(parents=True, exist_ok=True)
    write_csv(BASE / "ionic_identity_registry.csv", registry, list(registry[0]))
    save_json(
        BASE / "optimization_inputs/manifest.json",
        {"method": "ORCA 6.1.1 r2SCAN-3c Opt", "jobs": jobs},
    )
    # Use the latest accepted native geometry, verified against its acceptance hash.
    accepted = {}
    for batch, raw in [
        ("pair_remediation_acceptance", "4714143"),
        ("pair_remediation_continuation_acceptance", "4728229"),
        ("pair_remediation_remaining_acceptance", "4753492"),
    ]:
        ledger = json.loads(
            (ROOT / "outputs/b761_ionic_representation" / batch / "acceptance.json").read_bytes()
        )
        for row in ledger["runs"]:
            if row["status"] == "ACCEPTED_GEOMETRY_PROXY":
                accepted[row["run"]] = (row, Path(f"E:/workspace/b761-return-{raw}"))
    freq_jobs = []
    for key in reused:
        for orientation in range(3):
            tag = f"{PILOT_NAMES[key]}_{orientation + 1}"
            evidence, raw = accepted[tag]
            native = (raw / tag / "job.xyz").read_bytes()
            if digest(native) != evidence["output_sha256"]["job.xyz"]:
                raise ValueError(f"Native geometry checksum failed {tag}")
            folder = BASE / "frequency_inputs" / tag
            folder.mkdir(parents=True, exist_ok=True)
            payload = native.replace(b"\r\n", b"\n")
            (folder / "geom.xyz").write_bytes(payload)
            spec = (
                "! r2SCAN-3c NumFreq\n\n%pal nprocs 4 end\n%maxcore 2000\n"
                "\n* xyzfile 0 1 geom.xyz\n"
            )
            (folder / "job.inp").write_text(spec, encoding="utf8", newline="\n")
            freq_jobs.append(
                {
                    "run": tag,
                    "inchikey": key,
                    "geometry_sha256": digest(payload),
                    "input_sha256": digest((folder / "job.inp").read_bytes()),
                    "parent_output_sha256": evidence["output_sha256"]["job.out"],
                    "status": "STAGED_NOT_SUBMITTED",
                }
            )
    save_json(
        BASE / "frequency_inputs/manifest.json",
        {"method": "ORCA 6.1.1 r2SCAN-3c NumFreq", "jobs": freq_jobs},
    )
    save_json(
        BASE / "stage_summary.json",
        {
            "salts_audited": len(registry),
            "new_optimization_starts": len(jobs),
            "reused_geometry_starts": 3 * len(reused),
            "frequency_jobs": len(freq_jobs),
            "unresolved_neutral_encodings": 5,
            "label_structure_conflicts": 1,
            "scope": "Gas-phase starts. Frequency and electronic-state acceptance pending.",
        },
    )
    print((BASE / "stage_summary.json").read_text())


if __name__ == "__main__":
    main()
