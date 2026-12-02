"""Stage separated, topology-preserving starts for three replicated salts. No submission."""

import csv
import json
import math

import numpy as np
from audit_pair_geometries import (
    LEDGER,
    PACKAGE,
    ROOT,
    charged_fragments,
    digest,
    normalize_historical_hash,
    read_xyz,
    topology_diagnostics,
)
from rdkit import Chem
from scipy.spatial.transform import Rotation

TARGETS = {
    "LSBXQLQATZTAPE-UHFFFAOYSA-N": "BMIM_BF4",
    "IXQYBUDWDLYNMA-UHFFFAOYSA-N": "BMIM_PF6",
    "VRFOKYHDLYBVAL-UHFFFAOYSA-M": "EMIM_EtSO4",
}
OUT = ROOT / "outputs/b761_ionic_representation/pair_remediation_inputs"
CONTACT_A = 2.4


def separated(points, cation, anion, orientation):
    """Orient the original intact fragments independently and translate without distortion."""
    new = points.copy()
    for offset, indices in enumerate((cation, anion)):
        centered = points[indices] - points[indices].mean(axis=0)
        new[indices] = Rotation.random(random_state=7610 + 2 * orientation + offset).apply(centered)
    positive, negative = new[cation], new[anion]
    dx = negative[None, :, 0] - positive[:, None, 0]
    transverse_squared = ((negative[None, :, 1:] - positive[:, None, 1:]) ** 2).sum(axis=2)
    can_contact = transverse_squared <= CONTACT_A**2
    if not can_contact.any():
        raise ValueError("Could not establish a contact along the approach axis")
    # After this displacement all eligible pairs are on the outer side of their contact spheres.
    displacement = float(
        np.max(np.sqrt(CONTACT_A**2 - transverse_squared[can_contact]) - dx[can_contact])
    )
    new[anion, 0] += displacement
    return new


def xyz_payload(symbols, points, label):
    rows = [
        f"{symbol:2} {x: .10f} {y: .10f} {z: .10f}"
        for symbol, (x, y, z) in zip(symbols, points, strict=True)
    ]
    return ("\n".join([str(len(rows)), label, *rows]) + "\n").encode()


def main():
    manifest = {
        row["inchikey"]: row
        for row in json.loads((ROOT / PACKAGE / "manifest.json").read_text())["jobs"]
    }
    with (ROOT / LEDGER).open(encoding="utf8", newline="") as stream:
        frozen = {row["inchikey"]: row for row in csv.DictReader(stream)}
    records = []
    for key, label in TARGETS.items():
        member = manifest[key]
        if (
            member["smiles"] != frozen[key]["smiles"]
            or frozen[key]["structural_encoding"] != "explicit_ions"
        ):
            raise ValueError(f"Unexpected frozen graph: {key}")
        mol = Chem.AddHs(Chem.MolFromSmiles(member["smiles"]))
        cation, anion = charged_fragments(mol)
        source = ROOT / PACKAGE / "jobs" / key
        raw_xyz = (source / "geom.xyz").read_bytes()
        raw_inp = (source / "job.inp").read_bytes()
        normalize_historical_hash(raw_xyz, member["geom_sha256"])
        normalize_historical_hash(raw_inp, member["inp_sha256"])
        initial = read_xyz(raw_xyz.decode())
        if initial.symbols != tuple(a.GetSymbol() for a in mol.GetAtoms()):
            raise ValueError(f"Frozen atom order mismatch: {key}")
        if (
            "r2SCAN-3c Opt" not in raw_inp.decode()
            or "xyzfile 0 1 geom.xyz" not in raw_inp.decode()
        ):
            raise ValueError(f"Original ORCA specification mismatch: {key}")
        for orientation in range(3):
            new = separated(initial.points, cation, anion, orientation)
            tag = f"{label}_{orientation + 1}"
            payload = xyz_payload(initial.symbols, new, tag)
            rounded = read_xyz(payload.decode())
            distances, outliers, ratio = topology_diagnostics(
                mol, initial.points, rounded.points, (cation, anion)
            )
            min_contact = float(distances[np.ix_(cation, anion)].min())
            if outliers or ratio < 1 or not math.isclose(min_contact, CONTACT_A, abs_tol=1e-8):
                raise ValueError(f"Preflight failed: {tag}")
            folder = OUT / tag
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "geom.xyz").write_bytes(payload)
            # Transcode to portable LF while preserving every input directive.
            portable = raw_inp.replace(b"\r\n", b"\n")
            (folder / "job.inp").write_bytes(portable)
            records.append(
                {
                    "run": tag,
                    "inchikey": key,
                    "orientation": orientation + 1,
                    "n_atoms": len(new),
                    "source_geometry_sha256": member["geom_sha256"],
                    "geometry_sha256": digest(payload),
                    "input_sha256": digest(portable),
                    "min_interionic_A": min_contact,
                    "covalent_bond_outliers": len(outliers),
                    "min_covalent_radius_ratio": ratio,
                    "status": "STAGED_NOT_SUBMITTED",
                }
            )
    (OUT / "manifest.json").write_text(
        json.dumps(
            {
                "jobs": records,
                "method": "ORCA 6.1.1 r2SCAN-3c Opt",
                "scope": "Three deterministic geometry starts per same-salt source overlap; no jobs submitted",
            },
            indent=2,
        )
        + "\n",
        encoding="utf8",
    )
    print(f"{len(records)} preflighted inputs")


if __name__ == "__main__":
    main()
