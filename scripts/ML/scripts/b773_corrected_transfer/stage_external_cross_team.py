"""Stage external cross-team salts from the B773 readiness audit."""

import json
import sys
from collections import defaultdict

import numpy as np
from prepare_transfer import BASE, OUT, REPO_ROOT, load_csv
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

sys.path.insert(0, str(REPO_ROOT / "scripts/b761_ionic_representation"))
from audit_pair_geometries import charged_fragments, digest, read_xyz, topology_diagnostics
from stage_pair_remediation import separated, xyz_payload

TEMPLATE = (
    BASE
    / "b770_geometry_remediation/preflight_nonimidazolium/jobs/ALYCOCULEAWWJO-UHFFFAOYSA-N_1/job.inp"
)
DEST = OUT / "external_optimization_inputs"
SEED = 773


def main():
    sources = defaultdict(list)
    for row in load_csv(OUT / "external_candidate_measurements.csv"):
        sources[row["salt_id"]].append(row)
    spec = TEMPLATE.read_bytes().replace(b"\r\n", b"\n")
    jobs = []
    for key, rows in sorted(sources.items()):
        if len({row["team_id"] for row in rows}) < 2:
            continue
        row = rows[0]
        smiles = row["cation_smiles"] + "." + row["anion_smiles"]
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if Chem.MolToInchiKey(Chem.RemoveHs(mol)) != key or any(
            atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()
        ):
            raise ValueError(f"Unexpected identity or open-shell system: {key}")
        groups = charged_fragments(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = SEED
        params.embedFragmentsSeparately = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError(f"Embedding failed for {key}")
        initial = mol.GetConformer().GetPositions()
        symbols = tuple(atom.GetSymbol() for atom in mol.GetAtoms())
        for orientation in range(3):
            run = f"{key}_{orientation + 1}"
            points = separated(initial, *groups, orientation)
            payload = xyz_payload(symbols, points, run)
            geometry = read_xyz(payload.decode())
            distances, broken, ratio = topology_diagnostics(mol, initial, geometry.points, groups)
            contact = float(distances[np.ix_(*groups)].min())
            if broken or ratio < 1 or not np.isclose(contact, 2.4, atol=1e-8, rtol=0):
                raise ValueError(f"Starting geometry rejected: {run}")
            directory = DEST / run
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "geom.xyz").write_bytes(payload)
            (directory / "job.inp").write_bytes(spec)
            jobs.append(
                {
                    "run": run,
                    "inchikey": key,
                    "smiles": smiles,
                    "orientation": orientation + 1,
                    "charge": 0,
                    "multiplicity": 1,
                    "n_atoms": len(symbols),
                    "geometry_sha256": digest(payload),
                    "input_sha256": digest(spec),
                    "min_interionic_A": contact,
                    "min_interionic_radius_ratio": ratio,
                    "source_measurement_ids": sorted(r["measurement_id"] for r in rows),
                    "source_teams": sorted({r["team_id"] for r in rows}),
                }
            )
    result = {
        "status": "STAGED_NOT_SUBMITTED",
        "scope": "EXTERNAL_PATH_B",
        "method": "ORCA 6.1.1 r2SCAN-3c Opt, Polar 1",
        "rdkit": rdBase.rdkitVersion,
        "embedding": "ETKDGv3 separate fragments",
        "seed": SEED,
        "jobs": jobs,
    }
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / "manifest.json").write_bytes((json.dumps(result, indent=2) + "\n").encode())
    print(f"{len(jobs)} starts staged")


if __name__ == "__main__":
    main()
