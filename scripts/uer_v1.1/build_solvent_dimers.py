#!/usr/bin/env python3
"""U11-C09: Build solvent-solvent dimer starting geometries for ORCA.

Uses RDKit ETKDG conformer generation + MMFF optimization (including
inter-fragment interactions) to propose physically plausible dimer poses.
The resulting xyz files are starting points for xtB / ORCA optimization.

Selection of pairs is driven by frozen design06 mixture data:
the dielectric excess  eps_meas - [phi_a eps_a + (1-phi_a) eps_b]
is used as a purely descriptive non-ideality indicator (no fitting).
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

WS = Path(__file__).resolve().parents[4]
OUT = WS / "07_runs" / "06_分子间相互作用" / "u11_interaction_energies"
OUT.mkdir(parents=True, exist_ok=True)

# name -> SMILES
MONOMERS = {
    "water": "O",
    "dmso": "CS(C)=O",
    "formamide": "NC=O",
    "dmf": "CN(C)C=O",
    "ethanolamine": "NCCO",
    "nitroethane": "CC[N+](=O)[O-]",
    "dme": "COCCOC",
    "ethylene_glycol": "OCCO",
    "ethanol": "CCO",
    "acetonitrile": "CC#N",
}

# directed pair -> non-ideality hint from design06 (mean |dev|); AB only
PAIRS = [
    ("dmso", "water", 6.56, "strong"),
    ("formamide", "dmf", 14.91, "strong"),
    ("ethanolamine", "formamide", 5.87, "medium"),
    ("nitroethane", "dme", 5.01, "medium"),
    ("ethylene_glycol", "formamide", 3.57, "medium"),
    ("ethanol", "formamide", 2.41, "weak"),
    ("water", "dme", 0.65, "weak_control"),
    # electrolyte-relevant, no design06 non-ideality entry available
    ("acetonitrile", "dme", None, "electrolyte_relevant"),
]

SELF_PAIRS = ["water", "dmso", "formamide", "dmf", "dme", "ethanol", "ethylene_glycol"]


def monomer_mol(name: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(MONOMERS[name]))
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 20261219
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=30, params=ps)
    res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    best = min(range(len(cids)), key=lambda i: res[i][1])
    return mol, int(cids[best]), float(res[best][1])


def write_xyz(path: Path, symbols: list[str], coords: np.ndarray) -> None:
    lines = [str(len(symbols)), path.stem]
    for s, (x, y, z) in zip(symbols, coords):
        lines.append(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def monomer_mol_best(name: str) -> tuple[Chem.Mol, list[str], np.ndarray]:
    """Return the best-conformer monomer, its symbols and coordinates (centered)."""
    mol, cid, energy = monomer_mol(name)
    best = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(cid))
    best.RemoveAllConformers()
    best.AddConformer(conf, assignId=True)
    best.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(best)
    syms = [a.GetSymbol() for a in best.GetAtoms()]
    xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(best.GetNumAtoms())])
    xyz -= xyz.mean(axis=0)
    return best, syms, xyz


def monomer_symbols_coords(name: str) -> tuple[list[str], np.ndarray]:
    _, syms, xyz = monomer_mol_best(name)
    return syms, xyz


def rotation_matrix(axis: np.ndarray, theta: float) -> np.ndarray:
    axis = axis / np.linalg.norm(axis)
    a = math.cos(theta / 2.0)
    b, c, d = -axis * math.sin(theta / 2.0)
    return np.array([
        [a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
        [2 * (b * c + a * d), a * a + c * c - b * b - d * d, 2 * (c * d - a * b)],
        [2 * (b * d - a * c), 2 * (c * d + a * b), a * a + d * d - b * b - c * c],
    ])


def build_dimer(name_a: str, name_b: str, n_poses: int = 120):
    """Random pose sampling + MMFF relaxation of disconnected dimer."""
    mol_a, syms_a, xyz_a = monomer_mol_best(name_a)
    mol_b, syms_b, xyz_b = monomer_mol_best(name_b)

    # CombineMols preserves the atom order (all atoms of A followed by all atoms of B),
    # unlike AddHs(MolFromSmiles("A.B")) which can reorder hydrogens.
    base = Chem.CombineMols(mol_a, mol_b)
    Chem.GetSymmSSSR(base)
    Chem.SanitizeMol(base)
    n_a = len(syms_a)
    n_b = len(syms_b)
    n = n_a + n_b
    assert base.GetNumAtoms() == n, (base.GetNumAtoms(), n)

    best = None
    rng = np.random.default_rng(20261219)

    for i in range(n_poses):
        # random rotation of B about its center, random translation:
        # distance from COM_B to COM_A in [3.0, 6.0] A
        R = rotation_matrix(rng.normal(size=3), rng.uniform(0, 2 * math.pi))
        d = rng.uniform(3.0, 6.0)
        direction = rng.normal(size=3)
        direction /= np.linalg.norm(direction)
        xb = xyz_b @ R.T + direction * d
        xa = xyz_a.copy()
        coords = np.vstack([xa, xb])

        # evaluate minimum inter-fragment distance first
        diff = coords[:n_a, None, :] - coords[None, n_a:, :]
        dmin = float(np.sqrt((diff ** 2).sum(-1)).min())
        if dmin < 1.4:
            continue

        mol = Chem.Mol(base)
        conf = Chem.Conformer(n)
        for atom_idx, p in enumerate(coords):
            conf.SetAtomPosition(atom_idx, [float(p[0]), float(p[1]), float(p[2])])
        mol.RemoveAllConformers()
        mol.AddConformer(conf, assignId=True)

        try:
            props = AllChem.MMFFGetMoleculeProperties(mol)
            if props is None:
                continue
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, ignoreInterfragInteractions=False)
            ff.Initialize()
            ff.Minimize(maxIts=1500)
            e = ff.CalcEnergy()
            # after relaxation
            c = mol.GetConformer()
            cxyz = np.array([list(c.GetAtomPosition(k)) for k in range(n)])
            diff2 = cxyz[:n_a, None, :] - cxyz[None, n_a:, :]
            dmin2 = float(np.sqrt((diff2 ** 2).sum(-1)).min())
            if dmin2 < 1.4 or dmin2 > 4.0:
                continue
            if best is None or e < best[0]:
                best = (e, cxyz, dmin2, i)
        except Exception:
            continue

    if best is None:
        raise RuntimeError(f"dimer construction failed for {name_a}-{name_b}")

    e, cxyz, dmin, pose_idx = best
    syms = syms_a + syms_b
    return syms, cxyz, {"mmff_energy_kcal": float(e), "min_interfragment_distance_A": dmin,
                          "pose_index": int(pose_idx)}


def main() -> int:
    manifest = {"schema": "uer.u11_dimer_geometries/1.0",
                "method": "RDKit ETKDGv3 30 confs + MMFF (interfrag on), random dimer poses (120) + MMFF relax",
                "monomers": {}, "dimers": []}

    # monomers
    for name in MONOMERS:
        syms, xyz = monomer_symbols_coords(name)
        xyz -= xyz.mean(axis=0)
        p = OUT / "monomers" / f"{name}.xyz"
        p.parent.mkdir(parents=True, exist_ok=True)
        write_xyz(p, syms, xyz)
        manifest["monomers"][name] = {"smiles": MONOMERS[name], "n_atoms": len(syms),
                                        "xyz": str(p.relative_to(WS))}

    # dimers
    for a, b, hint, tag in PAIRS:
        syms, xyz, info = build_dimer(a, b)
        p = OUT / "dimers" / f"{a}__{b}.xyz"
        p.parent.mkdir(parents=True, exist_ok=True)
        write_xyz(p, syms, xyz)
        manifest["dimers"].append({"a": a, "b": b, "name": f"{a}__{b}", "n_atoms": len(syms),
                                    "hint_mean_abs_dielectric_dev": hint, "tag": tag,
                                    "xyz": str(p.relative_to(WS)), **info})
        print(f"dimer {a}-{b}: n={len(syms)} mmff={info['mmff_energy_kcal']:.1f} dmin={info['min_interfragment_distance_A']:.2f}")

    for a in SELF_PAIRS:
        syms, xyz, info = build_dimer(a, a)
        p = OUT / "dimers" / f"{a}__{a}.xyz"
        write_xyz(p, syms, xyz)
        manifest["dimers"].append({"a": a, "b": a, "name": f"{a}__{a}", "n_atoms": len(syms),
                                    "hint_mean_abs_dielectric_dev": 0.0, "tag": "self",
                                    "xyz": str(p.relative_to(WS)), **info})
        print(f"self {a}: n={len(syms)} mmff={info['mmff_energy_kcal']:.1f} dmin={info['min_interfragment_distance_A']:.2f}")

    out = OUT / "DIMER_GEOMETRY_MANIFEST.json"
    out.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print("written", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
