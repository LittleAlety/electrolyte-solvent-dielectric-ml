"""Reproducible CHARMM Drude methanol NPT smoke test and direct Kirkwood observable."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, elementary_charge, epsilon_0
from scipy.spatial.transform import Rotation

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/b755_polarizable_md"
METHANOL = "MEOH"
XML = "charmm_polar_2023.xml"
T_K = 298.15
P_BAR = 1.01325
N_SIDE = 3
DT_PS = 0.001


def direct_kirkwood(dipoles):
    """Use frame-resolved molecular moments and the explicit i != j term."""
    dipoles = np.asarray(dipoles, dtype=float)
    if dipoles.ndim != 3 or dipoles.shape[2] != 3 or not np.isfinite(dipoles).all():
        raise ValueError("Expected finite [frame, molecule, xyz] dipoles")
    ii, jj = np.triu_indices(dipoles.shape[1], 1)
    cross = 2 * np.einsum("fij,fij->fi", dipoles[:, ii], dipoles[:, jj]).sum(axis=1)
    self_sum = np.einsum("fij,fij->f", dipoles, dipoles)
    if self_sum.mean() <= 0:
        raise ValueError("Undefined dipole normalization")
    return 1 + cross.mean() / self_sum.mean(), cross, self_sum


def molecular_moments(positions, charges, residue_ids, drude_pairs, box_length):
    """Collapse attached Drudes onto parents for the permanent contribution."""
    reference = positions[residue_ids[:, :1]]
    displacement = positions[residue_ids] - reference
    displacement -= box_length * np.rint(displacement / box_length)
    total = np.einsum("mij,mi->mj", displacement, charges[residue_ids])
    drudes, parents = drude_pairs.T
    shift = positions[drudes] - positions[parents]
    shift -= box_length * np.rint(shift / box_length)
    molecule_ids = dict(
        zip(
            residue_ids.ravel(),
            np.repeat(np.arange(len(residue_ids)), residue_ids.shape[1]),
            strict=True,
        )
    )
    induced = np.zeros_like(total)
    np.add.at(induced, [molecule_ids[i] for i in drudes], shift * charges[drudes, None])
    return total, induced


def methanol_topology(seed, ff):
    from openmm import Vec3, unit
    from openmm.app import Modeller, Topology
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("CO"))
    if AllChem.EmbedMolecule(mol, randomSeed=421) or AllChem.MMFFOptimizeMolecule(mol):
        raise RuntimeError("Methanol geometry initialization failed")
    geometry = mol.GetConformer().GetPositions() * 0.1
    geometry -= geometry.mean(axis=0)
    name_order = ["C1", "O1", "H1A", "H1B", "H1C", "HO1"]
    if [a.GetSymbol() for a in mol.GetAtoms()] != ["C", "O", "H", "H", "H", "H"]:
        raise RuntimeError("Unexpected input atom order")
    template = ff._templates[METHANOL]
    by_name = {atom.name: atom for atom in template.atoms}
    rng = np.random.default_rng(seed)
    topology = Topology()
    chain = topology.addChain()
    spacing = 0.45
    size = spacing * N_SIDE
    topology.setPeriodicBoxVectors(tuple(Vec3(*v) for v in np.eye(3) * size))
    positions = []
    for i, center in enumerate(np.ndindex((N_SIDE,) * 3)):
        residue = topology.addResidue(METHANOL, chain, str(i + 1))
        atoms = [topology.addAtom(name, by_name[name].element, residue) for name in name_order]
        for bond in mol.GetBonds():
            topology.addBond(atoms[bond.GetBeginAtomIdx()], atoms[bond.GetEndAtomIdx()])
        positions.extend(
            Rotation.random(random_state=rng).apply(geometry) + (np.asarray(center) + 0.5) * spacing
        )
    modeller = Modeller(topology, unit.Quantity(np.asarray(positions), unit.nanometer))
    modeller.addExtraParticles(ff)
    return modeller


def run(seed, equilibrate, samples, stride):
    import openmm as mm
    from openmm import app, unit

    OUT.mkdir(parents=True, exist_ok=True)
    ff = app.ForceField(XML)
    modeller = methanol_topology(seed, ff)
    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.46 * unit.nanometer,
        rigidWater=False,
        constraints=app.HBonds,
        ewaldErrorTolerance=1e-4,
    )
    barostat = mm.MonteCarloBarostat(P_BAR * unit.bar, T_K * unit.kelvin, 25)
    barostat.setRandomNumberSeed(seed)
    system.addForce(barostat)
    drude = next(f for f in system.getForces() if isinstance(f, mm.DrudeForce))
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    residues = np.asarray([[a.index for a in r.atoms()] for r in modeller.topology.residues()])
    charges = np.asarray(
        [
            nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(system.getNumParticles())
        ]
    )
    pairs = np.asarray([drude.getParticleParameters(i)[:2] for i in range(drude.getNumParticles())])
    if drude.getNumParticles() != 2 * len(residues) or not np.allclose(
        charges[residues].sum(axis=1), 0
    ):
        raise ValueError("Unexpected Drude particle count or charged molecule")
    integrator = mm.DrudeLangevinIntegrator(T_K, 5.0, 1.0, 20.0, DT_PS)
    integrator.setRandomNumberSeed(seed)
    simulation = app.Simulation(modeller.topology, system, integrator)
    simulation.context.setPositions(modeller.positions)
    simulation.context.computeVirtualSites()
    simulation.minimizeEnergy(maxIterations=150)
    simulation.context.setVelocitiesToTemperature(T_K, seed)
    simulation.step(equilibrate)
    frames, induced, energy, volumes = [], [], [], []
    mass = sum(
        system.getParticleMass(i).value_in_unit(unit.dalton)
        for i in range(system.getNumParticles())
    )
    for _ in range(samples):
        simulation.step(stride)
        state = simulation.context.getState(getPositions=True, getEnergy=True)
        volume = state.getPeriodicBoxVolume().value_in_unit(unit.nanometer**3)
        xyz = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        total, response = molecular_moments(xyz, charges, residues, pairs, volume ** (1 / 3))
        frames.append(total)
        induced.append(response)
        energy.append(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        volumes.append(volume)
    frames, induced, volumes, energy = map(np.asarray, (frames, induced, volumes, energy))
    if not np.isfinite(energy).all() or not (volumes > 0).all():
        raise RuntimeError("Non-finite trajectory state")
    gk, cross, self_sum = direct_kirkwood(frames)
    total = frames.sum(axis=1) * elementary_charge * 1e-9

    def epsilon_fluctuation(window):
        return 1 + float(
            np.var(total[window], axis=0).sum()
            / (3 * epsilon_0 * Boltzmann * T_K * volumes[window].mean() * 1e-27)
        )

    blocks = np.array_split(np.arange(samples), 4)
    data = OUT / f"methanol_seed_{seed}.npz"
    np.savez_compressed(
        data,
        dipoles_e_nm=frames,
        induced_e_nm=induced,
        potential_kJ_per_mol=energy,
        volume_nm3=volumes,
        pair_dot_sum=cross,
        self_dot_sum=self_sum,
    )
    parameter_path = Path(app.__file__).parent / "data" / XML
    result = {
        "seed": seed,
        "molecules": len(residues),
        "drude_particles": len(pairs),
        "platform": simulation.context.getPlatform().getName(),
        "engine_version": mm.__version__,
        "temperature_K": T_K,
        "pressure_bar": P_BAR,
        "parameter_sha256": hashlib.sha256(parameter_path.read_bytes()).hexdigest(),
        "density_kg_m3": float(np.mean(mass * 1.66053906660 / volumes)),
        "density_block_kg_m3": [float(np.mean(mass * 1.66053906660 / volumes[b])) for b in blocks],
        "epsilon_fluctuation": epsilon_fluctuation(slice(None)),
        "epsilon_block_fluctuation": [epsilon_fluctuation(b) for b in blocks],
        "gk_direct": gk,
        "gk_block": [float(1 + cross[b].mean() / self_sum[b].mean()) for b in blocks],
        "induced_rms_e_nm": float(np.sqrt(np.square(induced).sum(axis=2).mean())),
        "energy_kJ_per_mol_range": [float(energy.min()), float(energy.max())],
        "equilibration_ps": equilibrate * DT_PS,
        "recording_ps": samples * stride * DT_PS,
        "trace_sha256": hashlib.sha256(data.read_bytes()).hexdigest(),
        "classification": "SMOKE_ONLY",
    }
    (OUT / f"methanol_seed_{seed}.json").write_text(json.dumps(result, indent=2), encoding="utf8")
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--equilibrate", type=int, default=250)
    parser.add_argument("--samples", type=int, default=24)
    parser.add_argument("--stride", type=int, default=20)
    args = parser.parse_args()
    if args.equilibrate < 25 or args.samples < 8 or args.stride < 1:
        parser.error("Invalid sampling schedule")
    run(args.seed, args.equilibrate, args.samples, args.stride)
