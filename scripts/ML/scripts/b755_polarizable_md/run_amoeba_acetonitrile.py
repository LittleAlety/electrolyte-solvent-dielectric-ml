"""Small NPT preflight for the published AMOEBA09 Tinker acetonitrile types."""

import argparse
import hashlib
import json

import numpy as np
from run_drude_preflight import OUT, P_BAR, T_K, direct_kirkwood
from scipy.constants import Boltzmann, elementary_charge, epsilon_0
from scipy.spatial.transform import Rotation

PARAMETERS = OUT / "amoeba09.prm"
TYPES = (215, 213, 214, 216, 216, 216)
SYMBOLS = ("C", "C", "N", "H", "H", "H")
DT_PS = 0.001


def system_input(seed):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("CC#N"))
    if tuple(a.GetSymbol() for a in mol.GetAtoms()) != SYMBOLS:
        raise ValueError("Acetonitrile Tinker type order mismatch")
    if AllChem.EmbedMolecule(mol, randomSeed=513) or AllChem.MMFFOptimizeMolecule(mol):
        raise ValueError("Acetonitrile geometry initialization failed")
    coords = mol.GetConformer().GetPositions()
    coords -= coords.mean(axis=0)
    spacing = 4.8
    n_side = 3
    n_atoms = len(TYPES)
    lines = [f"{n_side**3 * n_atoms} acetonitrile AMOEBA09, seed {seed}"]
    rng = np.random.default_rng(seed)
    for i, center in enumerate(np.ndindex((n_side,) * 3)):
        positions = (
            Rotation.random(random_state=rng).apply(coords) + (np.asarray(center) + 0.5) * spacing
        )
        for j, (atom, atom_type, xyz) in enumerate(
            zip(mol.GetAtoms(), TYPES, positions, strict=True), 1
        ):
            neighbors = " ".join(str(n.GetIdx() + 1 + i * n_atoms) for n in atom.GetNeighbors())
            position = " ".join(f"{x:.9f}" for x in xyz)
            lines.append(f"{i * n_atoms + j} {atom.GetSymbol()} {position} {atom_type} {neighbors}")
    path = OUT / f"acetonitrile_seed_{seed}.xyz"
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path, n_side * spacing * 0.1


def run(seed, equilibrate=250, samples=24, stride=20):
    import openmm as mm
    from openmm import app, unit

    path, size = system_input(seed)
    box = tuple(mm.Vec3(*v) for v in np.eye(3) * size)
    ff = app.TinkerFiles(str(path), str(PARAMETERS), periodicBoxVectors=box)
    system = ff.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.53 * unit.nanometer,
        vdwCutoff=0.53 * unit.nanometer,
        polarization="mutual",
        mutualInducedTargetEpsilon=1e-6,
    )
    barostat = mm.MonteCarloBarostat(P_BAR * unit.bar, T_K * unit.kelvin, 25)
    barostat.setRandomNumberSeed(seed)
    system.addForce(barostat)
    force = next(f for f in system.getForces() if isinstance(f, mm.AmoebaMultipoleForce))
    molecules = system.getNumParticles() // len(TYPES)
    charges = np.asarray(
        [
            force.getMultipoleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(system.getNumParticles())
        ]
    ).reshape(molecules, len(TYPES))
    if not np.allclose(charges.sum(axis=1), 0, atol=1e-8):
        raise ValueError("Unexpected net charge; molecular partition is invalid")
    integrator = mm.LangevinMiddleIntegrator(T_K, 1.0, DT_PS)
    integrator.setRandomNumberSeed(seed)
    sim = app.Simulation(ff.topology, system, integrator)
    sim.context.setPositions(ff.getPositions())
    sim.minimizeEnergy(maxIterations=100)
    sim.context.setVelocitiesToTemperature(T_K, seed)
    sim.step(equilibrate)
    frames, response, energies, volumes = [], [], [], []
    for _ in range(samples):
        sim.step(stride)
        state = sim.context.getState(getPositions=True, getEnergy=True)
        coords = (
            state.getPositions(asNumpy=True)
            .value_in_unit(unit.nanometer)
            .reshape(molecules, len(TYPES), 3)
        )
        volume = state.getPeriodicBoxVolume().value_in_unit(unit.nanometer**3)
        size = volume ** (1 / 3)
        dr = coords - coords[:, :1]
        dr -= size * np.rint(dr / size)
        permanent = (
            np.asarray(force.getLabFramePermanentDipoles(sim.context))
            .reshape(coords.shape)
            .sum(axis=1)
        )
        induced = np.asarray(force.getInducedDipoles(sim.context)).reshape(coords.shape).sum(axis=1)
        frames.append(np.einsum("mij,mi->mj", dr, charges) + permanent + induced)
        response.append(induced)
        energies.append(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        volumes.append(volume)
    frames, response, energies, volumes = map(np.asarray, (frames, response, energies, volumes))
    gk, cross, self_term = direct_kirkwood(frames)
    mass = sum(
        system.getParticleMass(i).value_in_unit(unit.dalton)
        for i in range(system.getNumParticles())
    )
    total = frames.sum(axis=1) * elementary_charge * 1e-9

    def epsilon(window):
        return 1 + float(
            np.var(total[window], axis=0).sum()
            / (3 * epsilon_0 * Boltzmann * T_K * volumes[window].mean() * 1e-27)
        )

    blocks = np.array_split(np.arange(len(volumes)), 4)
    trace = OUT / f"acetonitrile_seed_{seed}.npz"
    np.savez_compressed(
        trace,
        dipoles_e_nm=frames,
        induced_e_nm=response,
        potential_kJ_per_mol=energies,
        volume_nm3=volumes,
        pair_dot_sum=cross,
        self_dot_sum=self_term,
    )
    result = {
        "seed": seed,
        "molecules": molecules,
        "platform": sim.context.getPlatform().getName(),
        "engine_version": mm.__version__,
        "temperature_K": T_K,
        "pressure_bar": P_BAR,
        "parameter_sha256": hashlib.sha256(PARAMETERS.read_bytes()).hexdigest(),
        "xyz_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "trace_sha256": hashlib.sha256(trace.read_bytes()).hexdigest(),
        "density_kg_m3": float(np.mean(mass * 1.66053906660 / volumes)),
        "density_block_kg_m3": [float(np.mean(mass * 1.66053906660 / volumes[b])) for b in blocks],
        "epsilon_fluctuation": epsilon(slice(None)),
        "epsilon_block_fluctuation": [epsilon(b) for b in blocks],
        "gk_direct": gk,
        "gk_block": [float(1 + cross[b].mean() / self_term[b].mean()) for b in blocks],
        "energy_kJ_per_mol_range": [float(energies.min()), float(energies.max())],
        "induced_rms_e_nm": float(np.sqrt(np.square(response).sum(axis=2).mean())),
        "equilibration_ps": equilibrate * DT_PS,
        "recording_ps": samples * stride * DT_PS,
        "classification": "SMOKE_ONLY",
    }
    (OUT / f"acetonitrile_seed_{seed}.json").write_text(
        json.dumps(result, indent=2), encoding="utf8"
    )
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=int)
    parser.add_argument("--equilibrate", type=int, default=250)
    parser.add_argument("--samples", type=int, default=24)
    parser.add_argument("--stride", type=int, default=20)
    args = parser.parse_args()
    if args.equilibrate < 25 or args.samples < 8 or args.stride < 1:
        parser.error("Invalid sampling schedule")
    run(args.seed, args.equilibrate, args.samples, args.stride)
