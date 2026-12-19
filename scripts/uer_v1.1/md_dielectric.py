#!/usr/bin/env python3
"""U11-D03/D04: dielectric constant and dipole correlation from fixed-charge MD.

Restored historical protocol: openff-2.1.0 + NAGL AM1-BCC charges.
Computes the static dielectric constant from the total-dipole fluctuation:

    eps = 1 + ( <M^2> - <M>^2 ) / (3 eps0 V k_B T)

with M in C*m, V in m^3.  Also reports the dipole auto-correlation time scale
as a coarse indicator of collective reorientation.

IMPORTANT LIMITATION (recorded, not hidden): a short single-trajectory MD run
gives a *noisy and likely unconverged* epsilon.  Block-average uncertainty and
the effective sample count are reported; results are labelled
NOT_CONVERGED unless the block standard error is small and several independent
seeds agree.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

WS = Path(__file__).resolve().parents[4]
OUT = WS / "07_runs" / "07_液相MD" / "u11_dielectric"
OUT.mkdir(parents=True, exist_ok=True)

FORCEFIELD = "openff-2.1.0.offxml"
CHARGE_MODEL = "openff-gnn-am1bcc-1.0.0.pt"

# solvent: (smiles, density g/cm3, molar mass g/mol)
DATA = {
    "acetonitrile": ("CC#N", 0.786, 41.05),
    "dmso": ("CS(C)=O", 1.100, 78.13),
    "dmf": ("CN(C)C=O", 0.944, 73.09),
    "water": ("O", 0.997, 18.015),
    "methanol": ("CO", 0.792, 32.04),
    "ethanol": ("CCO", 0.789, 46.07),
    "acetone": ("CC(=O)C", 0.784, 58.08),
    "dme": ("COCCOC", 0.868, 90.12),
    "thc": ("C1CCOC1", 0.889, 72.11),
}

DEBYE_C_M = 3.33564e-30
EPS0 = 8.8541878128e-12
KB = 1.380649e-23
NA = 6.02214076e23


def build(smiles, n_mol, density_g_cm3, mw, temperature, platform_name):
    import openmm
    import openmm.app as app
    import openmm.unit as u
    from openff.toolkit import Molecule, Topology
    from openff.interchange import Interchange
    from openff.toolkit.typing.engines.smirnoff import ForceField
    from openff.toolkit.typing.engines.smirnoff.parameters import NAGLChargesHandler

    ff = ForceField(FORCEFIELD)
    try:
        ff.deregister_parameter_handler("ToolkitAM1BCC")
    except Exception:
        pass
    ff.register_parameter_handler(NAGLChargesHandler(version="0.3", model_file=CHARGE_MODEL))

    mol = Molecule.from_smiles(smiles, allow_undefined_stereo=True)
    mol.generate_conformers(n_conformers=1)
    mol.assign_partial_charges(partial_charge_method=CHARGE_MODEL)

    # box edge from mass density
    mass = n_mol * mw / NA / 1000.0  # kg
    volume = mass / (density_g_cm3 * 1000.0)  # m^3  (g/cm3 -> kg/m3 = *1000)
    edge_nm = (volume ** (1.0 / 3.0)) * 1e9

    top = Topology.from_molecules([mol] * n_mol)
    top.box_vectors = [edge_nm, edge_nm, edge_nm] * u.nanometer

    # place molecules on a lattice with random orientations
    rng = np.random.default_rng(20261219)
    positions = []
    side = int(math.ceil(n_mol ** (1.0 / 3.0)))
    conf0 = mol.conformers[0].m_as("nanometer")
    conf0 = conf0 - conf0.mean(axis=0)
    spacing = edge_nm / side
    idx = 0
    for i in range(side):
        for j in range(side):
            for k in range(side):
                if idx >= n_mol:
                    break
                c = np.array([i, j, k]) * spacing + spacing / 2
                # random rotation
                q = rng.normal(size=4); q /= np.linalg.norm(q)
                w, x, y, z = q
                R = np.array([
                    [1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                    [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                    [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
                positions.append(conf0 @ R.T + c)
                idx += 1
    pos = np.vstack(positions) * u.nanometer

    inter = Interchange.from_smirnoff(force_field=ff, topology=top)
    inter.box = [edge_nm, edge_nm, edge_nm] * u.nanometer
    system = inter.to_openmm()
    # PME for electrostatics
    cutoff_nm = min(1.0, 0.45 * edge_nm)
    for f in system.getForces():
        if "Nonbonded" in f.__class__.__name__:
            try:
                f.setNonbondedMethod(openmm.NonbondedForce.PME)
                f.setCutoffDistance(cutoff_nm * u.nanometer)
                f.setUseDispersionCorrection(True)
            except Exception:
                pass
    integ = openmm.LangevinMiddleIntegrator(
        temperature * u.kelvin, 1.0 / u.picosecond, 2.0 * u.femtosecond)
    plat = openmm.Platform.getPlatformByName(platform_name)
    sim = app.Simulation(top.to_openmm(), system, integ, plat)
    sim.context.setPositions(pos)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(temperature * u.kelvin)
    return sim, system, edge_nm, mol


def total_dipole(sim, system, charges_e):
    st = sim.context.getState(getPositions=True)
    import openmm.unit as u
    xyz = np.array(st.getPositions(asNumpy=True).value_in_unit(u.nanometer)) * 1e-9  # m
    charges_c = charges_e * 1.602176634e-19
    return (xyz * charges_c[:, None]).sum(axis=0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--solvent", default="acetonitrile")
    ap.add_argument("--n-mol", type=int, default=125)
    ap.add_argument("--temperature", type=float, default=298.15)
    ap.add_argument("--equil-ps", type=float, default=20.0)
    ap.add_argument("--prod-ps", type=float, default=40.0)
    ap.add_argument("--platform", default="CPU")
    ap.add_argument("--seed", type=int, default=20261219)
    args = ap.parse_args()

    smiles, rho, mw = DATA[args.solvent]
    t0 = time.time()
    sim, system, edge_nm, mol = build(smiles, args.n_mol, rho, mw, args.temperature, args.platform)
    build_s = time.time() - t0

    n_equil = int(args.equil_ps * 1000 / 2)
    n_prod = int(args.prod_ps * 1000 / 2)
    t0 = time.time()
    sim.step(n_equil)
    equil_s = time.time() - t0

    charges = np.array(mol.partial_charges.m_as("elementary_charge"))
    charges = np.tile(charges, args.n_mol)

    dipoles = []
    t0 = time.time()
    for _ in range(n_prod):
        sim.step(1)
        if _ % 5 == 0:
            dipoles.append(total_dipole(sim, system, charges))
    prod_s = time.time() - t0
    M = np.array(dipoles)  # (n,3) C*m
    V = (edge_nm * 1e-9) ** 3

    mean_M2 = float(np.mean((M ** 2).sum(axis=1)))
    mean_M = M.mean(axis=0)
    mean_M_vec2 = float((mean_M ** 2).sum())
    var_M2 = mean_M2 - mean_M_vec2
    eps = 1.0 + var_M2 / (3 * EPS0 * V * KB * args.temperature)

    # block standard error
    nblk = 8
    blocks = np.array_split(M, nblk)
    eps_blk = []
    for b in blocks:
        m2 = float(np.mean((b ** 2).sum(axis=1))); mv = b.mean(axis=0); mv2 = float((mv ** 2).sum())
        eps_blk.append(1.0 + (m2 - mv2) / (3 * EPS0 * V * KB * args.temperature))
    eps_se = float(np.std(eps_blk, ddof=1) / math.sqrt(nblk))

    # dipole autocorrelation (magnitude) time
    mag = np.linalg.norm(M, axis=1)
    mag = mag - mag.mean()
    ac = np.correlate(mag, mag, mode="full")[len(mag) - 1:]
    ac = ac / ac[0]
    dt_ps = 5 * 2e-3  # sample every 5 steps of 2 fs
    tau_ps = float(np.sum(ac[:min(len(ac), int(2.0 / dt_ps))]) * dt_ps)

    doc = {
        "schema": "uer.u11_dielectric/1.0",
        "solvent": args.solvent, "smiles": smiles,
        "forcefield": FORCEFIELD, "charge_model": CHARGE_MODEL,
        "n_molecules": args.n_mol, "temperature_K": args.temperature,
        "box_edge_nm": round(edge_nm, 3), "volume_nm3": round(V * 1e27, 2),
        "equil_ps": args.equil_ps, "prod_ps": args.prod_ps,
        "epsilon_from_dipole_fluctuation": round(eps, 3),
        "epsilon_block_se": round(eps_se, 3),
        "n_dipole_samples": int(len(M)),
        "dipole_autocorr_tau_ps": round(tau_ps, 3),
        "timing_s": {"build": round(build_s, 1), "equil": round(equil_s, 1), "prod": round(prod_s, 1)},
        "platform": args.platform, "seed": args.seed,
        "status": "NOT_CONVERGED",
        "note": ("short single-trajectory run; epsilon from dipole fluctuation is "
                  "noisy and likely unconverged. Reported with block SE only; "
                  "multi-seed / longer runs required before any comparison to experiment."),
    }
    (OUT / f"U11_D03_{args.solvent}_seed{args.seed}_eps.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(doc, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
