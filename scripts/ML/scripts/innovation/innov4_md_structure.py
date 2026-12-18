#!/usr/bin/env python
"""INNOVATION-4: RDF / hydrogen-bond / diffusion analysis of a short methanol MD run.

Runs one NVT simulation (120 methanol, experimental density, 30 ps equilibration +
100 ps production, 1 ps position sampling) and computes:
  - O-O and O-H (intermolecular) radial distribution functions g(r);
  - methanol O-H...O hydrogen-bond count per molecule (geometric criterion);
  - molecular-center MSD and a crude diffusion coefficient (short-time linear fit).

Run with the conda env containing OpenMM (E:/conda_md/python.exe).

Outputs: outputs/innovation/innov4/md_methanol_structure.json (+ rdf csv)
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/innovation"))
sys.path.insert(0, str(ROOT / "scripts/b100"))
from innov4_md_small import pack_lattice  # noqa: E402
from run_b100_md import (  # noqa: E402
    build_forcefield, make_molecule, to_float_e,
    T_K, TIMESTEP_FS, FRICTION_PER_PS, E_CHARGE, EPS0, KB, AVOGADRO, PLATFORM,
)

INN4 = ROOT / "outputs/innovation/innov4"
VM_M3 = 4.073429018191988e-05
SMILES = "CO"


def run(seed=20261220, n_molecules=120, equil_ps=30.0, prod_ps=100.0, sample_ps=1.0, Tlocal=298.15):
    import openmm
    from openmm import unit
    from openff.toolkit import Topology
    from openff.interchange import Interchange

    t0 = time.time()
    mol = make_molecule(SMILES)
    pos, edge_nm = pack_lattice(mol, n_molecules, VM_M3, seed=seed)
    top = Topology()
    for _ in range(n_molecules):
        top.add_molecule(mol)
    ff = build_forcefield()
    inter = Interchange.from_smirnoff(force_field=ff, topology=top)
    inter.box = unit.Quantity(np.eye(3) * edge_nm, unit.nanometer)
    system = inter.to_openmm()
    system.setDefaultPeriodicBoxVectors(
        openmm.Vec3(edge_nm, 0, 0) * unit.nanometer,
        openmm.Vec3(0, edge_nm, 0) * unit.nanometer,
        openmm.Vec3(0, 0, edge_nm) * unit.nanometer)
    charges = None
    for f in range(system.getNumForces()):
        force = system.getForce(f)
        if isinstance(force, openmm.NonbondedForce):
            force.setNonbondedMethod(openmm.NonbondedForce.PME)
            cutoff = min(0.9, 0.45 * edge_nm)
            switch = min(0.8, 0.85 * cutoff)
            force.setCutoffDistance(cutoff * unit.nanometer)
            force.setSwitchingDistance(switch * unit.nanometer)
            charges = np.array([to_float_e(force.getParticleParameters(i)[0])
                                for i in range(force.getNumParticles())])
            break
    integrator = openmm.LangevinMiddleIntegrator(
        Tlocal * unit.kelvin, FRICTION_PER_PS / unit.picosecond,
        TIMESTEP_FS * unit.femtoseconds)
    sim = openmm.app.Simulation(inter.to_openmm_topology(), system, integrator,
                                openmm.Platform.getPlatformByName(PLATFORM))
    sim.context.setPositions(pos * unit.nanometer)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(Tlocal * unit.kelvin, seed)
    sim.step(int(equil_ps * 1000 / TIMESTEP_FS))
    n_frames = int(prod_ps / sample_ps)
    steps_per = int(sample_ps * 1000 / TIMESTEP_FS)
    frames = []
    for _ in range(n_frames):
        sim.step(steps_per)
        frames.append(sim.context.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.nanometer))
    frames = np.array(frames)
    box = edge_nm
    n_at = mol.n_atoms
    o_idx = 1
    h_idx = 5
    o_pos = frames[:, o_idx::n_at, :]     # (nframes, N, 3)
    h_pos = frames[:, h_idx::n_at, :]

    def minimum_image(d):
        return d - np.round(d / box) * box

    # ---- O-O RDF ----
    rmax, nbins = 1.2, 120
    edges = np.linspace(0, rmax, nbins + 1)
    hist_oo = np.zeros(nbins)
    V = box ** 3
    for t in range(len(frames)):
        p = o_pos[t]
        d = p[:, None, :] - p[None, :, :]
        d = minimum_image(d)
        r = np.sqrt((d ** 2).sum(-1))
        iu = np.triu_indices(len(p), 1)
        hist_oo += np.histogram(r[iu], bins=edges)[0]
    nframes = len(frames)
    counts = nframes * n_molecules * (n_molecules - 1) / 2
    shell = 4 * np.pi * edges[:-1] ** 2 * (edges[1] - edges[0]) + (4 / 3) * np.pi * (edges[1] - edges[0]) ** 3
    g_oo = hist_oo / (counts * shell / V)

    # ---- O-H (intermolecular) RDF and H-bond count ----
    hist_oh = np.zeros(nbins)
    hb_count = 0
    for t in range(len(frames)):
        po = o_pos[t]; ph = h_pos[t]
        # d[i, j] = O_i(acceptor) - H_j(donor); distance H_j ... O_i
        d = minimum_image(po[:, None, :] - ph[None, :, :])
        r = np.sqrt((d ** 2).sum(-1))
        mask = np.ones_like(r, dtype=bool)
        np.fill_diagonal(mask, False)
        hist_oh += np.histogram(r[mask], bins=edges)[0]
        # O_donor_j ... O_acceptor_i distance
        roo = np.sqrt((minimum_image(po[:, None, :] - po[None, :, :]) ** 2).sum(-1))
        # angle at H: vector H_j -> O_donor_j vs H_j -> O_acceptor_i
        u = po - ph                                  # (N,3) donor j: H_j -> O_j
        u = u / (np.linalg.norm(u, axis=-1, keepdims=True) + 1e-12)
        w = d / (r[..., None] + 1e-12)               # (i,j,3): H_j -> O_i
        cosang = (w * u[None, :, :]).sum(-1)         # (i,j)
        cond = (r < 0.25) & (roo < 0.35) & (cosang < -0.866)  # angle > 150 deg
        np.fill_diagonal(cond, False)
        hb_count += int(cond.sum())
    counts_oh = nframes * n_molecules * (n_molecules - 1)
    g_oh = hist_oh / (counts_oh * shell / V)
    hb_per_mol = hb_count / (nframes * n_molecules)

    # ---- MSD of O positions (unwrap over time) ----
    unwrapped = np.zeros_like(o_pos)
    for t in range(1, nframes):
        step = minimum_image(o_pos[t] - o_pos[t - 1])
        unwrapped[t] = unwrapped[t - 1] + step
    msd = ((unwrapped - unwrapped[0]) ** 2).sum(-1).mean(axis=1)  # nm^2
    # crude D from linear fit over 20-80 ps
    t_ps = np.arange(nframes) * sample_ps
    sel = (t_ps >= 20) & (t_ps <= 80)
    if sel.sum() >= 3:
        slope = np.polyfit(t_ps[sel], msd[sel], 1)[0]  # nm^2/ps
        D = slope / 6.0 * 1e-6  # m^2/s  (1 nm^2/ps = 1e-6 m^2/s)
    else:
        D = None

    res = {
        "system": "methanol", "seed": seed, "n_molecules": n_molecules,
        "equil_ps": equil_ps, "production_ps": prod_ps, "sample_ps": sample_ps,
        "box_edge_nm": round(float(box), 4),
        "rdf_r_nm": [round(float(x), 4) for x in edges[:-1]],
        "rdf_OO": [round(float(x), 3) for x in g_oo],
        "rdf_OH": [round(float(x), 3) for x in g_oh],
        "hbonds_per_molecule": round(float(hb_per_mol), 3),
        "hbond_criterion": "H...O<0.25 nm, O...O<0.35 nm, O-H...O>150 deg",
        "msd_nm2": [round(float(x), 4) for x in msd],
        "D_crude_m2_s": None if D is None else float(D),
        "D_caveat": "short-time (20-80 ps) linear fit of molecular-center MSD; no finite-size "
                    "correction; finite-size/sampled-time not converged",
        "wall_seconds": round(time.time() - t0, 1),
    }
    return res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261220)
    ap.add_argument("--n-molecules", type=int, default=120)
    ap.add_argument("--equil-ps", type=float, default=30.0)
    ap.add_argument("--prod-ps", type=float, default=100.0)
    args = ap.parse_args()
    res = run(args.seed, args.n_molecules, args.equil_ps, args.prod_ps)
    out = INN4 / "md_methanol_structure.json"
    out.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("wrote", out, "hbonds/mol", res["hbonds_per_molecule"], "D", res["D_crude_m2_s"])


if __name__ == "__main__":
    main()
