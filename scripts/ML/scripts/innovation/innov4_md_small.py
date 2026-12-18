#!/usr/bin/env python
"""INNOVATION-4: small MD preflight for a dipole-matched, dielectric-contrasting pair.

Reuses the B100 MD protocol (OpenFF 2.1.0 + NAGL am1bcc charges, fixed-density NVT,
2 fs timestep, 20 fs sampling) but:
  * uses the EXPERIMENTAL molar volume directly (no gas-phase volume factor), so
    LIQUID_VOLUME_FACTOR = 1.0;
  * varies the initial packing seed and velocities seed for independent repeats;
  * records the dipole time series (m2, M vector) so that autocorrelation time,
    effective sample size and block statistics can be computed;
  * writes to outputs/innovation/innov4/.

This is a PREFLIGHT (200 ps class) - NOT a converged static dielectric constant.

Run with the conda env that has OpenMM CPU: E:/conda_md/python.exe
  E:/conda_md/python.exe scripts/innovation/innov4_md_small.py --config outputs/innovation/innov4/md_systems.csv \
      --out outputs/innovation/innov4/run_YYYY.json --n-molecules 120 --production-ps 200 --equil-ps 30 --seeds 1
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b100"))
from run_b100_md import (  # noqa: E402
    build_forcefield, make_molecule, to_float_e,
    T_K, TIMESTEP_FS, SAMPLE_FS, FRICTION_PER_PS, E_CHARGE, EPS0, KB, AVOGADRO,
    PLATFORM,
)


def pack_lattice(mol, n_mol, vm_m3_mol, seed=20261216):
    """Cubic lattice with random orientations; box edge from EXPERIMENTAL molar volume."""
    v_total = vm_m3_mol * n_mol / AVOGADRO
    edge_nm = (v_total ** (1.0 / 3.0)) * 1e9
    side = max(2, int(math.ceil(n_mol ** (1.0 / 3.0))))
    while side ** 3 < n_mol:
        side += 1
    base = np.array(mol.conformers[0].magnitude, dtype=float) * 0.1
    centroid = base.mean(axis=0)
    rng = random.Random(seed)
    positions = []
    placed = 0
    for ix in range(side):
        for iy in range(side):
            for iz in range(side):
                if placed >= n_mol:
                    break
                centre = np.array([(ix + 0.5) * edge_nm / side,
                                   (iy + 0.5) * edge_nm / side,
                                   (iz + 0.5) * edge_nm / side])
                q = np.array([rng.gauss(0, 1) for _ in range(4)])
                q /= np.linalg.norm(q)
                w, x, y, z = q
                rot = np.array([
                    [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                    [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                    [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
                positions.append((base - centroid) @ rot.T + centre)
                placed += 1
    return np.vstack(positions), edge_nm


def run_one(name, smiles, vm_m3_mol, n_mol, production_ps, equil_ps, seed, T_K_local):
    import openmm
    from openmm import unit
    from openff.toolkit import Topology
    from openff.interchange import Interchange

    t0 = time.time()
    mol = make_molecule(smiles)
    pos, edge_nm = pack_lattice(mol, n_mol, vm_m3_mol, seed=seed)
    top = Topology()
    for _ in range(n_mol):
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
    if charges is None:
        return {"system": name, "status": "NO_NONBONDED_FORCE"}
    conf = np.array(mol.conformers[0].magnitude) * 1e-10
    q_mol = charges[:mol.n_atoms]
    mu_single = float(np.linalg.norm((q_mol[:, None] * (conf - conf.mean(axis=0))).sum(axis=0) * E_CHARGE))

    integrator = openmm.LangevinMiddleIntegrator(
        T_K_local * unit.kelvin, FRICTION_PER_PS / unit.picosecond,
        TIMESTEP_FS * unit.femtoseconds)
    sim = openmm.app.Simulation(inter.to_openmm_topology(), system, integrator,
                                openmm.Platform.getPlatformByName(PLATFORM))
    sim.context.setPositions(pos * unit.nanometer)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(T_K_local * unit.kelvin, seed)
    sim.step(int(equil_ps * 1000 / TIMESTEP_FS))

    st = sim.context.getState(getPositions=True)
    box = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    volume_nm3 = abs(float(np.linalg.det(box)))
    box_len = float(box[0][0])
    n_samples = max(1, int(production_ps * 1000 / SAMPLE_FS))
    n_at = mol.n_atoms
    m2_list, mu_list = [], []
    for _ in range(n_samples):
        sim.step(int(SAMPLE_FS / TIMESTEP_FS))
        xyz = sim.context.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.nanometer)
        total = np.zeros(3)
        for m in range(n_mol):
            sl = slice(m * n_at, (m + 1) * n_at)
            rel = xyz[sl] - xyz[sl].mean(axis=0)
            rel -= np.round(rel / box_len) * box_len
            total += (charges[sl, None] * rel).sum(axis=0)
        vec = total * E_CHARGE * 1e-9
        mu_list.append(vec)
        m2_list.append(float(vec @ vec))
    m2 = np.array(m2_list)
    mu_arr = np.array(mu_list)
    volume_m3 = volume_nm3 * 1e-27

    def eps_from_seg(seg, seg_mu):
        v = float(seg.mean() - float(seg_mu.mean(axis=0) @ seg_mu.mean(axis=0)))
        return 1.0 + v / (3.0 * EPS0 * volume_m3 * KB * T_K_local)

    eps = eps_from_seg(m2, mu_arr)
    var = float(m2.mean() - float(mu_arr.mean(axis=0) @ mu_arr.mean(axis=0)))
    g = var / (n_mol * mu_single ** 2) if mu_single > 0 else None

    n_blocks = 10
    per = len(m2) // n_blocks
    blocks = []
    for b in range(n_blocks):
        lo, hi = b * per, (b + 1) * per
        if hi - lo >= 2:
            blocks.append(eps_from_seg(m2[lo:hi], mu_arr[lo:hi]))
    eps_sd = float(np.std(blocks, ddof=1)) if len(blocks) > 1 else None

    # autocorrelation of the scalar m2(t): initial positive sequence estimate
    x = m2 - m2.mean()
    n = len(x)
    f = np.fft.rfft(x, n=n * 2)
    ac = np.fft.irfft(f * np.conjugate(f))[:n]
    ac = ac / ac[0] if ac[0] > 0 else ac
    # integrated autocorrelation time (truncate at first non-positive / noise)
    tau = 1.0
    for k in range(1, n // 2):
        if ac[k] <= 0:
            break
        tau += 2.0 * float(ac[k])
    neff = float(n / (2.0 * tau)) if tau > 0 else float(n)

    mass = sum(a.mass for a in mol.atoms).magnitude
    density = float((mass * n_mol / AVOGADRO / 1000.0) / volume_m3)
    return {
        "system": name, "status": "OK", "seed": seed,
        "T_K": T_K_local, "density_kg_m3": round(density, 2),
        "epsilon_md": round(eps, 3),
        "epsilon_block_sd": round(eps_sd, 3) if eps_sd is not None else None,
        "kirkwood_g": round(g, 4) if g is not None else None,
        "mu_single_D": round(mu_single / 3.33564e-30, 3),
        "n_molecules": n_mol, "production_ps": production_ps, "equil_ps": equil_ps,
        "n_samples": n_samples, "volume_nm3": round(volume_nm3, 4),
        "tau_int_samples": round(tau, 2), "n_eff": round(neff, 1),
        "wall_seconds": round(time.time() - t0, 1),
        "box_edge_nm": round(edge_nm, 4),
        "m2_series": m2.tolist(),  # saved to json only if requested; may be large
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-molecules", type=int, default=120)
    ap.add_argument("--production-ps", type=float, default=200.0)
    ap.add_argument("--equil-ps", type=float, default=30.0)
    ap.add_argument("--seeds", default="20261216")
    ap.add_argument("--T-K", type=float, default=298.15)
    ap.add_argument("--save-series", action="store_true")
    args = ap.parse_args()

    import pandas as pd
    cfg = pd.read_csv(args.config)
    out = {"run": args.out, "n_molecules": args.n_molecules,
           "production_ps": args.production_ps, "equil_ps": args.equil_ps,
           "T_K": args.T_K, "seeds": [int(s) for s in args.seeds.split(",")],
           "results": []}
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    for _, r in cfg.iterrows():
        for seed in out["seeds"]:
            print("running", r["name"], "seed", seed, flush=True)
            res = run_one(r["name"], r["smiles"], float(r["vm_m3_mol"]),
                          args.n_molecules, args.production_ps, args.equil_ps, seed, args.T_K)
            series = res.pop("m2_series", None)
            if args.save_series and series is not None:
                np.save(str(Path(args.out).with_suffix("")) + f"_{r['name']}_{seed}_m2.npy",
                        np.array(series))
            res["epsilon_experimental"] = float(r.get("epsilon_exp", float("nan"))) if "epsilon_exp" in r else None
            out["results"].append(res)
            print("  done:", {k: v for k, v in res.items() if k not in ("seed",)}, flush=True)
    Path(args.out).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
