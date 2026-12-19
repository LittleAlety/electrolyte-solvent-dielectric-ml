#!/usr/bin/env python3
"""U11-D04 extension: split the dielectric fluctuation into self and cross terms.

Total box dipole M = sum_i mu_i. Then
    <M^2> = sum_i <mu_i^2>            (self)
          + sum_{i!=j} <mu_i . mu_j>  (cross)
The Kirkwood g-factor is  g_K = <M^2> / (N <mu^2>), so
    g_K = (self + cross) / self.

A large g_K means strong orientational correlation (collective response).
This is computed from ONE trajectory of the fixed-charge model; it is a
structural/dynamical quantity and is much better converged than the absolute
epsilon.
"""
from __future__ import annotations
import argparse, json, math, time
from pathlib import Path
import numpy as np

WS = Path(__file__).resolve().parents[4]
OUT = WS/"07_runs/07_液相MD/u11_dipole"
OUT.mkdir(parents=True, exist_ok=True)
FORCEFIELD="openff-2.1.0.offxml"; CHARGE_MODEL="openff-gnn-am1bcc-1.0.0.pt"
DATA={"acetonitrile":("CC#N",0.786,41.05),"dmso":("CS(C)=O",1.100,78.13),
      "dmf":("CN(C)C=O",0.944,73.09),"methanol":("CO",0.792,32.04)}
E=1.602176634e-19; EPS0=8.8541878128e-12; KB=1.380649e-23; NA=6.02214076e23


def build(smiles,n_mol,rho,mw,T,platform):
    import openmm, openmm.app as app, openmm.unit as u
    from openff.toolkit import Molecule, Topology
    from openff.interchange import Interchange
    from openff.toolkit.typing.engines.smirnoff import ForceField
    from openff.toolkit.typing.engines.smirnoff.parameters import NAGLChargesHandler
    ff=ForceField(FORCEFIELD)
    try: ff.deregister_parameter_handler("ToolkitAM1BCC")
    except Exception: pass
    ff.register_parameter_handler(NAGLChargesHandler(version="0.3",model_file=CHARGE_MODEL))
    mol=Molecule.from_smiles(smiles,allow_undefined_stereo=True)
    mol.generate_conformers(n_conformers=1)
    mol.assign_partial_charges(partial_charge_method=CHARGE_MODEL)
    mass=n_mol*mw/NA/1000.0; V=mass/(rho*1000.0); edge=(V**(1/3))*1e9
    top=Topology.from_molecules([mol]*n_mol)
    top.box_vectors=[edge,edge,edge]*u.nanometer
    rng=np.random.default_rng(20261219)
    c0=mol.conformers[0].m_as("nanometer"); c0=c0-c0.mean(axis=0)
    side=int(math.ceil(n_mol**(1/3))); sp=edge/side; pos=[]
    for i in range(side):
        for j in range(side):
            for k in range(side):
                if len(pos)>=n_mol: break
                q=rng.normal(size=4); q/=np.linalg.norm(q); w,x,y,z=q
                R=np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],
                            [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
                            [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])
                pos.append(c0@R.T+np.array([i,j,k])*sp+sp/2)
    pos=np.vstack(pos)*u.nanometer
    inter=Interchange.from_smirnoff(force_field=ff,topology=top)
    inter.box=[edge,edge,edge]*u.nanometer
    system=inter.to_openmm()
    cut=min(1.0,0.45*edge)
    for f in system.getForces():
        if "Nonbonded" in f.__class__.__name__:
            try:
                f.setNonbondedMethod(openmm.NonbondedForce.PME)
                f.setCutoffDistance(cut*u.nanometer); f.setUseDispersionCorrection(True)
            except Exception: pass
    integ=openmm.LangevinMiddleIntegrator(T*u.kelvin,1.0/u.picosecond,2.0*u.femtosecond)
    sim=app.Simulation(top.to_openmm(),system,integ,openmm.Platform.getPlatformByName(platform))
    sim.context.setPositions(pos); sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(T*u.kelvin)
    return sim,mol,edge


def per_mol_dipoles(sim,n_atoms_per_mol,n_mol,q):
    import openmm.unit as u
    st=sim.context.getState(getPositions=True)
    xyz=np.array(st.getPositions(asNumpy=True).value_in_unit(u.nanometer))*1e-9
    qc=q*E
    xyz=xyz.reshape(n_mol,n_atoms_per_mol,3); qc=qc.reshape(n_mol,n_atoms_per_mol)
    return (xyz*qc[:,:,None]).sum(axis=1)   # (n_mol,3) C*m


def main() -> int:
    ap=argparse.ArgumentParser()
    ap.add_argument("--solvent",default="acetonitrile")
    ap.add_argument("--n-mol",type=int,default=216)
    ap.add_argument("--temperature",type=float,default=298.15)
    ap.add_argument("--equil-ps",type=float,default=50.0)
    ap.add_argument("--prod-ps",type=float,default=300.0)
    ap.add_argument("--platform",default="CPU")
    a=ap.parse_args()
    smi,rho,mw=DATA[a.solvent]
    t0=time.time(); sim,mol,edge=build(smi,a.n_mol,rho,mw,a.temperature,a.platform)
    nap=mol.n_atoms; q=np.array(mol.partial_charges.m_as("elementary_charge"))
    q=np.tile(q,a.n_mol)
    sim.step(int(a.equil_ps*500)); te=time.time()-t0
    samples=[]; n_prod=int(a.prod_ps*500)
    t1=time.time()
    for s in range(n_prod):
        sim.step(1)
        if s%10==0:
            samples.append(per_mol_dipoles(sim,nap,a.n_mol,q))
    tp=time.time()-t1
    D=np.array(samples)                      # (S, N, 3)
    S,N,_=D.shape
    self_term=float((D**2).sum(axis=2).mean(axis=0).sum())   # sum_i <mu_i^2>
    Mtot=D.sum(axis=1)                                   # (S,3)
    total=float((Mtot**2).sum(axis=1).mean())            # <M^2>
    cross=total-self_term
    mu2=self_term/N
    gK=total/self_term
    # block error on gK
    nb=8; blocks=np.array_split(D,nb); gk=[]
    for b in blocks:
        st_=float((b**2).sum(axis=2).mean(axis=0).sum()); mt=b.sum(axis=1)
        gk.append(float((mt**2).sum(axis=1).mean())/st_)
    gk_se=float(np.std(gk,ddof=1)/math.sqrt(nb))
    V=(edge*1e-9)**3
    eps=1+ (total-float((Mtot.mean(axis=0)**2).sum()))/(3*EPS0*V*KB*a.temperature)
    doc={"schema":"uer.u11_dipole_decomposition/1.0","solvent":a.solvent,
      "forcefield":FORCEFIELD,"charge_model":CHARGE_MODEL,"n_molecules":a.n_mol,
      "temperature_K":a.temperature,"equil_ps":a.equil_ps,"prod_ps":a.prod_ps,
      "n_samples":int(S),"box_edge_nm":round(edge,3),
      "self_term_sum_mu2":self_term,"cross_term":cross,"total_M2":total,
      "cross_over_total":cross/total,
      "mean_mu2_per_molecule":mu2,"kirkwood_g":round(gK,3),"kirkwood_g_block_se":round(gk_se,3),
      "epsilon_same_run":round(eps,3),
      "timing_s":{"equil":round(te,1),"prod":round(tp,1)},
      "note":("self/cross split of the dipole fluctuation and Kirkwood g are "
               "structural quantities; g>1 means net parallel orientational "
               "correlation. Not a proof of any mechanism.")}
    (OUT/f"U11_D04_{a.solvent}_dipole_decomp.json").write_text(json.dumps(doc,indent=2,ensure_ascii=False),encoding="utf-8")
    print(json.dumps(doc,indent=2,ensure_ascii=False))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
