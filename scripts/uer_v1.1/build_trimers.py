#!/usr/bin/env python3
"""U11-C09 3-body extension: build trimer geometries (AAA,AAB,ABB,BBB).

Per the review: all sub-systems must come from the SAME trimer geometry, so the
trimer xyz is the single source; dimer/monomer energies must be recomputed from
fragments cut out of that trimer geometry (rigid, single-point) to avoid mixing
relaxation energy into the many-body term.

This script only builds starting geometries (RDKit ETKDG + MMFF with
inter-fragment interactions) and writes both the trimer and the fragment xyz
files extracted from the same geometry, plus a manifest that records the
fragment atom index ranges.
"""
from __future__ import annotations
import importlib.util, json, math
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

spec = importlib.util.spec_from_file_location("bd", Path(__file__).with_name("build_solvent_dimers.py"))
bd = importlib.util.module_from_spec(spec); spec.loader.exec_module(bd)

RUN = Path(__file__).resolve().parents[4]/"07_runs/06_分子间相互作用/u11_interaction_energies"
OUT = RUN/"trimers"; OUT.mkdir(parents=True, exist_ok=True)

SYSTEMS = [("formamide","dmf"),("dmso","water"),("ethylene_glycol","formamide"),("ethanol","formamide")]
COMPOS = ["AAA","AAB","ABB","BBB"]


def build_trimer(a: str, b: str, comp: str, n_poses: int = 200):
    seq = {"AAA":[a,a,a],"AAB":[a,a,b],"ABB":[a,b,b],"BBB":[b,b,b]}[comp]
    monos = [bd.monomer_mol_best(n) for n in seq]
    base = monos[0][0]
    for m in monos[1:]:
        base = Chem.CombineMols(base, m[0])
    Chem.GetSymmSSSR(base); Chem.SanitizeMol(base)
    counts = [len(m[1]) for m in monos]
    offsets = np.cumsum([0]+counts)
    n = int(offsets[-1])
    rng = np.random.default_rng(abs(hash(comp + a + b)) % (2**32))
    best = None
    for _ in range(n_poses):
        placed = []
        ok = True
        for k, (mol, syms, xyz) in enumerate(monos):
            R = bd.rotation_matrix(rng.normal(size=3), rng.uniform(0, 2*math.pi))
            d = rng.uniform(3.0, 5.5); dirv = rng.normal(size=3); dirv /= np.linalg.norm(dirv)
            p = xyz @ R.T + dirv * d * (1.0 if k else 0.0)
            placed.append(p)
        coords = np.vstack(placed)
        # min inter-fragment distance
        dmin = 9e9
        for i in range(len(monos)):
            for j in range(i+1, len(monos)):
                A = coords[offsets[i]:offsets[i+1]]; B = coords[offsets[j]:offsets[j+1]]
                dd = np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(-1)).min()
                dmin = min(dmin, dd)
        if dmin < 1.4:
            continue
        mol = Chem.Mol(base)
        conf = Chem.Conformer(n)
        for idx, p in enumerate(coords):
            conf.SetAtomPosition(idx, [float(p[0]), float(p[1]), float(p[2])])
        mol.RemoveAllConformers(); mol.AddConformer(conf, assignId=True)
        try:
            props = AllChem.MMFFGetMoleculeProperties(mol)
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, ignoreInterfragInteractions=False)
            ff.Initialize(); ff.Minimize(maxIts=1200); e = ff.CalcEnergy()
            c = mol.GetConformer(); cx = np.array([list(c.GetAtomPosition(i)) for i in range(n)])
            dm = 9e9
            for i in range(len(monos)):
                for j in range(i+1, len(monos)):
                    A = cx[offsets[i]:offsets[i+1]]; B = cx[offsets[j]:offsets[j+1]]
                    dm = min(dm, float(np.sqrt(((A[:,None,:]-B[None,:,:])**2).sum(-1)).min()))
            if dm < 1.4 or dm > 4.5:
                continue
            if best is None or e < best[0]:
                best = (e, cx, dm)
        except Exception:
            continue
    if best is None:
        raise RuntimeError(f"trimer failed {a}-{b}-{comp}")
    e, cx, dm = best
    syms = [s for m in monos for s in m[1]]
    return syms, cx, {"mmff_energy": float(e), "min_interfrag_A": dm,
                      "fragment_ranges": [[int(offsets[i]), int(offsets[i+1])] for i in range(len(monos))]}


def main() -> int:
    man = {"schema":"uer.u11_trimers/1.0","composition":"AAA,AAB,ABB,BBB per binary system",
           "note":"all fragments extracted from the SAME trimer geometry (rigid cut)",
           "trimers":[]}
    for a, b in SYSTEMS:
        for comp in COMPOS:
            syms, xyz, info = build_trimer(a, b, comp)
            name = f"{a}__{b}__{comp}"
            p = OUT/f"{name}.xyz"; bd.write_xyz(p, syms, xyz)
            # fragments as separate xyz from the same geometry
            frags = []
            for i,(s,e) in enumerate(info["fragment_ranges"]):
                fp = OUT/f"{name}__frag{i}.xyz"
                bd.write_xyz(fp, syms[s:e], xyz[s:e])
                frags.append(str(fp.relative_to(RUN.parents[2])))
            man["trimers"].append({"name":name,"system":f"{a}-{b}","composition":comp,
                                   "n_atoms":len(syms),"xyz":str(p.relative_to(RUN.parents[2])),
                                   "fragments":frags,**info})
            print("built", name, len(syms), "atoms, dmin", round(info["min_interfrag_A"],2))
    (OUT/"TRIMER_MANIFEST.json").write_text(json.dumps(man,indent=2,ensure_ascii=False),encoding="utf-8")
    print("total", len(man["trimers"]))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
