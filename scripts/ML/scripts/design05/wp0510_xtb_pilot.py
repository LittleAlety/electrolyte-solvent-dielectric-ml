#!/usr/bin/env python
"""DESIGN-05 WP0510: small xTB dimer pilot (6 systems x AA/AB/BB x 2 orientations).

Generates geometries locally (RDKit ETKDG conformers, MMFF94), writes xTB single-point
inputs and a batch script for WHU-HPC.  Run with --prepare only if no HPC submission is
desired; this script does not itself contact the network.  Results are collected by
`wp0510_collect.py`.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05/wp0510"
OUT.mkdir(parents=True, exist_ok=True)
HG = ROOT / "data/design04/repoA_handoff"
SEED = 20261217

SYSTEMS = [
    ("nitromethane", "2-butoxyethan-1-ol", "LYGJENNIWJXYER-UHFFFAOYSA-N", "POAOYUHQDCAZBD-UHFFFAOYSA-N", "protic_strong"),
    ("methanol", "toluene", "OKKJLVBELUTLKV-UHFFFAOYSA-N", "YXFVVABEGXRONW-UHFFFAOYSA-N", "protic_external"),
    ("ethanol", "toluene", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "YXFVVABEGXRONW-UHFFFAOYSA-N", "protic_external"),
    ("propan-1-ol", "toluene", "BDERNNFJNOPAEC-UHFFFAOYSA-N", "YXFVVABEGXRONW-UHFFFAOYSA-N", "protic_external"),
    ("exo-THDCPD", "octane", "LPSXSORODABQKT-FIRGSJFUSA-N", "TVMXDCGIABBOFY-UHFFFAOYSA-N", "aprotic"),
    ("2,4-dimethylhexane", "exo-THDCPD", "HDGQICNBXPAKLR-UHFFFAOYSA-N", "LPSXSORODABQKT-FIRGSJFUSA-N", "aprotic"),
]


def smiles_map():
    smi = {}
    u = pd.read_csv(HG / "cross_repo_identity_union.csv")
    for ik, s in zip(u.inchikey, u.canonical_smiles):
        if isinstance(s, str):
            smi.setdefault(ik, s)
    for path, cols in [(ROOT / "outputs/design01/independent_mixture_testset.csv", ("ik1", "smiles1", "ik2", "smiles2")),
                       (ROOT / "outputs/design04/common/dev_mixture.csv", ("ik_a", "smiles_a", "ik_b", "smiles_b"))]:
        if not path.exists():
            continue
        d = pd.read_csv(path)
        if not all(c in d.columns for c in cols):
            continue
        a, sa, b, sb = cols
        for x, s in zip(d[a], d[sa]):
            if isinstance(s, str):
                smi.setdefault(x, s)
        for x, s in zip(d[b], d[sb]):
            if isinstance(s, str):
                smi.setdefault(x, s)
    return smi


def embed_conf(smi, seed=SEED):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        raise ValueError("bad smiles")
    m = Chem.AddHs(m)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=5, params=ps))
    if not cids:
        ps.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(m, numConfs=2, params=ps))
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=300)
        best = min(range(len(cids)), key=lambda i: res[i][1] if res[i][0] == 0 else 1e9)
    except Exception:
        best = 0
    conf = m.GetConformer(cids[best])
    pos = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                    for i in range(m.GetNumAtoms())], float)
    pos -= pos.mean(axis=0)
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    return syms, pos, m


def write_xyz(path, syms, pos, comment=""):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"{len(syms)}\n{comment}\n")
        for s, p in zip(syms, pos):
            fh.write(f"{s:2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")


def random_rotation(rng):
    q = rng.normal(size=4); q = q / np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def main():
    smi = smiles_map()
    rng = np.random.default_rng(SEED)
    jobs = OUT / "xtb_jobs"; jobs.mkdir(parents=True, exist_ok=True)
    manifest = []
    for si, (n1, n2, ik1, ik2, cls) in enumerate(SYSTEMS, start=1):
        s1 = smi.get(ik1); s2 = smi.get(ik2)
        if not s1 or not s2:
            print("missing smiles", n1, s1, n2, s2)
            continue
        try:
            sym1, pos1, m1 = embed_conf(s1, SEED + si)
            sym2, pos2, m2 = embed_conf(s2, SEED + si + 100)
        except Exception as e:
            print("embed fail", n1, n2, e)
            continue
        d = OUT / f"sys{si:02d}_{ik1[:6]}_{ik2[:6]}"
        d.mkdir(parents=True, exist_ok=True)
        # monomers
        write_xyz(d / "monomer_a.xyz", sym1, pos1, f"{n1} monomer")
        write_xyz(d / "monomer_b.xyz", sym2, pos2, f"{n2} monomer")
        # dimer orientations: offset along x by contact distance estimated from molecular radii
        r1 = (3 * Descriptors.MolWt(m1) * 1.6605 / (4 * np.pi * 0.8)) ** (1 / 3)  # spherical radius proxy (A)
        r2 = (3 * Descriptors.MolWt(m2) * 1.6605 / (4 * np.pi * 0.8)) ** (1 / 3)
        partners = [("a", sym1, pos1, n1), ("b", sym2, pos2, n2)]
        for name, sa, pa, wa in partners:
            for name2, sb, pb, wb in partners:
                for ori in range(2):
                    R = random_rotation(rng)
                    shift = np.array([r1 + r2 - 0.2 + 0.4 * ori, 0.0, 0.0])
                    pb2 = (pb @ R.T) + shift
                    # push apart only if any interatomic distance is below 1.4 A (vdW contact search)
                    for _ in range(20):
                        dd = np.linalg.norm(pa[:, None, :] - pb2[None, :, :], axis=2).min()
                        if dd >= 1.4:
                            break
                        shift += np.array([0.5, 0, 0]); pb2 = (pb @ R.T) + shift
                    syms = [("H" if False else s) for s in sa + sb]
                    pos = np.vstack([pa, pb2])
                    xyz = f"{name}{name2}_ori{ori}.xyz"
                    write_xyz(d / xyz, syms, pos, f"{wa} + {wb} orientation {ori}")
                    manifest.append({"system": f"sys{si:02d}", "pair": f"{n1}|{n2}",
                                     "ik1": ik1, "ik2": ik2, "pair_class": cls,
                                     "dimer": f"{name}{name2}", "orientation": ori,
                                     "xyz": f"{smi_placeholder}" if False else str((d / xyz).relative_to(OUT))})
        for f in ["monomer_a.xyz", "monomer_b.xyz"]:
            manifest.append({"system": f"sys{si:02d}", "pair": f"{n1}|{n2}", "ik1": ik1, "ik2": ik2,
                             "pair_class": cls, "dimer": "monomer_" + f.split("_")[1].split(".")[0],
                             "orientation": -1, "xyz": str((d / f).relative_to(OUT))})
    man = pd.DataFrame(manifest)
    man.to_csv(OUT / "xtb_job_manifest.csv", index=False)
    # job script: single-point GFN2-xTB for every xyz
    job = OUT / "run_xtb_pilot.sh"
    job.write_text(
        "#!/bin/bash\n"
        "#SBATCH --job-name=d05xtb\n"
        "#SBATCH -p hpxg\n"
        "#SBATCH -N 1\n"
        "#SBATCH -n 1\n"
        "#SBATCH --time=00:40:00\n"
        "set -e\n"
        "source ~/project/soft/xtb/env.sh\n"
        "cd \"$SLURM_SUBMIT_DIR\"\n"
        "out=xtb_results.csv\n"
        "echo 'xyz,energy_hartree,status' > $out\n"
        "for f in $(find sys* -name '*.xyz' | sort); do\n"
        "  d=$(dirname $f); b=$(basename $f .xyz); work=${d}/${b}_calc; mkdir -p $work\n"
        "  cp $f $work/coord.xyz\n"
        "  (cd $work && xtb coord.xyz --gfn 2 --chrg 0 --uhf 0 > xtb.out 2>&1)\n"
        "  e=$(grep 'TOTAL ENERGY' $work/xtb.out | tail -1 | awk '{print $4}')\n"
        "  echo \"$f,$e,ok\" >> $out\n"
        "done\n", encoding="utf-8")
    (OUT / "README.md").write_text(
        "# WP0510 xTB dimer pilot\n\n"
        "6 systems (3 protic external/internal, 2 aprotic, 1 strong protic) x AA/AB/BB x 2 orientations; "
        "geometry: RDKit ETKDGv3 5 conformers + MMFF94, random rigid rotations, minimum contact >=1.4 A; "
        "xTB GFN2 single points on HPC (single-point interaction energy, not liquid-average structure).\n"
        "See xtb_job_manifest.csv and run_xtb_pilot.sh. Results collected by wp0510_collect.py.\n",
        encoding="utf-8")
    print("systems", man.system.nunique(), "xyz jobs", len(man))


if __name__ == "__main__":
    main()
