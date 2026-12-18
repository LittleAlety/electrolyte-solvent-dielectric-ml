#!/usr/bin/env python3
"""WPB5-P2/P3 package builder: four-state extension molecules.

For each molecule it builds the four accepted states
(``M``, ``M_plus``, ``LiM_plus``, ``LiM_2plus``), each as xTB GFN2 --opt ->
DFT Opt at TZVPD -> AnFreq (frequency-only) at TZVPD, matching the accepted
P0/P1 chain and the main set's protocol.

Geometry start: RDKit ETKDGv3 (seed 0xC0FFEE) + MMFF, the historical chain used
for every geometry in this repository.  Li placement reproduces the main set's
recorded rule (donor + 1.9 A along normalize(donor - mean(neighbours)), validated
against the DMC carbonyl vector, cos = 1.0000).  Donor priority mirrors the
choices recorded in PILOT_DONOR_PLACEMENT: S=O oxygen, then carbonyl oxygen, then
ether oxygen, then nitrile nitrogen.

Usage:  build_p2_p3_package.py --batch P2 --molecules FEC VC EA TEGDME
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[2]))
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[4] / "src"))

REPO = _Reorg__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
EXT_POOL = REPO / "data" / "metadata" / "physics_completion_extension_pool.csv"

#: accepted slot -> (charge, multiplicity)
STATES = {"M": (0, 1), "M_plus": (1, 2), "LiM_plus": (1, 1), "LiM_2plus": (2, 2)}
LI_STATES = ("LiM_plus", "LiM_2plus")
SEED = 0xC0FFEE
GFN = 2
PLACEMENT_ANGSTROM = 1.9

ORCA_OPT = """! wB97X-D4 def2-TZVPD Opt SMD(acetonitrile) TightSCF SlowConv
%maxcore 2000
%pal nprocs 4 end
%scf MaxIter 300 end
* xyzfile {charge} {multiplicity} job.xyz
"""

ORCA_FREQ = """! wB97X-D4 def2-TZVPD AnFreq SMD(acetonitrile) TightSCF SlowConv
%maxcore 2000
%pal nprocs 4 end
%scf MaxIter 300 end
* xyzfile {charge} {multiplicity} job.xyz
"""

SBATCH = r"""#!/bin/bash
#SBATCH --job-name=wpb5-__BATCH__-4state
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --time=12:00:00
#SBATCH --array=0-__LAST__
#SBATCH --output=wpb5-__BATCH__-%A_%a.out
set -euo pipefail
module load openmpi/5.0
source "$HOME/project/soft/orca/env.sh"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
test "${SLURM_NTASKS}" = 4
cd "${SLURM_SUBMIT_DIR}"
task=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" tasks.txt)
test -n "$task"
cd "$task"
sha256sum -c inputs.sha256

orca_run () {          # $1 = run dir, $2 = input template, $3 = geometry
  mkdir -p "$1"
  cp "$2" "$1/job.inp"
  cp "$3" "$1/job.xyz"
  cd "$1"
  mkdir -p mpi_tmp
  export TMPDIR="$PWD/mpi_tmp"
  export PRTE_MCA_prte_tmpdir_base="$TMPDIR"
  export PMIX_MCA_pmix_tmpdir_base="$TMPDIR"
  date -u +%FT%TZ > started.utc
  "$ORCA_DIR/orca" job.inp > job.log 2> job.stderr
  date -u +%FT%TZ > finished.utc
  grep -q "ORCA TERMINATED NORMALLY" job.log || { echo "ORCA DID NOT TERMINATE NORMALLY" >&2; exit 1; }
  cd ..
}

orca_run pass1 job_opt.inp geom.xyz
grep -q "THE OPTIMIZATION HAS CONVERGED" pass1/job.log || { echo "OPT DID NOT CONVERGE" >&2; exit 1; }
python3 pass1_take_opt.py pass1/job_trj.xyz pass2_geom.xyz
orca_run pass2 job_freq.inp pass2_geom.xyz
"""

TAKE_OPT = '''#!/usr/bin/env python3
"""Take the last frame of an ORCA optimisation trajectory."""
import sys
from pathlib import Path


def frames(text):
    lines = text.splitlines()
    out, i = [], 0
    while i < len(lines):
        line = lines[i].strip()
        if line.isdigit():
            n = int(line)
            if i + 1 < len(lines):
                block = lines[i + 2:i + 2 + n]
                if len(block) == n and all(len(b.split()) >= 4 for b in block):
                    out.append((line, lines[i + 1], block))
                    i += 2 + n
                    continue
        i += 1
    return out


def main() -> int:
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    fs = frames(src.read_text(encoding="utf-8", errors="replace"))
    if not fs:
        raise SystemExit("no coordinate frame found in %s" % src)
    count, comment, block = fs[-1]
    dst.write_text("%s\\n%s\\n%s\\n" % (count, "last frame of " + src.name,
                                        "\\n".join(block)),
                   encoding="utf-8")
    print("wrote %s (%s atoms, frame %d/%d)" % (dst, count, len(fs), len(fs)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def find_xtb() -> str:
    env = os.environ.get("ELECTROLYTE_XTB")
    if env and Path(env).is_file():
        return env
    for cand in ("/e/orca_ascii_611/xtb-6.7.1pre/xtb.exe",
                 "E:/orca_ascii_611/xtb-6.7.1pre/xtb.exe"):
        if Path(cand).is_file():
            return cand
    raise SystemExit("xTB executable not found; set ELECTROLYTE_XTB")


def embed(smiles: str, name: str):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit("RDKit cannot parse %r" % smiles)
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=1, params=params))
    if not ids:
        raise SystemExit("%s: RDKit embedded no conformer" % name)
    AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=500)
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = mol.GetConformer(ids[0]).GetPositions()
    return [(s, [float(p[0]), float(p[1]), float(p[2])]) for s, p in zip(sym, pos)]


def xyz_text(atoms, comment):
    return "%d\n%s\n%s\n" % (
        len(atoms), comment,
        "\n".join("  %-2s %14.8f %14.8f %14.8f" % (s, p[0], p[1], p[2])
                  for s, p in atoms))


def neighbours(atoms, idx, rmax=1.95):
    out = []
    for j, (s, p) in enumerate(atoms):
        if j != idx and math.dist(p, atoms[idx][1]) < rmax:
            out.append(j)
    return out


def pick_donor(atoms) -> set:
    """Donor-heteroatom candidates in the priority order of the main set."""
    cand = {}
    for i, (s, p) in enumerate(atoms):
        if s not in ("O", "N"):
            continue
        nb = neighbours(atoms, i)
        if not nb:
            continue
        syms = [atoms[j][0] for j in nb]
        if s == "O" and any(atoms[j][0] == "S" for j in nb) and len(nb) == 1:
            cand[i] = "s_oxo"
        elif s == "O" and len(nb) == 1 and any(atoms[j][0] == "C" for j in nb):
            # carbonyl if that carbon also carries another O
            c = [j for j in nb if atoms[j][0] == "C"][0]
            if any(atoms[k][0] == "O" for k in neighbours(atoms, c) if k != i):
                cand[i] = "carbonyl"
            else:
                cand[i] = "ether"
        elif s == "O":
            cand[i] = "ether"
        elif s == "N" and len(nb) == 1 and any(atoms[j][0] == "C" for j in nb):
            cand[i] = "nitrile"
    return cand


def place_li(neutral, donor):
    nb = neighbours(neutral, donor)
    ox = neutral[donor][1]
    mx = [sum(neutral[j][1][k] for j in nb) / len(nb) for k in range(3)]
    d = [ox[k] - mx[k] for k in range(3)]
    n = math.sqrt(sum(v * v for v in d)) or 1.0
    d = [v / n for v in d]
    return neutral + [("Li", [ox[k] + PLACEMENT_ANGSTROM * d[k] for k in range(3)])]


def run_xtb(xtb_exe, atoms, charge, mult, scratch: Path):
    scratch.mkdir(parents=True, exist_ok=True)
    (scratch / "start.xyz").write_text(xyz_text(atoms, "start"), encoding="utf-8",
                                       newline="\n")
    cmd = [xtb_exe, "start.xyz", "--opt", "--gfn", str(GFN),
           "--chrg", str(charge), "--uhf", str(mult - 1)]
    proc = subprocess.run(cmd, cwd=str(scratch), capture_output=True, text=True,
                          encoding="utf-8", errors="replace", timeout=3600)
    out = proc.stdout or ""
    (scratch / "xtb.out").write_text(out, encoding="utf-8")
    converged = "GEOMETRY OPTIMIZATION CONVERGED" in out
    opt = scratch / "xtbopt.xyz"
    # A flexible chain (TEGDME, 37 atoms, 12 rotors) can hit xTB's default cycle
    # cap before converging.  Restart from the partially converged geometry with a
    # larger cap rather than accepting a non-converged start for the DFT Opt.
    if not (converged and opt.is_file() and proc.returncode == 0) and opt.is_file():
        cmd2 = [xtb_exe, "xtbopt.xyz", "--opt", "--gfn", str(GFN),
                "--chrg", str(charge), "--uhf", str(mult - 1), "--cycles",
                "1000"]
        proc2 = subprocess.run(cmd2, cwd=str(scratch), capture_output=True,
                               text=True, encoding="utf-8", errors="replace",
                               timeout=3600)
        out2 = proc2.stdout or ""
        (scratch / "xtb_retry.out").write_text(out2, encoding="utf-8")
        converged = "GEOMETRY OPTIMIZATION CONVERGED" in out2
        proc = proc2
    return converged and opt.is_file() and proc.returncode == 0, opt, proc.returncode


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", required=True, choices=["P2", "P3"])
    ap.add_argument("--molecules", nargs="+", required=True)
    args = ap.parse_args()

    pkg = REPO / "work" / ("_pkg_%s_fourstate" % args.batch.lower())
    if pkg.exists():
        shutil.rmtree(pkg)
    pkg.mkdir(parents=True)
    (pkg / "tasks").mkdir()

    rows = {r["name"]: r for r in csv.DictReader(EXT_POOL.open(encoding="utf-8"))}
    xtb = find_xtb()
    members, records = [], []
    for name in args.molecules:
        row = rows[name]
        embedded = embed(row["smiles"], name)
        donor_info = {}
        for state, (charge, mult) in STATES.items():
            rel = "tasks/%s/%s" % (name, state)
            d = pkg / rel
            d.mkdir(parents=True)
            scratch = REPO / "work" / ("_%s_geom_scratch" % args.batch.lower()) / (
                "%s_%s" % (name, state))
            if scratch.exists():
                shutil.rmtree(scratch)
            if state in LI_STATES:
                if not donor_info:
                    cand = pick_donor(embedded)
                    if not cand:
                        raise SystemExit("%s: no donor heteroatom found" % name)
                    order = ["s_oxo", "carbonyl", "ether", "nitrile"]
                    best = min(cand, key=lambda i: order.index(cand[i]))
                    donor_info = {"index": best, "kind": cand[best],
                                  "symbol": embedded[best][0],
                                  "neighbours": [embedded[j][0]
                                                 for j in neighbours(embedded, best)]}
                atoms = place_li(embedded, donor_info["index"])
            else:
                atoms = list(embedded)
            ok, opt, rc = run_xtb(xtb, atoms, charge, mult, scratch)
            if not ok:
                raise SystemExit("%s/%s: xTB did not converge (rc=%s)" % (name, state, rc))
            raw = opt.read_text(encoding="utf-8")
            (d / "geom.xyz").write_text(raw.replace("\r\n", "\n").replace("\r", "\n"),
                                        encoding="utf-8", newline="\n")
            (d / "job_opt.inp").write_text(
                ORCA_OPT.format(charge=charge, multiplicity=mult),
                encoding="utf-8", newline="\n")
            (d / "job_freq.inp").write_text(
                ORCA_FREQ.format(charge=charge, multiplicity=mult),
                encoding="utf-8", newline="\n")
            (d / "inputs.sha256").write_text(
                "%s  geom.xyz\n%s  job_opt.inp\n%s  job_freq.inp\n"
                % (sha(d / "geom.xyz"), sha(d / "job_opt.inp"),
                   sha(d / "job_freq.inp")), encoding="utf-8", newline="\n")
            (d / "pass1_take_opt.py").write_text(TAKE_OPT, encoding="utf-8",
                                                 newline="\n")
            records.append({"name": name, "state": state, "task": rel,
                            "charge": charge, "multiplicity": mult,
                            "donor": donor_info if state in LI_STATES else None,
                            "atoms": len(atoms), "geom_sha256": sha(d / "geom.xyz")})
            members.append(rel)
            print("  %-7s %-10s atoms=%d q=%+d mult=%d" % (name, state, len(atoms),
                                                           charge, mult))

    (pkg / "tasks.txt").write_text("\n".join(members) + "\n", encoding="utf-8",
                                   newline="\n")
    (pkg / "batch_1.txt").write_text("\n".join(members) + "\n", encoding="utf-8",
                                     newline="\n")
    (pkg / "batch_1.sbatch").write_text(
        SBATCH.replace("__BATCH__", args.batch.lower()).replace(
            "__LAST__", str(len(members) - 1)),
        encoding="utf-8", newline="\n")
    (pkg / "pass1_take_opt.py").write_text(TAKE_OPT, encoding="utf-8", newline="\n")
    for rel in members:
        shutil.copy2(pkg / "pass1_take_opt.py", pkg / rel / "pass1_take_opt.py")

    manifest = {
        "schema_version": 1.0,
        "package": "wpb5_%s_fourstate_20261215" % args.batch.lower(),
        "campaign": "wp5_pool_extension",
        "stage": args.batch,
        "molecules": args.molecules,
        "states": {k: {"charge": v[0], "multiplicity": v[1]} for k, v in STATES.items()},
        "li_placement": ("Li at donor + 1.9 A along normalize(donor - mean(neighbours)); "
                         "donor priority s_oxo > carbonyl > ether > nitrile, mirroring "
                         "PILOT_DONOR_PLACEMENT"),
        "chain": ("RDKit ETKDGv3 seed 0xC0FFEE + MMFF -> xTB GFN2 opt at the state's "
                  "charge/multiplicity -> DFT Opt TZVPD -> AnFreq"),
        "task_count": len(members),
        "orca_runs": 2 * len(members),
        "cores_per_task": 4,
        "authorization": {"user_decision_2026_12_15": "all authorised"},
        "records": records,
    }
    (pkg / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                       encoding="utf-8", newline="\n")
    print("package:", pkg, "tasks:", len(members))
    return 0


if __name__ == "__main__":
    sys.exit(main())
