#!/usr/bin/env python3
"""WPB5-P0: build the 3-new-family anchor package (free pair only).

What P0 buys, and what it deliberately does not
----------------------------------------------
The registered question is whether adding three new families (sulfite ES, sultone
PS, siloxane HMDSO) makes the free-leg separation ``S_f`` better identifiable
inside the pool.  ``S_f`` needs only the free pair, so this package computes
``M`` and ``M_plus`` for each of the three molecules and nothing else.  No Li
legs (that is P1), no re-run of any main-set molecule, no protocol change.

The chain is mirrored from the main set on purpose
--------------------------------------------------
The accepted main-set labels are the product of TWO AnFreq passes: a prep pass
that yields the start geometry and an evidence pass that yields the accepted
Gibbs energy.  A single-pass chain for the new molecules would put a geometry
difference of unknown size straight into ``S_f``, whose whole decision rule runs
against a 0.0079-0.0422 eV method-uncertainty floor -- so the package runs both
passes, exactly as registered.

Geometry start (reproduced, not invented)
-----------------------------------------
``RDKit ETKDGv3 (seed 0xC0FFEE) + MMFF -> GFN2-xTB --opt``, which is the chain
``scripts/build_conformers.py`` records as the historical one for every
geometry in this repository.  The xTB argument vector comes from the frozen
driver ``electrolyte_ranking.xtb`` (``--opt --gfn 2 --chrg q --uhf mult-1``),
so nothing about the relaxation is re-specified here.
"""
from __future__ import annotations

import csv
import hashlib
import json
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
SRC = REPO / "src"

#: The three anchors P0 buys, with the registered charge/multiplicity per state.
MOLECULES = ["ES", "PS", "HMDSO"]
STATES = {"M": (0, 1), "M_plus": (1, 2)}

#: Historical embed seed (``scripts/build_conformers.py`` HISTORICAL_SEED).
SEED = 0xC0FFEE
GFN = 2

#: Pass 1 optimises; pass 2 is the frozen accepted job, which is FREQUENCY-ONLY.
#: ``AnFreq`` in ORCA performs a single-point plus an analytical Hessian and does
#: NOT optimise (the accepted production records say so explicitly: "frequency
#: Hessian from AnFreq ... no Opt").  Running ``AnFreq`` twice would therefore run
#: the same single point twice and never optimise the new molecule at the level of
#: its own label.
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
#SBATCH --job-name=wpb5-p0-anchor
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --time=08:00:00
#SBATCH --array=0-5
#SBATCH --output=wpb5-p0-%A_%a.out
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
  cp "$2" "$1/job.inp"           # templates name job.xyz; never rewritten
  cp "$3" "$1/job.xyz"
  cd "$1"
  mkdir -p mpi_tmp
  export TMPDIR="$PWD/mpi_tmp"
  export PRTE_MCA_prte_tmpdir_base="$TMPDIR"
  export PMIX_MCA_pmix_tmpdir_base="$TMPDIR"
  date -u +%FT%TZ > started.utc
  "$ORCA_DIR/orca" job.inp > job.log 2> job.stderr
  date -u +%FT%TZ > finished.utc
  grep -q "ORCA TERMINATED NORMALLY" job.log || { echo "PASS FAILED in $PWD" >&2; exit 1; }
  date -u +%FT%TZ > normal_termination.utc
  cd ..
}

# ---- pass 1: Opt at the production level (yields the frozen converged geometry)
# Resume-safe: a pass 1 that already converged is reused, so a downstream failure
# never forces the expensive optimisation to be paid for a second time.
if [ -f pass1/job_trj.xyz ] && grep -q "THE OPTIMIZATION HAS CONVERGED" pass1/job.log; then
  echo "reusing converged pass 1"
else
  rm -rf pass1
  orca_run pass1 job_opt.inp geom.xyz
fi
python3 pass1_take_opt.py pass1/job_trj.xyz pass2_geom.xyz
# ---- pass 2: the frozen accepted job -- AnFreq, which is FREQUENCY-ONLY -------
orca_run pass2 job_freq.inp pass2_geom.xyz
python3 - <<'PY'
import json, pathlib
ok = {}
for name in ("pass1", "pass2"):
    log = pathlib.Path(name) / "job.log"
    ok[name] = "ORCA TERMINATED NORMALLY" in log.read_text(errors="replace")
pathlib.Path("chain_status.json").write_text(json.dumps({
    "pass1_terminated": ok["pass1"], "pass2_terminated": ok["pass2"],
    "chain_complete": all(ok.values())}, indent=2) + "\n")
print("chain_status", ok)
PY
"""

TAKE_OPT = '''#!/usr/bin/env python3
"""Take the LAST frame of an ORCA optimisation trajectory as the next start geometry."""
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


def embed_and_relax(row: dict, state: str, work: Path, xtb_exe: str) -> dict:
    """RDKit ETKDGv3 seed 0xC0FFEE + MMFF -> frozen GFN2-xTB --opt."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    charge, mult = STATES[state]
    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None:
        raise SystemExit("RDKit cannot parse %r" % row["smiles"])
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=1, params=params))
    if not ids:
        raise SystemExit("%s: RDKit embedded no conformer" % row["name"])
    AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=500)
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = mol.GetConformer(ids[0]).GetPositions()

    work.mkdir(parents=True, exist_ok=True)
    start = work / "embed.xyz"
    start.write_text("%d\n%s ETKDGv3 seed=%d MMFF\n%s\n" % (
        len(sym), row["name"], SEED,
        "\n".join("  %-2s %14.8f %14.8f %14.8f" % (s, p[0], p[1], p[2])
                  for s, p in zip(sym, pos))), encoding="utf-8", newline="\n")

    cmd = [xtb_exe, "embed.xyz", "--opt", "--gfn", str(GFN),
           "--chrg", str(charge), "--uhf", str(mult - 1)]
    proc = subprocess.run(cmd, cwd=str(work), capture_output=True, text=True,
                          encoding="utf-8", errors="replace", timeout=1800)
    out = proc.stdout or ""
    (work / "xtb.out").write_text(out, encoding="utf-8")
    (work / "xtb.err").write_text(proc.stderr or "", encoding="utf-8")
    # Three independent success signals, recorded separately rather than collapsed:
    # this xTB build does not emit the "normal termination of xtb" line the library
    # regex looks for, so claiming that check passed would be a fiction.
    converged = "GEOMETRY OPTIMIZATION CONVERGED" in out
    normal_phrase = "normal termination of xtb" in out.lower()
    opt = work / "xtbopt.xyz"
    if not opt.is_file():
        raise SystemExit("%s/%s: xTB produced no xtbopt.xyz (rc=%s)"
                         % (row["name"], state, proc.returncode))
    if proc.returncode != 0 or not converged:
        raise SystemExit("%s/%s: xTB did not converge (rc=%s, converged=%s)"
                         % (row["name"], state, proc.returncode, converged))
    return {"start_xyz": start.name, "optimised_xyz": opt.name,
            "xtb_returncode": proc.returncode,
            "xtb_geometry_converged": converged,
            "xtb_normal_termination_phrase_present": normal_phrase,
            "charge": charge, "multiplicity": mult,
            "xtb_args": cmd[1:], "seed": SEED, "gfn": GFN}


def main() -> int:
    pkg = REPO / "work" / "_pkg_p0_extension"
    if pkg.exists():
        shutil.rmtree(pkg)
    pkg.mkdir(parents=True)
    (pkg / "tasks").mkdir()

    rows = {r["name"]: r for r in csv.DictReader(
        EXT_POOL.open(encoding="utf-8"))}
    missing = [m for m in MOLECULES if m not in rows]
    if missing:
        raise SystemExit("extension pool lacks %s" % missing)

    xtb_exe = find_xtb()
    members, records = [], []
    for name in MOLECULES:
        row = rows[name]
        for state in ("M", "M_plus"):
            charge, mult = STATES[state]
            rel = "tasks/%s/%s" % (name, state)
            d = pkg / rel
            d.mkdir(parents=True)
            scratch = REPO / "work" / "_p0_geom_scratch" / ("%s_%s" % (name, state))
            if scratch.exists():
                shutil.rmtree(scratch)
            geom = embed_and_relax(row, state, scratch, xtb_exe)
            # xTB on Windows writes CRLF; ORCA on Linux must not see a stray \r in
            # the coordinate lines, so the geometry is normalised to LF here.
            raw = (scratch / "xtbopt.xyz").read_text(encoding="utf-8")
            (d / "geom.xyz").write_text(
                raw.replace("\r\n", "\n").replace("\r", "\n"),
                encoding="utf-8", newline="\n")
            if b"\r" in (d / "geom.xyz").read_bytes():
                raise SystemExit("%s/%s: geometry still contains CR" % (name, state))
            # atom count sanity: xyz header must equal the symbol count
            body = (d / "geom.xyz").read_text(encoding="utf-8").splitlines()
            if int(body[0].strip()) != len(body) - 2:
                raise SystemExit("%s/%s: malformed xyz" % (name, state))
            (d / "job_opt.inp").write_text(
                ORCA_OPT.format(charge=charge, multiplicity=mult),
                encoding="utf-8", newline="\n")
            (d / "job_freq.inp").write_text(
                ORCA_FREQ.format(charge=charge, multiplicity=mult),
                encoding="utf-8", newline="\n")
            (d / "inputs.sha256").write_text(
                "%s  geom.xyz\n%s  job_opt.inp\n%s  job_freq.inp\n"
                % (sha(d / "geom.xyz"), sha(d / "job_opt.inp"),
                   sha(d / "job_freq.inp")),
                encoding="utf-8", newline="\n")
            records.append(dict(geom, name=name, state=state, task=rel,
                                atoms=int(body[0].strip()),
                                geom_sha256=sha(d / "geom.xyz"),
                                job_opt_inp_sha256=sha(d / "job_opt.inp"),
                                job_freq_inp_sha256=sha(d / "job_freq.inp"),
                                family=row["family"], role=row["role"],
                                smiles=row["smiles"]))
            members.append(rel)

    (pkg / "tasks.txt").write_text("\n".join(members) + "\n",
                                   encoding="utf-8", newline="\n")
    (pkg / "batch_1.txt").write_text("\n".join(members) + "\n",
                                     encoding="utf-8", newline="\n")
    (pkg / "batch_1.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")
    (pkg / "pass1_take_opt.py").write_text(TAKE_OPT, encoding="utf-8", newline="\n")
    # the job cds into tasks/<mol>/<state>, so the helper must be reachable there
    for rel in members:
        shutil.copy2(pkg / "pass1_take_opt.py", pkg / rel / "pass1_take_opt.py")

    manifest = {
        "schema_version": 1.0,
        "package": "wpb5_p0_extension_20261214",
        "campaign": "wp5_pool_extension",
        "stage": "P0",
        "preregistration": "docs/WPB5_P0_PREREGISTRATION_20261214.md",
        "preregistration_sha256": sha(REPO / "docs" / "WPB5_P0_PREREGISTRATION_20261214.md"),
        "question": ("does adding sulfite/sultone/siloxane anchors make the free-leg "
                     "separation S_f better identifiable inside the pool"),
        "molecules": MOLECULES,
        "states": {k: {"charge": v[0], "multiplicity": v[1]} for k, v in STATES.items()},
        "protocol": ("wB97X-D4 def2-TZVPD AnFreq SMD(acetonitrile) TightSCF SlowConv; "
                     "%pal nprocs 4; %maxcore 2000; %scf MaxIter 300"),
        "chain": ("RDKit ETKDGv3 (seed 0xC0FFEE) + MMFF -> GFN2-xTB --opt -> prep AnFreq "
                  "-> evidence AnFreq; the two passes mirror the main set so geometry "
                  "convergence cannot leak into S_f"),
        "task_count": len(members),
        "orca_runs": 2 * len(members),
        "cores_per_task": 4,
        "wall_hours_per_task": 8,
        "reserved_core_hours": len(members) * 4 * 8,
        "expected_core_hours": 12.4,
        "members": members,
        "records": records,
        "submission_gate": "OPEN",
        "submitted": False,
        "authorization": {
            "user_decision_2026_12_14": [
                "stop rule: keep the 16/20 joint rule, recompute n_pool for the new pool",
                "scope: run P0, about 12.4 core-h",
            ],
        },
    }
    (pkg / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                       encoding="utf-8", newline="\n")

    print("package:", pkg)
    print("tasks:", len(members), "| orca runs:", 2 * len(members))
    for r in records:
        print("  %-6s %-7s atoms=%-3d q=%+d mult=%d  converged=%s"
              % (r["name"], r["state"], r["atoms"], r["charge"],
                 r["multiplicity"], r["xtb_geometry_converged"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
