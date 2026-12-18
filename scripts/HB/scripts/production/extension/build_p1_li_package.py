#!/usr/bin/env python3
"""WPB5-P1: add the Li pair for the three P0 families (6 labels).

P0 bought only the free pair and answered its question negatively: adding ES, PS
and HMDSO does not improve free-axis separation (HMDSO sits 0.0024 eV from DOL).
P1 adds ``LiM_plus`` and ``LiM_2plus`` so the Li axis -- and through it
``D_coord = S_Li - S_f`` -- becomes measurable for these three molecules.

Li placement reproduces the main set's rule exactly
---------------------------------------------------
The main set's pilot record states it: "Li start at donor outward 1.9 A from the
GFN2-optimised neutral geometry", with a per-molecule unit direction recorded in
``PILOT_DONOR_PLACEMENT``.  That direction is reproduced by

    outward = normalize(O - mean(neighbouring atoms of that O))

which was checked against the recorded DMC carbonyl vector: cos = 1.0000 to 4
decimals.  So this builder does not invent a placement convention; it applies the
verified one.  Donor choice per molecule:

    ES    O0   the S=O oxygen (single neighbour S)
    PS    O0   one of the two equivalent S=O oxygens (lowest index)
    HMDSO O4   the Si-O-Si bridging oxygen

Chain (identical to the accepted P0 chain): xTB GFN2 --opt at the state's charge
and multiplicity -> DFT Opt at TZVPD -> AnFreq (frequency-only) at TZVPD.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[2]))
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[4] / "src"))

REPO = _Reorg__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
EXT_POOL = REPO / "data" / "metadata" / "physics_completion_extension_pool.csv"
P0_TASKS = REPO / "work" / "_pkg_p0_extension" / "tasks"

MOLECULES = ["ES", "PS", "HMDSO"]
#: accepted slot -> (charge, multiplicity)
STATES = {"LiM_plus": (1, 1), "LiM_2plus": (2, 2)}
#: donor oxygen index in the neutral xTB geometry (see module docstring)
DONOR = {"ES": 0, "PS": 0, "HMDSO": 4}
#: recorded placement geometry used by the main set
PLACEMENT_ANGSTROM = 1.9
GFN = 2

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
#SBATCH --job-name=wpb5-p1-li
#SBATCH --partition=hpxg
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --time=10:00:00
#SBATCH --array=0-5
#SBATCH --output=wpb5-p1-%A_%a.out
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
  grep -q "THE OPTIMIZATION HAS CONVERGED" job.log || { echo "OPT DID NOT CONVERGE" >&2; exit 1; }
  date -u +%FT%TZ > converged.utc
  cd ..
}

orca_run pass1 job_opt.inp geom.xyz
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


def read_xyz(p: Path) -> list:
    lines = p.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    out = []
    for line in lines[2:2 + n]:
        parts = line.split()
        out.append((parts[0], [float(parts[1]), float(parts[2]), float(parts[3])]))
    return out


def write_xyz(atoms: list, path: Path, comment: str) -> None:
    body = "\n".join("  %-2s %14.8f %14.8f %14.8f" % (s, p[0], p[1], p[2])
                     for s, p in atoms)
    path.write_text("%d\n%s\n%s\n" % (len(atoms), comment, body),
                    encoding="utf-8", newline="\n")


def neighbours(atoms: list, idx: int, rmax: float = 1.95) -> list:
    import math
    out = []
    for j, (s, p) in enumerate(atoms):
        if j == idx:
            continue
        q = atoms[idx][1]
        d = math.dist(p, q)
        if d < rmax:
            out.append(j)
    return out


def place_li(neutral: list, donor: int) -> tuple:
    """Li at donor + 1.9 A along the outward lone-pair direction."""
    import math
    nb = neighbours(neutral, donor)
    if not nb:
        raise SystemExit("donor %d has no neighbours" % donor)
    ox = neutral[donor][1]
    mx = [sum(neutral[j][1][k] for j in nb) / len(nb) for k in range(3)]
    d = [ox[k] - mx[k] for k in range(3)]
    n = math.sqrt(sum(v * v for v in d)) or 1.0
    d = [v / n for v in d]
    li = [ox[k] + PLACEMENT_ANGSTROM * d[k] for k in range(3)]
    return neutral + [("Li", li)], [round(v, 6) for v in d], nb


def main() -> int:
    pkg = REPO / "work" / "_pkg_p1_li"
    import shutil
    if pkg.exists():
        shutil.rmtree(pkg)
    pkg.mkdir(parents=True)
    (pkg / "tasks").mkdir()

    rows = {r["name"]: r for r in csv.DictReader(EXT_POOL.open(encoding="utf-8"))}
    xtb = find_xtb()
    members, records = [], []
    for name in MOLECULES:
        row = rows[name]
        neutral = read_xyz(P0_TASKS / name / "M" / "geom.xyz")
        donor = DONOR[name]
        li_atoms, direction, nb_idx = place_li(neutral, donor)
        if li_atoms[-1][0] != "Li":
            raise SystemExit("Li not appended")

        for state, (charge, mult) in STATES.items():
            rel = "tasks/%s/%s" % (name, state)
            d = pkg / rel
            d.mkdir(parents=True)

            scratch = REPO / "work" / "_p1_geom_scratch" / ("%s_%s" % (name, state))
            if scratch.exists():
                shutil.rmtree(scratch)
            scratch.mkdir(parents=True)
            write_xyz(li_atoms, scratch / "li_start.xyz",
                      "%s %s Li at donor %d outward 1.9 A" % (name, state, donor))
            cmd = [xtb, "li_start.xyz", "--opt", "--gfn", str(GFN),
                   "--chrg", str(charge), "--uhf", str(mult - 1)]
            proc = subprocess.run(cmd, cwd=str(scratch), capture_output=True,
                                  text=True, encoding="utf-8", errors="replace",
                                  timeout=3600)
            (scratch / "xtb.out").write_text(proc.stdout or "", encoding="utf-8")
            (scratch / "xtb.err").write_text(proc.stderr or "", encoding="utf-8")
            out = proc.stdout or ""
            converged = "GEOMETRY OPTIMIZATION CONVERGED" in out
            opt = scratch / "xtbopt.xyz"
            if not opt.is_file() or proc.returncode != 0 or not converged:
                raise SystemExit("%s/%s: xTB did not converge (rc=%s conv=%s)"
                                 % (name, state, proc.returncode, converged))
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
                   sha(d / "job_freq.inp")),
                encoding="utf-8", newline="\n")
            (d / "pass1_take_opt.py").write_text(TAKE_OPT, encoding="utf-8",
                                                 newline="\n")
            records.append({
                "name": name, "state": state, "task": rel,
                "charge": charge, "multiplicity": mult,
                "donor_index": donor, "donor_symbol": neutral[donor][0],
                "donor_neighbours": [neutral[j][0] for j in nb_idx],
                "placement_direction": direction,
                "placement_angstrom": PLACEMENT_ANGSTROM,
                "atoms": len(li_atoms),
                "xtb_converged": converged,
                "geom_sha256": sha(d / "geom.xyz"),
            })
            members.append(rel)
            print("  %-6s %-10s atoms=%d q=%+d mult=%d donor=%s%d ok"
                  % (name, state, len(li_atoms), charge, mult,
                     neutral[donor][0], donor))

    (pkg / "tasks.txt").write_text("\n".join(members) + "\n", encoding="utf-8",
                                   newline="\n")
    (pkg / "batch_1.txt").write_text("\n".join(members) + "\n", encoding="utf-8",
                                     newline="\n")
    (pkg / "batch_1.sbatch").write_text(SBATCH, encoding="utf-8", newline="\n")
    (pkg / "pass1_take_opt.py").write_text(TAKE_OPT, encoding="utf-8", newline="\n")
    for rel in members:
        shutil.copy2(pkg / "pass1_take_opt.py", pkg / rel / "pass1_take_opt.py")

    manifest = {
        "schema_version": 1.0,
        "package": "wpb5_p1_li_20261215",
        "campaign": "wp5_pool_extension",
        "stage": "P1",
        "question": ("does the Li axis, and D_coord = S_Li - S_f, become better "
                     "identifiable for the three P0 families once their Li pairs exist"),
        "molecules": MOLECULES,
        "states": {k: {"charge": v[0], "multiplicity": v[1]} for k, v in STATES.items()},
        "li_placement": {
            "rule": "Li at donor O + 1.9 A along normalize(O - mean(neighbour atoms))",
            "validated_against": "DMC carbonyl direction in PILOT_DONOR_PLACEMENT, cos=1.0000",
            "donor_by_molecule": DONOR,
        },
        "chain": ("xTB GFN2 --opt at the state's charge/multiplicity -> DFT Opt at "
                  "TZVPD -> AnFreq (frequency-only) at TZVPD"),
        "task_count": len(members),
        "orca_runs": 2 * len(members),
        "cores_per_task": 4,
        "reserved_core_hours": len(members) * 4 * 10,
        "authorization": {"user_decision_2026_12_15": "all authorised"},
        "records": records,
    }
    (pkg / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                       encoding="utf-8", newline="\n")
    print("package:", pkg)
    print("tasks:", len(members))
    return 0


if __name__ == "__main__":
    sys.exit(main())
