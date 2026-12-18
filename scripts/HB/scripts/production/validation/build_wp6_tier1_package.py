#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP6 (t11) Tier 1 HPC package: 4 molecules x 2 states = 8 legs.

Authorisation
-------------
The lead approved **Tier 1 only** (8 legs / 165.16 core-h estimated); Tier 2 and
Tier 3 stay deferred. Constraints carried into this package verbatim:

* 4 cores per leg (``--ntasks=4 --cpus-per-task=1``, matching ``%pal nprocs 4``);
* <=16 CPU in flight -- 8 legs at 4 cores would sit exactly at the account's QOS
  cap, so the array is submitted as **two waves of 4** (see the manifest);
* queue behind the running b742 jobs, never preempt or cancel them;
* one unique directory per leg, with input hashes.

Start geometries
----------------
``LiMR_plus`` starts from the **lowest-energy ``[Li-M-DME]^+`` GFN2-xTB geometry**
of the authorised Step 0 screen (the design's "xTB pre-optimised start").
``LiMR_2plus`` starts from that **same geometry** with charge/multiplicity changed:
no dication geometry exists for this complex, and re-using the monocation skeleton
is the documented convention used for the 1:1 legs. The DFT optimisation is what
relaxes it, so the dication start must not be read as a converged dication.

Method is the frozen production method (``config/production_method_freeze_v1.json``):
wB97X-D4 / def2-TZVPD / SMD(acetonitrile) / Opt VeryTightOpt AnFreq TightSCF SlowConv.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import _paths  # noqa: E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "explicit_solvation"
PKG = OUT / "tier1_package"
SCREEN_CSV = OUT / "wp6_step0_dme_screen.csv"
STRUCT = OUT / "wp6_step0_structures"
BUDGET_JSON = OUT / "wp6_budget_request.json"

MANIFEST_JSON = PKG / "tier1_manifest.json"
JOBLIST_TXT = PKG / "tier1_joblist.txt"
ARRAY_SH = PKG / "run_tier1.sbatch"
RECORD_JSON = PKG / "tier1_submission_record.json"

#: Tier 1 = the participants of the two provisional coordination-driven flips.
TIER1 = [("C03", "DEC"), ("C08", "DME"), ("C09", "DOL"), ("C14", "SL")]
#: (state, charge, multiplicity). The multiplicity is NOT a free choice: the
#: dication has an odd electron count, so a singlet is impossible -- ORCA aborts
#: with "multiplicity (1) is odd and number of electrons (N) is odd -> impossible".
#: This was a real submission defect (job 4646363 elements 2 and 4 died in 1 s);
#: ``check_parity`` below now refuses to build such a leg.
STATES = [("LiMR_plus", 1, 1), ("LiMR_2plus", 2, 2)]

#: Atomic numbers, for the electron-parity guard only.
ATOMIC_NUMBER = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "Li": 3}

METHOD_LINE = ("! wB97X-D4 def2-TZVPD Opt VeryTightOpt AnFreq "
               "SMD(acetonitrile) TightSCF SlowConv")
MAXCORE_MB = 2000
NPROCS = 4
WALLTIME = "12:00:00"
WAVE_SIZE = 4                      # keeps the array at <=16 CPU in flight


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def read_xyz(path):
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    count = int(lines[0].split()[0])
    atoms = [line.split() for line in lines[2:2 + count]]
    return atoms, lines[1] if len(lines) > 1 else ""


def write_xyz(path, atoms, comment):
    lines = [str(len(atoms)), comment]
    for fields in atoms:
        lines.append("%-2s %16.10f %16.10f %16.10f"
                     % (fields[0], float(fields[1]), float(fields[2]), float(fields[3])))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def check_parity(name, state, atoms, charge, mult):
    """Refuse a charge/multiplicity pair ORCA would reject outright.

    A state with N electrons admits multiplicity M only when N-(M-1) is even.
    """
    n_electrons = sum(ATOMIC_NUMBER[fields[0]] for fields in atoms) - charge
    if (n_electrons - (mult - 1)) % 2 != 0:
        raise SystemExit(
            "%s %s: %d electrons with multiplicity %d is impossible "
            "(N-(M-1) must be even)" % (name, state, n_electrons, mult))
    return n_electrons


def best_a_leg():
    """Lowest-energy A leg per molecule from the Step 0 screen."""
    best = {}
    with SCREEN_CSV.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if not row["leg"].startswith("A"):
                continue
            energy = row.get("total_energy_eh") or ""
            try:
                value = float(energy)
            except ValueError:
                continue
            current = best.get(row["name"])
            if current is None or value < current[0]:
                best[row["name"]] = (value, row["leg"], row["final_geometry"])
    return best


def build_legs():
    best = best_a_leg()
    missing = [name for _, name in TIER1 if name not in best]
    if missing:
        raise SystemExit("no converged Step 0 A leg for: %s" % ", ".join(missing))

    legs = []
    for mol_id, name in TIER1:
        energy, leg, geom_rel = best[name]
        source = REPO / geom_rel
        if not source.is_file():
            raise SystemExit("missing Step 0 geometry: %s" % geom_rel)
        atoms, _ = read_xyz(source)
        n_li = sum(1 for fields in atoms if fields[0] == "Li")
        if n_li != 1:
            raise SystemExit("%s: expected exactly one Li, found %d" % (name, n_li))
        for state, charge, mult in STATES:
            n_electrons = check_parity(name, state, atoms, charge, mult)
            leg_dir = PKG / ("%s_%s" % (name, state))
            legs.append({
                "mol_id": mol_id, "name": name, "state": state,
                "charge": charge, "mult": mult,
                "n_electrons": n_electrons,
                "dir": leg_dir.name,
                "n_atoms": len(atoms),
                "start_geometry": source,
                "start_energy_eh": energy,
                "start_leg": leg,
            })
    return legs


def render_job_inp(charge, mult):
    return "\n".join([
        METHOD_LINE,
        "%%maxcore %d" % MAXCORE_MB,
        "%%pal nprocs %d end" % NPROCS,
        "%scf MaxIter 300 end",
        "* xyzfile %d %d geom.xyz" % (charge, mult),
        "",
    ])


def render_sbatch(array_expr):
    return "\n".join([
        "#!/bin/bash",
        "#-------------------------------------------------------------------------------",
        "# WP6 Tier 1 (t11) — 4 molecules x 2 states, authorised 8 legs / 165.16 core-h.",
        "# ORCA starts its own mpirun, so allocate 4 task slots rather than 1 task + 4 cpus.",
        "# One array task = one leg, so sacct gives a per-leg Elapsed for the cost calibration.",
        "# Never preempts or cancels anything: it only queues.",
        "#-------------------------------------------------------------------------------",
        "#SBATCH --job-name=wp6_t1",
        "#SBATCH --partition=hpxg",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=%d" % NPROCS,
        "#SBATCH --cpus-per-task=1",
        "#SBATCH --array=%s" % array_expr,
        "#SBATCH --time=%s" % WALLTIME,
        "#SBATCH --output=slurm-%A_%a.out",
        "",
        "set -u",
        "module load openmpi/5.0",
        "source $HOME/project/soft/orca/env.sh",
        "",
        'PKG_DIR="${SLURM_SUBMIT_DIR}"',
        'IDX=${SLURM_ARRAY_TASK_ID}',
        'JOB_DIR=$(sed -n "${IDX}p" "$PKG_DIR/tier1_joblist.txt")',
        '[ -z "$JOB_DIR" ] && { echo "no job for idx $IDX"; exit 3; }',
        'WORK_DIR="$PKG_DIR/$JOB_DIR"',
        'cd "$WORK_DIR" || exit 4',
        'echo "task=$IDX dir=$JOB_DIR start=$(date -u +%FT%TZ)"',
        "$ORCA_DIR/orca job.inp > job.out 2>&1",
        "RC=$?",
        'OK=$(grep -c "ORCA TERMINATED NORMALLY" job.out || true)',
        'echo "task=$IDX dir=$JOB_DIR exit=$RC normal_termination=$OK end=$(date -u +%FT%TZ)"',
        '[ "$OK" -ge 1 ] || exit 5',
        "",
    ])


def build_all():
    budget = json.loads(BUDGET_JSON.read_text(encoding="utf-8"))
    per_leg = {}
    for leg in budget["legs"]:
        per_leg[(leg["name"], leg["state"])] = leg["est_core_h_central"]

    legs = build_legs()
    payloads = {}
    joblist = []
    manifest_legs = []
    total = 0.0
    for index, leg in enumerate(legs, start=1):
        leg_dir = PKG / leg["dir"]
        job_inp = render_job_inp(leg["charge"], leg["mult"])
        atoms, _ = read_xyz(leg["start_geometry"])
        geom_text = io.StringIO()
        geom_text.write("%d\n" % len(atoms))
        geom_text.write("%s %s %s start: Step 0 GFN2-xTB (%s)\n"
                        % (leg["mol_id"], leg["name"], leg["state"], leg["start_leg"]))
        for fields in atoms:
            geom_text.write("%-2s %16.10f %16.10f %16.10f\n"
                            % (fields[0], float(fields[1]), float(fields[2]), float(fields[3])))
        geom = geom_text.getvalue()

        payloads[leg_dir / "job.inp"] = job_inp
        payloads[leg_dir / "geom.xyz"] = geom
        inp_sha = hashlib.sha256(job_inp.encode("utf-8")).hexdigest()
        geom_sha = hashlib.sha256(geom.encode("utf-8")).hexdigest()
        payloads[leg_dir / "inputs.sha256"] = (
            "%s  job.inp\n%s  geom.xyz\n" % (inp_sha, geom_sha))

        estimate = per_leg.get((leg["name"], leg["state"]))
        total += estimate or 0.0
        manifest_legs.append({
            "index": index,
            "wave": 1 + (index - 1) // WAVE_SIZE,
            "dir": leg["dir"],
            "mol_id": leg["mol_id"], "name": leg["name"], "state": leg["state"],
            "charge": leg["charge"], "mult": leg["mult"],
            "n_electrons": leg["n_electrons"],
            "n_atoms": leg["n_atoms"],
            "start_leg": leg["start_leg"],
            "start_energy_eh": leg["start_energy_eh"],
            "job_inp_sha256": inp_sha,
            "geom_sha256": geom_sha,
            "est_core_h": estimate,
            "method": METHOD_LINE,
            "nprocs": NPROCS,
            "walltime": WALLTIME,
        })
        joblist.append(leg["dir"])

    payloads[JOBLIST_TXT] = "\n".join(joblist) + "\n"
    payloads[ARRAY_SH] = render_sbatch("1-%d" % len(legs))
    payloads[PKG / "run_tier1_wave1.sbatch"] = render_sbatch("1-%d" % WAVE_SIZE)
    payloads[PKG / "run_tier1_wave2.sbatch"] = render_sbatch("%d-%d" % (WAVE_SIZE + 1, len(legs)))
    dication_indices = [str(l["index"]) for l in manifest_legs if l["state"] == "LiMR_2plus"]
    payloads[PKG / "run_tier1_dications.sbatch"] = render_sbatch(",".join(dication_indices))
    manifest = {
        "schema": "wp6-tier1-package/v1",
        "task": "t11",
        "authorised_by": "lead 2026-11-26",
        "authorised_scope": "Tier 1 only (8 legs); Tier 2 (180.37) and Tier 3 (85.05) deferred",
        "status": "PACKAGED (not yet submitted by this generator)",
        "cores_per_leg": NPROCS,
        "cpu_in_flight_cap": 16,
        "waves": [{"wave": 0, "n_legs": len(manifest_legs),
                   "sbatch": ARRAY_SH.name,
                   "note": "all 8 in one array; Slurm's 16-CPU QOS cap limits in-flight cores"},
                  {"wave": 1, "n_legs": WAVE_SIZE,
                   "sbatch": "run_tier1_wave1.sbatch",
                   "legs": [l["dir"] for l in manifest_legs if l["wave"] == 1]},
                  {"wave": 2, "n_legs": len(manifest_legs) - WAVE_SIZE,
                   "sbatch": "run_tier1_wave2.sbatch",
                   "legs": [l["dir"] for l in manifest_legs if l["wave"] == 2]},
                  {"wave": None, "n_legs": len(dication_indices),
                   "sbatch": "run_tier1_dications.sbatch",
                   "array": ",".join(dication_indices),
                   "legs": [l["dir"] for l in manifest_legs if l["state"] == "LiMR_2plus"],
                   "note": "all four dications; submit a subset with `sbatch --array=2,4` "
                           "to retry only the legs that failed"}],
        "note_two_waves": ("8 legs x 4 cores would take the whole 16-CPU cap, so the wave-1/"
                           "wave-2 sbatch pair exists to submit 4 at a time. The account also "
                           "has a per-user submit/pending cap (QOSMaxSubmitJobPerUserLimit), "
                           "which can block even wave 1 while b742 and the other pending work "
                           "hold the queue -- in that case the package waits, it does not "
                           "work around the limit."),
        "est_total_core_h": round(total, 2),
        "dication_start_policy": ("LiMR_2plus starts from the LiMR_plus GFN2-xTB geometry "
                                  "(charge/mult changed); no dication geometry exists and "
                                  "the DFT optimisation relaxes it"),
        "legs": manifest_legs,
    }
    payloads[MANIFEST_JSON] = json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
    return payloads


def cmd_write():
    payloads = build_all()
    for path, text in payloads.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(text.encode("utf-8"))
        print("wrote %s" % path.relative_to(REPO).as_posix())
    return 0


def cmd_check():
    payloads = build_all()
    ok = True
    for path, text in payloads.items():
        if not path.exists():
            print("[FAIL] %s missing" % path.relative_to(REPO).as_posix())
            ok = False
        elif path.read_bytes().decode("utf-8") == text:
            print("[ OK ] %s" % path.relative_to(REPO).as_posix())
        else:
            print("[FAIL] %s differs from the rebuild" % path.relative_to(REPO).as_posix())
            ok = False
    return 0 if ok else 1


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):
            pass
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    return cmd_check() if args.check else cmd_write()


if __name__ == "__main__":
    raise SystemExit(main())
