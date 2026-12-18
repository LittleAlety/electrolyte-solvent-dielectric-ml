#!/usr/bin/env python3
"""WPB5-P2 saddle fix: displace along the imaginary mode and re-optimise.

Three P2 states are not minima at the TZVPD level (VC/LiM_plus two imaginary
modes, VC/LiM_2plus one, EA/M_plus one).  A frequency at a saddle is not a
comparable Gibbs label, so the main set's 0-imaginary standard fails them.

The fix is the standard one: take the most negative mode from the frequency
run's own job.hess, displace the geometry along that mode, and re-optimise; then
re-run AnFreq.  The displacement vector is the eigenvector of the mass-weighted
Hessian, scaled to a 0.3 A Cartesion step (large enough to leave the saddle,
small enough to stay in the same basin).
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
FIX = REPO / "work" / "_p2_fix"
OUT = REPO / "work" / "_pkg_p2_saddle_fix"
STEP = 0.30
STATES = {"M": (0, 1), "M_plus": (1, 2), "LiM_plus": (1, 1), "LiM_2plus": (2, 2)}


def read_xyz(p: Path):
    lines = p.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    out = []
    for line in lines[2:2 + n]:
        parts = line.split()
        out.append([parts[0], [float(parts[1]), float(parts[2]), float(parts[3])]])
    return out


def parse_hess(p: Path):
    """Return (frequencies, modes[N][3N]) from an ORCA .hess file."""
    lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    freqs = []
    modes = None
    while i < len(lines):
        if lines[i].strip() == "$vibrational_frequencies":
            n = int(lines[i + 1].split()[0])
            freqs = [float(lines[i + 2 + k].split()[1]) for k in range(n)]
            i += 2 + n
            continue
        if lines[i].strip() == "$normal_modes":
            dim = int(lines[i + 1].split()[0])
            mat = [[0.0] * dim for _ in range(dim)]
            i += 2
            while i < len(lines) and not lines[i].startswith("$"):
                parts = lines[i].split()
                header = bool(parts) and all(x.lstrip("-").isdigit() for x in parts)
                if header and len(parts) <= dim:
                    cols = [int(x) for x in parts]
                    i += 1
                    for r in range(dim):
                        row = lines[i].split()
                        ri = int(row[0])
                        for c, v in zip(cols, row[1:]):
                            mat[ri][c] = float(v)
                        i += 1
                    continue
                i += 1
            modes = mat
            continue
        i += 1
    if modes is None:
        raise SystemExit("no $normal_modes in %s" % p)
    return freqs, modes


def main() -> int:
    tasks = []
    for name in ("VC_LiM_plus", "VC_LiM_2plus", "EA_M_plus"):
        mol, state = name.split("_", 1)
        if mol == "VC" and state.endswith("_2plus"):
            mol, state = "VC", "LiM_2plus"
        xyz = FIX / ("%s.xyz" % name)
        hess = FIX / ("%s.hess" % name)
        if not (xyz.is_file() and hess.is_file()):
            raise SystemExit("missing %s inputs" % name)
        freqs, modes = parse_hess(hess)
        imag = [(k, f) for k, f in enumerate(freqs) if f < -1.0]
        if not imag:
            raise SystemExit("%s: no imaginary mode found" % name)
        k, fval = min(imag, key=lambda kv: kv[1])
        atoms = read_xyz(xyz)
        if len(atoms) * 3 != len(modes):
            raise SystemExit("%s: hess dimension mismatch" % name)
        moved = []
        for a, atom in enumerate(atoms):
            s, p = atom
            disp = [modes[3 * a + d][k] * STEP for d in range(3)]
            moved.append((s, [p[0] + disp[0], p[1] + disp[1], p[2] + disp[2]]))
        tag = "%s_%s" % (mol, state)
        d = OUT / "tasks" / mol / state
        d.mkdir(parents=True, exist_ok=True)
        body = "\n".join("  %-2s %14.8f %14.8f %14.8f" % (s, p[0], p[1], p[2])
                         for s, p in moved)
        (d / "geom.xyz").write_text("%d\n%s displaced along mode %d (%.2f cm-1) by %.2f A\n%s\n"
                                    % (len(moved), tag, k, fval, STEP, body),
                                    encoding="utf-8", newline="\n")
        charge, mult = STATES[state]
        (d / "job_opt.inp").write_text(
            "! wB97X-D4 def2-TZVPD Opt SMD(acetonitrile) TightSCF SlowConv\n"
            "%%maxcore 2000\n%%pal nprocs 4 end\n%%scf MaxIter 300 end\n"
            "* xyzfile %d %d job.xyz\n" % (charge, mult), encoding="utf-8", newline="\n")
        (d / "job_freq.inp").write_text(
            "! wB97X-D4 def2-TZVPD AnFreq SMD(acetonitrile) TightSCF SlowConv\n"
            "%%maxcore 2000\n%%pal nprocs 4 end\n%%scf MaxIter 300 end\n"
            "* xyzfile %d %d job.xyz\n" % (charge, mult), encoding="utf-8", newline="\n")
        for f in ("geom.xyz",):
            pass
        (d / "inputs.sha256").write_text(
            "".join("%s  %s\n" % (hashlib.sha256((d / f).read_bytes()).hexdigest(), f)
                    for f in ("geom.xyz", "job_opt.inp", "job_freq.inp")),
            encoding="utf-8", newline="\n")
        shutil.copy2(REPO / "work" / "_pkg_p2_fourstate" / "pass1_take_opt.py",
                     d / "pass1_take_opt.py")
        tasks.append("tasks/%s/%s" % (mol, state))
        print("  %-12s mode %d (%.2f cm-1) step %.2f" % (name, k, fval, STEP))

    (OUT / "tasks.txt").write_text("\n".join(tasks) + "\n", encoding="utf-8", newline="\n")
    sb = (REPO / "work" / "_pkg_p2_fourstate" / "batch_1.sbatch").read_text(encoding="utf-8")
    sb = sb.replace("--array=0-15", "--array=0-%d" % (len(tasks) - 1))
    sb = sb.replace("--job-name=wpb5-p2-4state", "--job-name=wpb5-p2-saddlefix")
    (OUT / "batch_1.sbatch").write_text(sb, encoding="utf-8", newline="\n")
    (OUT / "manifest.json").write_text(json.dumps({
        "purpose": "re-optimise the three P2 states whose frequency showed imaginary modes",
        "source": "frequency-run job.hess normal modes", "step_angstrom": STEP,
        "tasks": tasks,
    }, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("built", OUT, "tasks:", len(tasks))
    return 0


if __name__ == "__main__":
    sys.exit(main())
