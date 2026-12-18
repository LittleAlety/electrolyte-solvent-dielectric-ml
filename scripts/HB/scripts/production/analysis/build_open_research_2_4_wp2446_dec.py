#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2446: small DEC LiMR+ minimum search.

Starts from the documented DEC LiMR+ saddle (wB97X-D4/def2-TZVPD, SMD(acetonitrile),
35 atoms, mode 6 = -61.36 cm-1) and displaces along the imaginary normal mode
(+/- 0.30 A max atom displacement).  Downhill search + frequency at r2SCAN-3c /
SMD(acetonitrile); the resulting geometry is re-scored by a wB97X-D4/def2-TZVPD
SMD(acetonitrile) single point against the saddle energy (-739.175515 Eh).

This is a limited diagnostic, NOT a claim of the legal C2 minimum: only a
r2SCAN-3c-frequency-verified structure plus a higher-level single point is
produced; the full wB97X-D4/def2-TZVPD Opt+AnFreq remains HPC work.
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
BASE = REPO / "work/or_2_4/wp2446"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2446_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
SADDLE = REPO / "outputs/physics_completion/explicit_solvation/tier1_package/optanfreq_20261201/DEC_LiMR_plus_normal"
EH = 27.211386245988
MASS = {"H": 1.008, "C": 12.011, "O": 15.999, "Li": 6.94}


def _run(d: Path, inp_text: str, tag: str):
    d.mkdir(parents=True, exist_ok=True)
    inp = d / "job.inp"
    inp.write_text(inp_text, encoding="utf-8")
    out = d / "job.out"
    if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="ignore")):
        with out.open("w", encoding="utf-8") as fh:
            subprocess.run([str(ORCA), "job.inp"], cwd=str(d), stdout=fh, stderr=subprocess.DEVNULL)
    t = out.read_text(encoding="utf-8", errors="ignore")
    es = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
    return {"tag": tag, "dir": str(d.relative_to(REPO)),
            "terminated": "ORCA TERMINATED NORMALLY" in t,
            "scf_converged": "SCF CONVERGED AFTER" in t,
            "opt_converged": "THE OPTIMIZATION HAS CONVERGED" in t,
            "energy_eh": float(es[-1]) if es else None, "out": t}


def _freqs(t: str):
    i = t.rfind("VIBRATIONAL FREQUENCIES")
    if i < 0:
        return []
    res = []
    for line in t[i:].splitlines()[1:]:
        m = re.match(r"\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", line)
        if m:
            res.append(float(m.group(1)))
        elif res and "cm**-1" not in line and line.strip() == "":
            pass
        if "NORMAL MODES" in line:
            break
    return res


def _imaginary_mode(path: Path, n_atoms: int):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = max(j for j, l in enumerate(lines) if l.strip() == "NORMAL MODES")
    blocks = []
    j = i + 1
    while j < len(lines):
        s = lines[j].strip()
        if not s:
            j += 1
            continue
        if re.fullmatch(r"(\d+\s+){2,}\d+", s):
            cols = [int(x) for x in s.split()]
            rows = {}
            j += 1
            while j < len(lines):
                t = lines[j].strip()
                if not t:
                    j += 1
                    continue
                p = t.split()
                if len(p) == 1 + len(cols) and p[0].isdigit():
                    rows[int(p[0])] = [float(x) for x in p[1:]]
                    j += 1
                else:
                    break
            blocks.append((cols, rows))
        elif s.startswith("IR SPECTRUM"):
            break
        else:
            j += 1
    n3 = 3 * n_atoms
    vec = np.zeros(n3)
    for cols, rows in blocks:
        if 6 in cols:
            for r in range(n3):
                vec[r] = rows.get(r, [0.0] * len(cols))[cols.index(6)]
    return vec


def _geom_block(p: Path):
    lines = p.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    return lines[1], lines[2:2 + n]


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    title, body = _geom_block(SADDLE / "job.xyz")
    n_atoms = len(body)
    elem = [l.split()[0] for l in body]
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in body])
    out_txt = (SADDLE / "job.out").read_text(encoding="utf-8", errors="ignore")
    es = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out_txt)
    saddle_e = float(es[-1])
    freqs = _freqs(out_txt)
    neg = [f for f in freqs if f < -1.0]
    vec = _imaginary_mode(SADDLE / "job.out", n_atoms)
    mass = np.repeat([MASS[e] for e in elem], 3)
    dx = vec * np.sqrt(mass)
    dx = dx / np.linalg.norm(dx)
    dx = dx / np.abs(dx.reshape(-1, 3)).max() * 0.30  # max atom displacement 0.30 A

    results = []
    for sign, name in ((1.0, "plus"), (-1.0, "minus")):
        d = BASE / name
        d.mkdir(parents=True, exist_ok=True)
        x2 = xyz + sign * dx.reshape(-1, 3)
        g = f"{n_atoms}\n{title} displaced {name}\n" + "\n".join(
            f"{e:<3s} {c[0]:16.10f} {c[1]:16.10f} {c[2]:16.10f}" for e, c in zip(elem, x2)) + "\n"
        (d / "geom.xyz").write_text(g, encoding="utf-8")
        inp = ("! r2SCAN-3c TightSCF SMD(acetonitrile) Opt\n"
               "%maxcore 2000\n%pal nprocs 4 end\n%geom MaxIter 150 end\n"
               "* xyzfile 1 1 geom.xyz\n")
        r = _run(d, inp, "opt_" + name)
        js = json.loads(json.dumps(r))
        js.pop("out", None)
        results.append(js)
        if not r["terminated"]:
            print("opt", name, "NOT terminated", flush=True)
            continue
    conv = [r for r in results if r["terminated"] and r["opt_converged"] and r["energy_eh"] is not None]
    summary = {
        "schema": "open_research_2_4.wp2446.dec_search/v1",
        "saddle": {"method": "wB97X-D4/def2-TZVPD SMD(acetonitrile) Opt AnFreq",
                   "energy_eh": saddle_e, "imaginary_frequencies_cm-1": neg,
                   "lowest_real_cm-1": min((f for f in freqs if f > 1.0), default=None),
                   "n_atoms": n_atoms},
        "displacement": {"mode": 6, "max_atom_displacement_A": 0.30},
        "opt_runs": results,
    }
    if not conv:
        summary["verdict"] = "no r2SCAN-3c optimization converged; no minimum claimed"
    else:
        best = min(conv, key=lambda r: r["energy_eh"])
        best_xyz = None
        # write the optimized geometry from the job.xyz
        bd = REPO / best["dir"]
        jx = (bd / "job.xyz")
        if jx.exists():
            lines = jx.read_text(encoding="utf-8").splitlines()
            best_xyz = "\n".join(lines[2:2 + n_atoms]) + "\n"
            (OUT / "wp2446_candidate_minimum.xyz").write_text(
                f"{n_atoms}\nr2SCAN-3c candidate from DEC LiMR+ saddle displacement\n{best_xyz}", encoding="utf-8")
        # frequency at r2SCAN-3c on the best candidate
        fd = BASE / "freq"
        fd.mkdir(parents=True, exist_ok=True)
        f_inp = ("! r2SCAN-3c TightSCF SMD(acetonitrile) Freq\n"
                 "%maxcore 2000\n%pal nprocs 4 end\n* xyzfile 1 1 geom.xyz\n")
        (fd / "geom.xyz").write_text(
            f"{n_atoms}\ncandidate minimum\n{best_xyz}" if best_xyz else (bd / "geom.xyz").read_text(encoding="utf-8"),
            encoding="utf-8")
        fr = _run(fd, f_inp, "freq_r2scan")
        ffreq = _freqs(fr["out"])
        fneg = [f for f in ffreq if f < -1.0]
        summary["freq_r2scan"] = {"terminated": fr["terminated"], "opt_converged": fr["opt_converged"],
                                  "imaginary_frequencies_cm-1": fneg,
                                  "n_imaginary": len(fneg), "dir": fr["dir"]}
        # higher-level single point at the candidate geometry
        sd = BASE / "sp_wb97x"
        sd.mkdir(parents=True, exist_ok=True)
        s_inp = ("! wB97X-D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile)\n"
                 "%maxcore 2000\n%pal nprocs 4 end\n* xyzfile 1 1 geom.xyz\n")
        (sd / "geom.xyz").write_text(
            f"{n_atoms}\ncandidate minimum\n{best_xyz}" if best_xyz else (bd / "geom.xyz").read_text(encoding="utf-8"),
            encoding="utf-8")
        sr = _run(sd, s_inp, "sp_wb97x")
        summary["sp_wb97x"] = {"terminated": sr["terminated"], "scf_converged": sr["scf_converged"],
                               "energy_eh": sr["energy_eh"], "dir": sd.relative_to(REPO).as_posix()}
        if sr["energy_eh"] is not None:
            de = (sr["energy_eh"] - saddle_e) * EH
            summary["delta_E_vs_saddle_ev"] = de
            direction = (f"lowered the wB97X-D4/def2-TZVPD single-point energy by {-de:.4f} eV"
                         if de < 0 else
                         f"is {de:.4f} eV HIGHER in wB97X-D4/def2-TZVPD single-point energy than the -61.36 cm-1 saddle")
            summary["verdict"] = (
                f"r2SCAN-3c candidate {direction}; "
                + ("no r2SCAN-3c imaginary frequency" if len(fneg) == 0 else f"{len(fneg)} r2SCAN-3c imaginary frequency(ies) remain")
                + "; method-dependent PES: wB97X-D4/def2-TZVPD Opt+AnFreq still required for a legal C2 minimum")
        else:
            summary["verdict"] = "wB97X single point failed; no legal minimum claim"
    (OUT / "wp2446_dec_search_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("WP2446", summary.get("verdict"))
    print(json.dumps({k: summary.get(k) for k in ("freq_r2scan", "sp_wb97x", "delta_E_vs_saddle_ev")}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
