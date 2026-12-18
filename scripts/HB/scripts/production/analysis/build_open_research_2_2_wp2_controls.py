#!/usr/bin/env python3
"""OPEN RESEARCH 2.2 WP2: first-batch ORCA control calculations.

Reads prepared geometries under work/or_2_2/batch1/<mol>/ and runs ORCA
r2SCAN-3c single points (gas and SMD(water)) for the mechanism controls:
  A_neutral, B_pc, E_li_frozen, F_li_relaxed, D_na_frozen, G_cation, H_pc_far
The point-charge model is an external +1 charge at the Li position; it does NOT
enter the SCF electron count and is not a real ion.  Charges/multiplicities are
recorded per control.  Raw job directories are preserved.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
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
WORK = REPO / "work/or_2_2/batch1"
OUT = REPO / "outputs/physics_completion/open_research_2_2/wp2_20261217"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
MOLS = ("DMC", "DME", "AN", "DMF", "TMP", "HEX")
MEDIA = ("gas", "water")
CONTROLS = ("A_neutral", "B_pc", "E_li_frozen", "F_li_relaxed",
            "D_na_frozen", "G_cation", "H_pc_far")
EV_PER_EH = 27.211386245988


def _read_xyz(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[0])
    symbols, coords = [], []
    for line in lines[2:2 + n]:
        p = line.split()
        symbols.append(p[0])
        coords.append([float(p[1]), float(p[2]), float(p[3])])
    return symbols, np.array(coords)


def _write_xyz(path: Path, symbols, coords):
    lines = [str(len(symbols)), ""]
    for s, (x, y, z) in zip(symbols, coords):
        lines.append(f"{s:2s} {x: .10f} {y: .10f} {z: .10f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_orca(text: str) -> dict:
    # total energy: last FINAL SINGLE POINT ENERGY
    energies = [float(m.group(1)) for m in re.finditer(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)]
    total = energies[-1] if energies else None
    # orbital energies block (last)
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES"]
    alpha, beta = [], []
    if starts:
        start = starts[-1]
        mode = None
        for l in lines[start + 1:]:
            s = l.strip()
            if "SPIN UP ORBITALS" in s:
                mode = "alpha"
                continue
            if "SPIN DOWN ORBITALS" in s:
                mode = "beta"
                continue
            if s.startswith("MOLECULAR ORBITALS") or s.startswith("LOEWDIN") or s.startswith("MAYER"):
                break
            p = s.split()
            if len(p) == 4:
                try:
                    idx = int(p[0]); occ = float(p[1]); eh = float(p[2]); ev = float(p[3])
                except ValueError:
                    continue
                rec = (idx, occ, eh, ev)
                if mode == "alpha":
                    alpha.append(rec)
                elif mode == "beta":
                    beta.append(rec)
                else:
                    alpha.append(rec)
                continue
            if not s:
                if alpha or beta:
                    break
    if not alpha and beta:
        alpha = beta

    def occ_energies(lst):
        occ = [r for r in lst if r[1] > 0.5]
        virt = [r for r in lst if r[1] <= 0.5]
        homo = occ[-1][3] if occ else None
        lumo = virt[0][3] if virt else None
        return homo, lumo

    ah, al = occ_energies(alpha)
    bh, bl = occ_energies(beta)
    core = [r[3] for r in alpha if r[3] < -200.0]
    return {
        "total_energy_eh": total,
        "alpha_homo_ev": ah, "alpha_lumo_ev": al,
        "beta_homo_ev": bh, "beta_lumo_ev": bl,
        "homo_ev": ah, "lumo_ev": al,
        "gap_ev": (al - ah) if (ah is not None and al is not None) else None,
        "core_mean_ev": float(np.mean(core)) if core else None,
        "n_core": len(core),
        "s2": None,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mols", default=",".join(MOLS))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    mols = [m.strip() for m in args.mols.split(",") if m.strip()]
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in mols:
        mdir = WORK / mol
        neutral = mdir / "neutral.xyz"
        if not neutral.exists():
            raise SystemExit(f"missing neutral geometry: {neutral}")
        syms, coords = _read_xyz(neutral)
        li_pos = json.loads((mdir / "li_pos.json").read_text(encoding="utf-8"))
        donor_idx = li_pos["donor_index"]
        pos = np.array(li_pos["pos"], float)
        # far point charge: 3.8 A from donor along the same donor->Li direction
        if donor_idx is not None:
            donor_coord = coords[donor_idx]
            vec = pos - donor_coord
            vec = vec / np.linalg.norm(vec)
            far_pos = donor_coord + 3.8 * vec
        else:
            far_pos = pos + np.array([0.0, 0.0, 1.9])
        (mdir / "pc_far.pc").write_text(
            "1\n1.0 %.10f %.10f %.10f\n" % tuple(far_pos), encoding="utf-8")

        for control in CONTROLS:
            if control == "A_neutral":
                geom = mdir / "neutral.xyz"; chg, mult, pc = 0, 1, None
            elif control == "B_pc":
                geom = mdir / "neutral.xyz"; chg, mult, pc = 0, 1, mdir / "pc.pc"
            elif control == "E_li_frozen":
                geom = mdir / "Li_frozen.xyz"; chg, mult, pc = 1, 1, None
            elif control == "F_li_relaxed":
                geom = mdir / "Li_relaxed.xyz"; chg, mult, pc = 1, 1, None
            elif control == "D_na_frozen":
                geom = mdir / "Na_frozen.xyz"; chg, mult, pc = 1, 1, None
            elif control == "G_cation":
                geom = mdir / "neutral.xyz"; chg, mult, pc = 1, 2, None
            elif control == "H_pc_far":
                geom = mdir / "neutral.xyz"; chg, mult, pc = 0, 1, mdir / "pc_far.pc"
            else:
                raise ValueError(control)
            geom_syms, geom_coords = _read_xyz(geom)
            for medium in MEDIA:
                jdir = WORK / mol / f"{control}_{medium}"
                jdir.mkdir(parents=True, exist_ok=True)
                # copy geometry and point charge file
                (jdir / "geom.xyz").write_text(
                    "\n".join([str(len(geom_syms)), f"{mol} {control} {medium}"] +
                              [f"{s:2s} {x: .10f} {y: .10f} {z: .10f}"
                               for s, (x, y, z) in zip(geom_syms, geom_coords)]) + "\n",
                    encoding="utf-8")
                pc_line = ""
                if pc is not None:
                    (jdir / "pc.pc").write_text(pc.read_text(encoding="utf-8"), encoding="utf-8")
                    pc_line = '%pointcharges "pc.pc"\n'
                smd = "SMD(water)" if medium == "water" else ""
                inp = (f"! r2SCAN-3c TightSCF {smd}\n"
                       f"%maxcore 2000\n"
                       f"%pal nprocs 4 end\n"
                       f"%scf MaxIter 300 end\n"
                       f"{pc_line}"
                       f"* xyzfile {chg} {mult} geom.xyz\n")
                (jdir / "job.inp").write_text(inp, encoding="utf-8")
                out = jdir / "job.out"
                if args.force or not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore")):
                    with out.open("w", encoding="utf-8") as fh, (jdir / "job.err").open("w", encoding="utf-8") as eh:
                        subprocess.run([str(ORCA), "job.inp"], cwd=jdir, stdout=fh, stderr=eh)
                text = out.read_text(encoding="utf-8", errors="ignore") if out.exists() else ""
                parsed = parse_orca(text)
                parsed.update({
                    "molecule": mol, "control": control, "medium": medium,
                    "charge": chg, "multiplicity": mult,
                    "geometry": geom.name, "point_charge": pc.name if pc else "",
                    "job_dir": str(jdir.relative_to(REPO)),
                    "status": "ok" if "ORCA TERMINATED NORMALLY" in text else "failed",
                })
                rows.append(parsed)
                print(f"{mol:4s} {control:12s} {medium:5s} {parsed['status']:6s} "
                      f"HOMO={parsed['homo_ev']} LUMO={parsed['lumo_ev']} "
                      f"E={parsed['total_energy_eh']}", flush=True)
    fields = ["molecule", "control", "medium", "charge", "multiplicity",
              "geometry", "point_charge", "total_energy_eh", "homo_ev", "lumo_ev",
              "gap_ev", "alpha_homo_ev", "alpha_lumo_ev", "beta_homo_ev",
              "beta_lumo_ev", "core_mean_ev", "n_core", "status", "job_dir"]
    with (OUT / "wp2_orca_controls_raw.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {len(rows)} rows to {OUT / 'wp2_orca_controls_raw.csv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
