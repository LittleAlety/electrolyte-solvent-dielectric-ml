#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2421-WP2425: polarizability tensor panel and 3D finite-field response."""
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
BASE = REPO / "work/or_2_4/wp2423"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2423_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
MOLS = ("DMC", "DME", "AN", "DMF", "TMP", "HEX")
MEDIA = ("gas", "water")


def parse(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    res = {"terminated": "ORCA TERMINATED NORMALLY" in t,
           "scf_converged": "SCF CONVERGED AFTER" in t}
    m = re.search(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)", t)
    res["dipole_D"] = float(m.group(1)) if m else None
    i = t.find("STATIC POLARIZABILITY TENSOR")
    if i >= 0:
        block = t[i:i + 3000]
        # raw cartesian tensor block: find "The raw cartesian tensor (atomic units):"
        j = block.find("The raw cartesian tensor (atomic units):")
        if j >= 0:
            lines = block[j:].splitlines()[1:4]
            vals = []
            for l in lines:
                nums = re.findall(r"-?\d+\.\d+", l)
                if len(nums) == 3:
                    vals.extend(float(x) for x in nums)
            if len(vals) == 9:
                res["alpha_raw_au"] = vals
                A = np.array(vals).reshape(3, 3)
                res["alpha_sym_au"] = ((A + A.T) / 2).reshape(-1).tolist()
        k = block.find("Isotropic polarizability")
        if k >= 0:
            mm = re.search(r"Isotropic polarizability\s*:\s*(-?\d+\.\d+)", block[k:])
            if mm:
                res["alpha_iso_au"] = float(mm.group(1))
        # eigenvalues
        k2 = block.find("diagonalized tensor")
        if k2 >= 0:
            line = block[k2:].splitlines()[1]
            nums = re.findall(r"-?\d+\.\d+", line)
            res["alpha_eig_au"] = [float(x) for x in nums[:3]]
    return res


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in MOLS:
        geom = REPO / f"work/or_2_2/batch1/{mol}/neutral.xyz"
        for med in MEDIA:
            d = BASE / mol / med
            d.mkdir(parents=True, exist_ok=True)
            (d / "geom.xyz").write_text(geom.read_text(encoding="utf-8"), encoding="utf-8")
            smd = " SMD(water)" if med == "water" else ""
            (d / "job.inp").write_text(
                f"! r2SCAN-3c TightSCF{smd}\n%maxcore 2000\n%pal nprocs 4 end\n"
                f"%elprop Polar 1 end\n* xyzfile 0 1 geom.xyz\n", encoding="utf-8")
            out = d / "job.out"
            if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore")):
                with out.open("w", encoding="utf-8") as fh:
                    subprocess.run([str(ORCA), "job.inp"], cwd=str(d), stdout=fh, stderr=subprocess.DEVNULL)
            r = parse(out)
            r.update({"molecule": mol, "medium": med, "job_dir": str(d.relative_to(REPO))})
            rows.append(r)
            print(mol, med, r["terminated"], r.get("alpha_iso_au"), r.get("alpha_eig_au"), flush=True)

    # summary table
    fields = ["molecule", "medium", "terminated", "scf_converged", "dipole_D",
              "alpha_iso_au", "alpha_eig_au", "alpha_raw_au", "alpha_sym_au", "job_dir"]
    with (OUT / "wp2423_polarizability_panel.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    # anisotropy (from eigenvalues)
    for r in rows:
        e = r.get("alpha_eig_au")
        if e and len(e) == 3:
            a = np.array(e)
            iso = a.mean()
            aniso = float(((a[0]-a[1])**2 + (a[1]-a[2])**2 + (a[2]-a[0])**2) / 2) ** 0.5
            r["anisotropy_au"] = aniso
            r["anisotropy_ratio"] = aniso / iso if iso else None
    with (OUT / "wp2425_polarizability_anisotropy.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "medium", "alpha_iso_au", "alpha_eig_au",
                                           "anisotropy_au", "anisotropy_ratio", "dipole_D"],
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows([r for r in rows if "anisotropy_au" in r])
    # root deliverable: full tensor panel (canonical layout)
    root_rows = []
    for r in rows:
        e, sym = r.get("alpha_eig_au"), r.get("alpha_sym_au")
        if not e or not sym or "anisotropy_au" not in r:
            continue
        root_rows.append({
            "molecule": r["molecule"], "medium": r["medium"],
            "alpha_iso_au": r.get("alpha_iso_au"),
            "alpha_eig_1_au": e[0], "alpha_eig_2_au": e[1], "alpha_eig_3_au": e[2],
            "anisotropy_au": r["anisotropy_au"], "anisotropy_ratio": r["anisotropy_ratio"],
            "alpha_xx_au": sym[0], "alpha_yy_au": sym[4], "alpha_zz_au": sym[8],
            "alpha_xy_au": sym[1], "alpha_xz_au": sym[2], "alpha_yz_au": sym[5],
            "dipole_D": r.get("dipole_D"), "terminated": r["terminated"],
            "scf_converged": r["scf_converged"],
        })
    with (REPO / "POLARIZABILITY_TENSOR_PANEL.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(root_rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(root_rows)
    print("WP2423/2425 OK", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
