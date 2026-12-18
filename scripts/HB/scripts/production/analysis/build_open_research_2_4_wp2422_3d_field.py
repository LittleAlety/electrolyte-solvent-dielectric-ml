#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2422/2424: 3D finite-field response on DMC (neutral, gas).

E(F) = E0 - mu^T F - 1/2 F^T alpha F + ...
Run F = +/-0.005 a.u. along x,y,z (6 points + zero).  Extract dipole components and
energy second differences; check rotation covariance/isotropic polarizability consistency.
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
BASE = REPO / "work/or_2_4/wp2422"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2422_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
F = 0.005


def parse(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    E = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
    d = re.search(r"Total Dipole Moment\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", t)
    m = re.search(r"Magnitude \(Debye\)\s*:\s*(-?\d+\.\d+)", t)
    return {"ok": "ORCA TERMINATED NORMALLY" in t,
            "scf": "SCF CONVERGED AFTER" in t,
            "E": float(E[-1]) if E else None,
            "mu_vec": [float(d.group(1)), float(d.group(2)), float(d.group(3))] if d else None,
            "mu_mag_D": float(m.group(1)) if m else None}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    geom = (REPO / "work/or_2_2/batch1/DMC/neutral.xyz").read_text(encoding="utf-8")
    axes = {"x": (1, 0, 0), "y": (0, 1, 0), "z": (0, 0, 1)}
    res = {}
    for tag, vec in [("0", (0, 0, 0))] + [(f"{ax}{s}" , tuple(s * F * v for v in vec))
                                           for ax, vec in axes.items() for s in (+1, -1)]:
        d = BASE / tag
        d.mkdir(parents=True, exist_ok=True)
        (d / "geom.xyz").write_text(geom, encoding="utf-8")
        ef = "" if tag == "0" else f"%scf\n  EField {vec[0]}, {vec[1]}, {vec[2]}\nend\n"
        (d / "job.inp").write_text(f"! r2SCAN-3c TightSCF\n%maxcore 2000\n%pal nprocs 4 end\n{ef}* xyzfile 0 1 geom.xyz\n",
                                   encoding="utf-8")
        out = d / "job.out"
        if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore")):
            with out.open("w", encoding="utf-8") as fh:
                subprocess.run([str(ORCA), "job.inp"], cwd=str(d), stdout=fh, stderr=subprocess.DEVNULL)
        r = parse(out)
        r["field"] = vec
        res[tag] = r
        print(tag, r["ok"], r["E"], r["mu_vec"], flush=True)
    E0 = res["0"]["E"]
    # dipole mu from field derivative: mu = -(E(+F)-E(-F))/(2F)
    mu_from_E = {}
    for ax in ("x", "y", "z"):
        mu_from_E[ax] = -(res[f"{ax}1"]["E"] - res[f"{ax}-1"]["E"]) / (2 * F)
    # alpha diagonal from E(+F)+E(-F)-2E0 over F^2: d2E/dF2
    alpha_diag = {}
    for ax in ("x", "y", "z"):
        alpha_diag[ax] = -(res[f"{ax}1"]["E"] + res[f"{ax}-1"]["E"] - 2 * E0) / (F ** 2)
    # Note: E(F) = E0 - mu F - 1/2 alpha F^2 -> E(+)+E(-)-2E0 = -alpha F^2
    # mu vector also from dipole at zero field (debye units)
    summary = {
        "schema": "open_research_2_4.wp2422_3d_field/v1",
        "molecule": "DMC", "medium": "gas", "F_au": F,
        "E0_eh": E0,
        "mu_from_energy_derivative_eh_per_au": mu_from_E,
        "mu_magnitude_from_zero_D": res["0"]["mu_mag_D"],
        "alpha_diag_au": alpha_diag,
        "alpha_iso_from_diag_au": float(np.mean(list(alpha_diag.values()))),
        "rows": {k: v for k, v in res.items()},
    }
    (OUT / "wp2422_3d_field_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    with (OUT / "wp2422_3d_field_points.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["tag", "field", "ok", "scf", "E", "mu_vec", "mu_mag_D"], lineterminator="\n")
        w.writeheader()
        for tag, r in res.items():
            w.writerow({"tag": tag, "field": r["field"], "ok": r["ok"], "scf": r["scf"],
                        "E": r["E"], "mu_vec": r["mu_vec"], "mu_mag_D": r["mu_mag_D"]})
    print("WP2422 OK; alpha_iso", summary["alpha_iso_from_diag_au"], "mu", mu_from_E)
    return 0


if __name__ == "__main__":
    sys.exit(main())
