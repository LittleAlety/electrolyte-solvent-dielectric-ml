#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2433: first explicit first-shell test.

Builds Li+ . (solvent) . (H2O)2 clusters for DMC and DME from the 2.2 Li_relaxed
geometries (xTB GFN2 prep, as in 2.2), then runs r2SCAN-3c single points in gas
and SMD(water).  The gas->water HOMO/core shift of the explicit cluster tests
whether the continuum common shift survives when the first shell is explicit.
It does NOT claim a Li-specific mechanism and does NOT replace an explicit
solvent ensemble.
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
BASE = REPO / "work/or_2_4/wp2433"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2433_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
XTB = REPO / ".toolchain/xtb/xtb-6.7.1/bin/xtb.exe"
MOLS = ("DMC", "DME")


def _read_xyz(p: Path):
    lines = p.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    rows = [l.split() for l in lines[2:2 + n]]
    return [r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])


def _unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def _add_waters(elem, xyz):
    li = elem.index("Li")
    pos = xyz[li]
    # donor O = O atoms within 2.2 A of Li
    donors = [i for i, e in enumerate(elem) if e == "O" and np.linalg.norm(xyz[i] - pos) < 2.2]
    usum = sum((_unit(xyz[i] - pos) for i in donors), np.zeros(3))
    open_dir = _unit(-usum)
    # a perpendicular vector
    ref = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(ref, open_dir)) > 0.8:
        ref = np.array([0.0, 1.0, 0.0])
    p1 = _unit(np.cross(open_dir, ref))
    theta = np.deg2rad(55.0)
    alpha = np.deg2rad(52.25)
    out_e = list(elem)
    out_x = [r for r in xyz]
    for s in (1.0, -1.0):
        dw = _unit(np.cos(theta) * open_dir + s * np.sin(theta) * p1)
        opos = pos + 1.95 * dw
        u = _unit(opos - pos)
        q1 = _unit(np.cross(u, p1))
        out_e.append("O")
        out_x.append(opos)
        for s2 in (1.0, -1.0):
            v = _unit(np.cos(alpha) * u + s2 * np.sin(alpha) * q1)
            hpos = opos + 0.96 * v
            out_e.append("H")
            out_x.append(hpos)
    return out_e, np.array(out_x), donors


def _orbitals(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore").splitlines()
    starts = [i for i, l in enumerate(t) if l.strip() == "ORBITAL ENERGIES"]
    if not starts:
        return []
    res = []
    for l in t[starts[-1] + 1:]:
        s = l.strip()
        if s.startswith("SPIN DOWN"):
            break
        q = s.split()
        if len(q) == 4:
            try:
                res.append((int(q[0]), float(q[1]), float(q[3])))
            except ValueError:
                pass
    return res


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in MOLS:
        elem, xyz = _read_xyz(REPO / f"work/or_2_2/batch1/{mol}/Li_relaxed.xyz")
        e2, x2, donors = _add_waters(elem, xyz)
        d = BASE / f"{mol}_cluster"
        d.mkdir(parents=True, exist_ok=True)
        start = d / "start.xyz"
        start.write_text(f"{len(e2)}\n{mol} Li+ + 2 H2O start\n" + "\n".join(
            f"{e:<3s} {c[0]:16.10f} {c[1]:16.10f} {c[2]:16.10f}" for e, c in zip(e2, x2)) + "\n",
            encoding="utf-8")
        xtb_dir = d / "xtb"
        xtb_dir.mkdir(exist_ok=True)
        opt = xtb_dir / "xtbopt.xyz"
        if not opt.exists():
            (xtb_dir / "start.xyz").write_text(start.read_text(encoding="utf-8"), encoding="utf-8")
            with (xtb_dir / "xtb.log").open("w", encoding="utf-8") as fh:
                subprocess.run([str(XTB), "start.xyz", "--opt", "--gfn", "2", "--chrg", "1", "--uhf", "0"],
                               cwd=str(xtb_dir), stdout=fh, stderr=subprocess.STDOUT)
        if not opt.exists():
            rows.append({"molecule": mol, "medium": "gas", "xtb_ok": False})
            continue
        oe, ox = _read_xyz(opt)
        li = oe.index("Li")
        li_o = sorted(float(np.linalg.norm(ox[i] - ox[li])) for i, e in enumerate(oe) if e == "O")[:4]
        for med in ("gas", "water"):
            jd = d / med
            jd.mkdir(exist_ok=True)
            (jd / "geom.xyz").write_text(opt.read_text(encoding="utf-8"), encoding="utf-8")
            smd = " SMD(water)" if med == "water" else ""
            inp = jd / "job.inp"
            if not inp.exists():
                inp.write_text(f"! r2SCAN-3c TightSCF{smd}\n%maxcore 2000\n%pal nprocs 4 end\n"
                               f"* xyzfile 1 1 geom.xyz\n", encoding="utf-8")
            out = jd / "job.out"
            if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="ignore")):
                with out.open("w", encoding="utf-8") as fh:
                    subprocess.run([str(ORCA), "job.inp"], cwd=str(jd), stdout=fh, stderr=subprocess.DEVNULL)
            t = out.read_text(encoding="utf-8", errors="ignore")
            es = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
            orbs = _orbitals(out)
            occ = [e for _, o, e in orbs if o > 0.5]
            deep = [e for e in occ if e < -200.0]
            rows.append({
                "molecule": mol, "medium": med, "n_atoms": len(oe), "xtb_ok": True,
                "terminated": "ORCA TERMINATED NORMALLY" in t,
                "scf_converged": "SCF CONVERGED AFTER" in t,
                "energy_eh": float(es[-1]) if es else None,
                "homo_ev": max(occ) if occ else None,
                "core_med_ev": float(np.median(deep)) if deep else None,
                "n_occ": len(occ),
                "li_o_distances_A": ";".join(f"{x:.3f}" for x in li_o),
                "job_dir": str(jd.relative_to(REPO)),
            })
            print(mol, med, rows[-1]["terminated"], rows[-1]["homo_ev"], rows[-1]["core_med_ev"], flush=True)
    by = {(r["molecule"], r["medium"]): r for r in rows if r.get("terminated")}
    summary = []
    for mol in MOLS:
        g, w = by.get((mol, "gas")), by.get((mol, "water"))
        if g and w:
            summary.append({
                "molecule": mol,
                "gas_homo": g["homo_ev"], "water_homo": w["homo_ev"],
                "dHOMO_explicit_cluster": w["homo_ev"] - g["homo_ev"],
                "gas_core_med": g["core_med_ev"], "water_core_med": w["core_med_ev"],
                "dCore_explicit_cluster": w["core_med_ev"] - g["core_med_ev"],
                "n_atoms": g["n_atoms"], "li_o_distances_A": g["li_o_distances_A"],
            })
    with (OUT / "wp2433_explicit_cluster_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "gas_homo", "water_homo", "dHOMO_explicit_cluster",
                                           "gas_core_med", "water_core_med", "dCore_explicit_cluster",
                                           "n_atoms", "li_o_distances_A"], lineterminator="\n")
        w.writeheader(); w.writerows(summary)
    (OUT / "wp2433_explicit_cluster_rows.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print("WP2433 explicit OK", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
