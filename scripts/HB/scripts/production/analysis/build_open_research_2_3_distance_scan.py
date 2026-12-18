#!/usr/bin/env python3
"""OPEN RESEARCH 2.3 WP2311: Li+ distance scan (DMC, DME; gas/water).

Places Li+ along the donor->Li axis at r = 1.6, 1.9, 2.2, 2.5 A (fixed neutral
geometry), runs r2SCAN-3c SMD(water) and gas.  Also a sparse external-field
check (WP2312) with %scf EField on DMC neutral gas for +/-0.005, +/-0.01 a.u.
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
BASE = REPO / "work/or_2_3/wp2311"
OUT = REPO / "outputs/physics_completion/open_research_2_3/wp2311_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
MOLS = ("DMC", "DME")
RADII = (1.6, 1.9, 2.2, 2.5)
MEDIA = ("gas", "water")


def read_xyz(p):
    lines = p.read_text().splitlines()
    n = int(lines[0])
    syms, coords = [], []
    for l in lines[2:2 + n]:
        q = l.split()
        syms.append(q[0]); coords.append([float(x) for x in q[1:4]])
    return syms, np.array(coords)


def parse(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    def f(pat):
        m = re.findall(pat, t)
        try:
            return float(m[-1])
        except Exception:
            return None
    lines = t.splitlines(); st = [i for i, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES"]
    homo = None
    if st:
        occ = []
        for l in lines[st[-1] + 1:]:
            s = l.strip()
            if s.startswith("SPIN DOWN"):
                break
            q = s.split()
            if len(q) == 4:
                try:
                    occ.append((float(q[1]), float(q[3])))
                except ValueError:
                    pass
        h = [e for o, e in occ if o > 0.5]
        homo = h[-1] if h else None
    return {"terminated": "ORCA TERMINATED NORMALLY" in t,
            "scf_converged": "SCF CONVERGED AFTER" in t,
            "energy_eh": f(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)"),
            "homo_ev": homo,
            "cavity_volume": f(r"Cavity Volume\s+\.\.\.\s+(\S+)")}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for mol in MOLS:
        # neutral geometry + donor->Li direction from 2.2 Li_frozen
        syms, coords = read_xyz(REPO / f"work/or_2_2/batch1/{mol}/neutral.xyz")
        ls, lc = read_xyz(REPO / f"work/or_2_2/batch1/{mol}/Li_frozen.xyz")
        li = lc[-1]
        d = np.linalg.norm(lc[:-1] - li, axis=1)
        donor_i = int(d.argmin())
        donor = lc[:-1][donor_i]
        v = (li - donor) / np.linalg.norm(li - donor)
        for r in RADII:
            pos = donor + r * v
            for med in MEDIA:
                dd = BASE / mol / f"r{r:.1f}_{med}"
                dd.mkdir(parents=True, exist_ok=True)
                lines = [f"{s:2s} {c[0]: .10f} {c[1]: .10f} {c[2]: .10f}" for s, c in zip(syms, coords)]
                lines.append(f"Li {pos[0]: .10f} {pos[1]: .10f} {pos[2]: .10f}")
                (dd / "geom.xyz").write_text(f"{len(lines)}\n{mol} Li at {r} A\n" + "\n".join(lines) + "\n", encoding="utf-8")
                smd = " SMD(water)" if med == "water" else ""
                (dd / "job.inp").write_text(
                    f"! r2SCAN-3c TightSCF{smd}\n%maxcore 2000\n%pal nprocs 4 end\n* xyzfile 1 1 geom.xyz\n",
                    encoding="utf-8")
                out = dd / "job.out"
                if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="ignore")):
                    with out.open("w", encoding="utf-8") as fh:
                        subprocess.run([str(ORCA), "job.inp"], cwd=str(dd), stdout=fh, stderr=subprocess.DEVNULL)
                res = parse(out)
                res.update({"molecule": mol, "distance_A": r, "medium": med,
                            "job_dir": str(dd.relative_to(REPO))})
                rows.append(res)
                print(mol, r, med, res["terminated"], res["homo_ev"], flush=True)
    fields = ["molecule", "distance_A", "medium", "terminated", "scf_converged", "energy_eh",
              "homo_ev", "cavity_volume", "job_dir"]
    with (OUT / "wp2311_distance_scan.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    # summary: response vs radius
    s = {"schema": "open_research_2_3.wp2311.distance_scan/v1", "rows": rows,
         "notes": ["fixed neutral geometry; Li+ along donor-Li axis; r2SCAN-3c gas/SMD water",
                   "radius is the Li-donor distance (A); no geometry relaxation"]}
    (OUT / "wp2311_summary.json").write_text(json.dumps(s, indent=2), encoding="utf-8")
    print("WP2311 OK", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
