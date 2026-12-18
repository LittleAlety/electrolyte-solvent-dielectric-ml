#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2412: K+ ion specificity at the same geometry/position as Li+.

Recomputes the K+ summary from the four K+ single points (DMC/DME, gas/water,
r2SCAN-3c TightSCF) that sit at the same Li+ position as 2.2 E_li_frozen.
If a job is missing it is (re)prepared from the 2.2 neutral geometry + li_pos.json.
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
BASE = REPO / "work/or_2_4/wp2412"
OUT = REPO / "outputs/physics_completion/open_research_2_4/wp2412_20261218"
ORCA = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
MOLS = ("DMC", "DME")
MEDIA = ("gas", "water")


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
        neutral = (REPO / f"work/or_2_2/batch1/{mol}/neutral.xyz").read_text(encoding="utf-8")
        pos = json.loads((REPO / f"work/or_2_2/batch1/{mol}/li_pos.json").read_text(encoding="utf-8"))["pos"]
        lines = neutral.splitlines()
        n = int(lines[0].strip())
        body = lines[2:2 + n]
        for med in MEDIA:
            d = BASE / f"{mol}_{med}"
            d.mkdir(parents=True, exist_ok=True)
            if not (d / "geom.xyz").exists():
                g = f"{n + 1}\n{mol} K\n" + "\n".join(body)
                g += f"\nK {pos[0]:.10f} {pos[1]:.10f} {pos[2]:.10f}\n"
                (d / "geom.xyz").write_text(g, encoding="utf-8")
            smd = " SMD(water)" if med == "water" else ""
            inp = d / "job.inp"
            if not inp.exists():
                inp.write_text(
                    f"! r2SCAN-3c TightSCF{smd}\n%maxcore 2000\n%pal nprocs 4 end\n"
                    f"* xyzfile 1 1 geom.xyz\n", encoding="utf-8")
            out = d / "job.out"
            if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(encoding="utf-8", errors="ignore")):
                with out.open("w", encoding="utf-8") as fh:
                    subprocess.run([str(ORCA), "job.inp"], cwd=str(d), stdout=fh, stderr=subprocess.DEVNULL)
            orbs = _orbitals(out)
            occ = [e for _, o, e in orbs if o > 0.5]
            deep = [e for e in occ if e < -200.0]
            rows.append({
                "molecule": mol, "ion": "K",
                "medium": med,
                "homo_ev": max(occ) if occ else None,
                "core_med_ev": float(np.median(deep)) if deep else None,
                "n_occ": len(occ),
                "job_dir": str(d.relative_to(REPO)),
            })
    table = {(r["molecule"], r["medium"]): r for r in rows}
    summary = []
    for mol in MOLS:
        gas, wat = table[(mol, "gas")], table[(mol, "water")]
        summary.append({
            "molecule": mol, "ion": "K",
            "gas_homo": gas["homo_ev"], "water_homo": wat["homo_ev"],
            "dHOMO": wat["homo_ev"] - gas["homo_ev"],
            "gas_core_med": gas["core_med_ev"], "water_core_med": wat["core_med_ev"],
            "dCore": wat["core_med_ev"] - gas["core_med_ev"],
        })
    with (OUT / "wp2412_K_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "ion", "gas_homo", "water_homo", "dHOMO",
                                           "gas_core_med", "water_core_med", "dCore"],
                           lineterminator="\n")
        w.writeheader(); w.writerows(summary)
    print("WP2412 K OK", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
