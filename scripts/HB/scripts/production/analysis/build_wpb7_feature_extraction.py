#!/usr/bin/env python3
"""WPB7 T1: extract existing electronic-structure / geometry / thermo information.

No new DFT.  For the 23 accepted states per slot (12 main + 11 extension) it
parses the ALREADY-PRESENT ORCA logs (main: accepted primary log_path; extension:
fetched pass2 logs under work/_p*_results/) and writes one row per (molecule,
state) with:

  * E_el  -- FINAL SINGLE POINT ENERGY (Eh)
  * G     -- Final Gibbs free energy (Eh)
  * thermal -- G - E_el (Eh), the thermochemical correction
  * HOMO/LUMO/gap (eV) from the last ORBITAL ENERGIES block
  * Li coordination geometry from the last CARTESIAN COORDINATES block:
    minimum Li..(O,N) distance, number of O/N within 2.6 A, closest donor symbol

These are exactly the "已有电子结构、几何及热化学信息" the WPB7 plan asks to
collect before any new calculation.
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
ENSEMBLE = (REPO / "outputs" / "physics_completion" / "ensembles"
            / "production_ensemble_structures.csv")
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")
MAIN = ["DMC", "EMC", "DEC", "EC", "PC", "DME", "DOL", "GBL", "SL", "DMSO", "AN", "TMP"]
EXT = ["ES", "PS", "HMDSO", "FEC", "VC", "EA", "TEGDME", "SN", "MA", "THTO", "DEE"]
LI_STATES = ("LiM_plus", "LiM_2plus")

_EL = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
_GB = re.compile(r"Final Gibbs free energy\s+\.\.\.\s+(-?\d+\.\d+)")
_ORB = re.compile(r"^\s*(\d+)\s+([0-9.]+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")
_ELEM = ("H", "Li", "C", "N", "O", "F", "Si", "S", "P")


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def accepted_main_logs() -> dict:
    out = {}
    for r in _read(ENSEMBLE):
        if r["status"] == "ready" and r["member_role"] == "primary":
            out[(r["name"], r["slot"])] = REPO / r["log_path"]
    return out


def ext_logs() -> dict:
    out = {}
    p0 = REPO / "work" / "_p0_results"
    p1 = REPO / "work" / "_p1_results"
    p2 = REPO / "work" / "_p2_results"
    p3 = REPO / "work" / "_p3_results"
    for m in ("ES", "PS", "HMDSO"):
        out[(m, "M")] = p0 / ("%s_M" % m) / "pass2" / "job.log"
        out[(m, "M_plus")] = p0 / ("%s_M_plus" % m) / "pass2" / "job.log"
        out[(m, "LiM_plus")] = p1 / ("%s_LiM_plus" % m) / "job.log"
        out[(m, "LiM_2plus")] = p1 / ("%s_LiM_2plus" % m) / "job.log"
    for m in ("FEC", "VC", "EA", "TEGDME"):
        for s in STATES:
            out[(m, s)] = p2 / ("%s_%s" % (m, s)) / "job.log"
    for m in ("SN", "MA", "THTO", "DEE"):
        for s in STATES:
            out[(m, s)] = p3 / ("%s_%s" % (m, s)) / "job.log"
    return out


def parse_orbitals(text: str) -> tuple:
    """(HOMO_eV, LUMO_eV) from the last ORBITAL ENERGIES block (first spin set)."""
    i = text.rfind("ORBITAL ENERGIES")
    if i < 0:
        return None, None
    lines = text[i:].splitlines()
    start = None
    for k, line in enumerate(lines):
        if "NO   OCC" in line:
            start = k + 1
            break
    if start is None:
        return None, None
    occ, virt = [], []
    for line in lines[start:]:
        m = _ORB.match(line)
        if not m:
            if not line.strip():
                continue
            break
        n, o, e_eh, e_ev = m.groups()
        (occ if float(o) > 0 else virt).append(float(e_ev))
    return (occ[-1] if occ else None), (virt[0] if virt else None)


def parse_geometry(text: str) -> list:
    i = text.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
    if i < 0:
        return []
    atoms = []
    for line in text[i:].splitlines()[1:]:
        parts = line.split()
        if len(parts) == 4 and parts[0] in _ELEM:
            try:
                atoms.append((parts[0], float(parts[1]), float(parts[2]),
                              float(parts[3])))
            except ValueError:
                break
        elif atoms:
            break
    return atoms


def li_coordination(atoms: list) -> dict:
    li = [a for a in atoms if a[0] == "Li"]
    donors = [a for a in atoms if a[0] in ("O", "N")]
    if not li or not donors:
        return {"Li_min_donor_A": None, "Li_n_donors_2p6": None,
                "Li_closest_donor": None, "n_Li": len(li)}
    lx, ly, lz = li[0][1], li[0][2], li[0][3]
    best = None
    nclose = 0
    for a in donors:
        d = ((a[1] - lx) ** 2 + (a[2] - ly) ** 2 + (a[3] - lz) ** 2) ** 0.5
        if d < 2.6:
            nclose += 1
        if best is None or d < best[0]:
            best = (d, a[0])
    return {"Li_min_donor_A": round(best[0], 4), "Li_n_donors_2p6": nclose,
            "Li_closest_donor": best[1], "n_Li": len(li)}


def parse_log(path: Path) -> dict:
    t = path.read_text(encoding="utf-8", errors="replace")
    e = _EL.findall(t)
    g = _GB.findall(t)
    homo, lumo = parse_orbitals(t)
    atoms = parse_geometry(t)
    lc = li_coordination(atoms)
    rec = {
        "E_el_eh": float(e[-1]) if e else None,
        "G_eh": float(g[-1]) if g else None,
        "HOMO_eV": homo, "LUMO_eV": lumo,
        "gap_eV": (round(lumo - homo, 6)
                   if (homo is not None and lumo is not None) else None),
        "n_atoms": len(atoms), **lc,
        "terminated": "ORCA TERMINATED NORMALLY" in t,
    }
    rec["thermal_eh"] = (round(rec["G_eh"] - rec["E_el_eh"], 8)
                         if (rec["G_eh"] is not None
                             and rec["E_el_eh"] is not None) else None)
    return rec


def main() -> int:
    logs = accepted_main_logs()
    logs.update(ext_logs())
    missing = []
    rows = []
    for m in MAIN + EXT:
        for s in STATES:
            p = logs.get((m, s))
            if p is None or not p.is_file():
                missing.append({"molecule": m, "state": s, "path": str(p)})
                continue
            rec = parse_log(p)
            rows.append({"molecule": m, "state": s,
                         "cohort": "main" if m in MAIN else "extension", **rec})
    OUT.mkdir(parents=True, exist_ok=True)
    cols = ["molecule", "state", "cohort", "E_el_eh", "G_eh", "thermal_eh",
            "HOMO_eV", "LUMO_eV", "gap_eV", "n_atoms", "n_Li",
            "Li_min_donor_A", "Li_n_donors_2p6", "Li_closest_donor",
            "terminated"]
    with (OUT / "electronic_features.csv").open("w", encoding="utf-8",
                                                newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows([{k: r.get(k, "") for k in cols} for r in rows])
    (OUT / "electronic_features_missing.json").write_text(
        json.dumps({"n_missing": len(missing), "missing": missing}, indent=2)
        + "\n", encoding="utf-8", newline="\n")
    print("rows=%d missing=%d -> %s" % (len(rows), len(missing),
                                        OUT / "electronic_features.csv"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
