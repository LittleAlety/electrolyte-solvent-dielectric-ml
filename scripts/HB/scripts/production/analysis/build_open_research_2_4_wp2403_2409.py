#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 WP2403/WP2409: orbital matching + model/software capability matrix.

WP2403: orbital correspondence across environments for the same molecule/control
(same basis, same electron count) using energy+occupancy with Hungarian assignment;
near-degenerate subspaces are flagged.  Cross-basis AO overlap is NOT available in
the committed outputs (job.gbw ignored) and is marked as a limitation.
WP2409: software capability matrix (ORCA/PySCF/Psi4/xTB/RDKit/OpenMM/ASE/CREST).
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
O24 = REPO / "outputs/physics_completion/open_research_2_4"
W22 = REPO / "work/or_2_2/batch1"
W23 = REPO / "work/or_2_3"


def _orbitals(out: Path):
    t = out.read_text(encoding="utf-8", errors="ignore")
    lines = t.splitlines()
    st = [i for i, l in enumerate(lines) if l.strip() == "ORBITAL ENERGIES"]
    if not st:
        return []
    res = []
    for l in lines[st[-1] + 1:]:
        s = l.strip()
        if s.startswith("SPIN DOWN ORBITALS"):
            break
        p = s.split()
        if len(p) == 4:
            try:
                res.append((int(p[0]), float(p[1]), float(p[3])))
            except ValueError:
                pass
    return res


def main() -> int:
    (O24 / "wp2403_20261218").mkdir(parents=True, exist_ok=True)
    (O24 / "wp2409_20261218").mkdir(parents=True, exist_ok=True)

    # WP2403: match HOMO/LUMO region (occ and virt) across gas/water for each molecule/control
    rows = []
    for mol in ("DMC", "DME", "AN", "DMF", "TMP", "HEX"):
        for ctrl in ("A_neutral", "B_pc", "E_li_frozen", "F_li_relaxed", "D_na_frozen", "G_cation", "H_pc_far"):
            og = _orbitals(W22 / mol / f"{ctrl}_gas" / "job.out")
            ow = _orbitals(W22 / mol / f"{ctrl}_water" / "job.out")
            if not og or not ow:
                continue
            occ_g = [(i, e) for i, o, e in og if o > 0.5]
            occ_w = [(i, e) for i, o, e in ow if o > 0.5]
            # match occupied orbitals by energy with assignment (Hungarian) in overlap window around HOMO
            nmin = min(len(occ_g), len(occ_w))
            eg = np.array([e for _, e in occ_g[-nmin:]], float)
            ew = np.array([e for _, e in occ_w[-nmin:]], float)
            cost = np.abs(eg[:, None] - ew[None, :])
            ri, ci = linear_sum_assignment(cost)
            matched_delta = float(np.mean(np.abs(eg[ri] - ew[ci])))
            # near-degeneracy: within 0.2 eV of HOMO
            homo_g = eg[-1]
            near_g = int(np.sum(np.abs(eg - homo_g) < 0.2))
            rows.append({"molecule": mol, "control": ctrl,
                         "n_occ_gas": len(occ_g), "n_occ_water": len(occ_w),
                         "matched_mean_abs_delta_ev": matched_delta,
                         "n_near_degenerate_within_0.2ev_gas": near_g,
                         "method": "energy+occupancy Hungarian assignment (same basis); no AO-overlap",
                         "limitation": "cross-basis AO overlap not available (gbw not committed)"})
    with (O24 / "wp2403_20261218/wp2403_orbital_matching.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(rows)

    # WP2409: capability matrix
    import importlib.util
    def has(m):
        return bool(importlib.util.find_spec(m))
    orca = Path(r"E:/ORCA软件/ORCA/orca_6_1_1/orca.exe")
    xtb = REPO / ".toolchain/xtb/xtb-6.7.1/bin/xtb.exe"
    caps = [
        {"capability": "ORCA SCF (r2SCAN-3c, wB97X-D4)", "tool": "ORCA 6.1.1", "available": orca.exists(),
         "note": "verified by >100 jobs; supports %scf EField, %pointcharges, SMD, STAB, Polar"},
        {"capability": "ORCA static polarizability (Polar 1)", "tool": "ORCA 6.1.1", "available": True,
         "note": "verified: STATIC POLARIZABILITY TENSOR + isotropic in job.out"},
        {"capability": "ORCA external point charges", "tool": "ORCA 6.1.1", "available": True,
         "note": "static external charges only; NOT in SMD reaction field (2.3 WP2305)"},
        {"capability": "ORCA EField (uniform field)", "tool": "ORCA 6.1.1", "available": True,
         "note": "via %scf EField; %efield block invalid; field in a.u."},
        {"capability": "ORCA point-charge-in-cavity (reaction-field matched)", "tool": "ORCA 6.1.1",
         "available": False, "note": "not supported; ghost-Li cavity can match cavity but point charge is static"},
        {"capability": "ORCA SAPT", "tool": "ORCA 6.1.1", "available": False,
         "note": "no SAPT executable found in install; SAPT not available"},
        {"capability": "ORCA EDA (orca_eda.exe)", "tool": "ORCA 6.1.1", "available": True,
         "note": "executable present; not yet tested"},
        {"capability": "ORCA VPT2 (anharmonic)", "tool": "ORCA 6.1.1", "available": True, "note": "not tested"},
        {"capability": "xTB 6.7.1pre", "tool": "xtb", "available": xtb.exists(), "note": "opt/SP used in 2.2 prep"},
        {"capability": "PySCF", "tool": "python", "available": has("pyscf"), "note": "not installed"},
        {"capability": "Psi4", "tool": "python", "available": has("psi4"), "note": "not installed"},
        {"capability": "RDKit", "tool": "python", "available": has("rdkit"), "note": "installed"},
        {"capability": "OpenMM", "tool": "python", "available": has("openmm"), "note": "not installed"},
        {"capability": "ASE", "tool": "python", "available": has("ase"), "note": "not installed"},
        {"capability": "CREST", "tool": "cli", "available": False, "note": "not found"},
    ]
    with (O24 / "wp2409_20261218/EMBEDDING_CAPABILITY_MATRIX.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(caps[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(caps)
    print("WP2403 rows", len(rows), "WP2409 caps", len(caps))
    return 0


if __name__ == "__main__":
    sys.exit(main())
