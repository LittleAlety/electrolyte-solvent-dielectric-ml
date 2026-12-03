#!/usr/bin/env python
"""B772-02: ORCA r2SCAN-3c post-processing for corrected ion pairs.

When the preflight / Stage-B jobs return, each job.out must be turned into
descriptors the same way every time. This module is that single code path, so a
parser difference cannot masquerade as a chemistry difference. It is written and
TESTED NOW on the ORCA 6.1.1 outputs already on disk, so the moment results land
there is no tooling risk.

Extracts per job:
  * final single-point energy (last occurrence) [Hartree]
  * dipole magnitude and components [Debye]
  * isotropic polarizability [a.u.]
  * optimisation converged? terminated normally?
  * final Cartesian geometry (last ANGSTROEM block)
  * source-graph bond integrity: for every initial bonded pair (from the input
    geom.xyz adjacency within covalent-radii tolerance), does the final distance
    stay within the allowed band? If not, the output is chemically invalid.

Also provided: interaction / deformation energy from an ion-pair plus its two
frozen monomer energies (once those monomer jobs exist):
  E_int = E_AB - E_A - E_B           (monomers at the pair's frozen geometry)
  E_def = sum_j [ E_j(pair geometry) - E_j(optimised) ]
These are NOT_TESTABLE until monomer jobs run; the functions are ready and their
preconditions are documented rather than faked.

CLI:
  python scripts/b772_multiconformer_orca/postprocess_orca.py --scan DIR
prints a table and a JSON summary; used as a library by later stages.
"""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path

BOHR = 0.529177210903
AU_TO_DEBYE = 2.541746473
COVALENT = {
    "H": 0.31,
    "B": 0.84,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "P": 1.07,
    "S": 1.05,
    "Cl": 1.02,
    "Br": 1.20,
    "I": 1.39,
}
BOND_TOL = 1.30  # a source-graph bond may stretch to 1.30 x (r_i + r_j)
ENERGY_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
DIPOLE_RE = re.compile(r"Total Dipole Moment\s*:\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")
DIPOLE_MAGNITUDE_RE = re.compile(r"Magnitude \(Debye\)\s*:\s*([-+0-9.eEdD]+)")
ALPHA_RE = re.compile(r"Isotropic polarizability\s*:\s*(-?\d+\.\d+)")


def read_geom_xyz(path: Path) -> list[tuple[str, float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[0].split()[0])
    atoms = []
    for ln in lines[2 : 2 + n]:
        parts = ln.split()
        if len(parts) >= 4:
            atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
    return atoms


def final_cartesian(out_text: str) -> list[tuple[str, float, float, float]] | None:
    """Last CARTESIAN COORDINATES (ANGSTROEM) block = final geometry."""
    blocks = re.findall(
        r"CARTESIAN COORDINATES \(ANGSTROEM\)(.*?)(?:\n\s*\n|CARTESIAN COORDINATES \(A\.U\.\))",
        out_text,
        flags=re.DOTALL,
    )
    if not blocks:
        return None
    atoms = []
    for ln in blocks[-1].splitlines():
        parts = ln.split()
        if len(parts) == 4 and parts[0][0].isalpha():
            try:
                atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError:
                continue
    return atoms or None


def dist(a, b):
    return math.sqrt((a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2)


def source_bonds(init_atoms):
    """Adjacency of the INPUT geometry: pairs within 1.3 x covalent-radii sum."""
    bonds = []
    for i in range(len(init_atoms)):
        for j in range(i + 1, len(init_atoms)):
            ei, ej = init_atoms[i][0], init_atoms[j][0]
            if ei not in COVALENT or ej not in COVALENT:
                continue
            rsum = COVALENT[ei] + COVALENT[ej]
            d = dist(init_atoms[i], init_atoms[j])
            if d <= 1.3 * rsum:
                bonds.append((i, j, ei, ej, d, rsum))
    return bonds


def bond_integrity(init_atoms, final_atoms):
    """Count how many input bonds break in the final geometry."""
    if not final_atoms or len(final_atoms) != len(init_atoms):
        return {"checked": False, "n_broken": None, "examples": []}
    bonds = source_bonds(init_atoms)
    broken = []
    for i, j, ei, ej, d0, rsum in bonds:
        d1 = dist(final_atoms[i], final_atoms[j])
        if d1 > BOND_TOL * rsum:
            broken.append(
                {
                    "i": i + 1,
                    "j": j + 1,
                    "elements": f"{ei}-{ej}",
                    "initial": round(d0, 3),
                    "final": round(d1, 3),
                }
            )
    return {
        "checked": True,
        "n_source_bonds": len(bonds),
        "n_broken": len(broken),
        "examples": sorted(broken, key=lambda b: -b["final"])[:5],
    }


def parse_output(job_out: Path, geom_in: Path | None = None) -> dict:
    text = job_out.read_text(encoding="utf-8", errors="replace")
    energies = ENERGY_RE.findall(text)
    dipole = DIPOLE_RE.findall(text)
    alpha = ALPHA_RE.findall(text)
    magnitude = DIPOLE_MAGNITUDE_RE.findall(text)
    components_au = [float(x) for x in dipole[-1]] if dipole else None
    components_D = (
        [value * AU_TO_DEBYE for value in components_au] if components_au is not None else None
    )
    converted_magnitude = (
        math.sqrt(sum(value**2 for value in components_D)) if components_D is not None else None
    )
    reported_magnitude = (
        float(magnitude[-1].replace("D", "E").replace("d", "e")) if magnitude else None
    )
    res = {
        "job_out": str(job_out),
        "energy_hartree": float(energies[-1]) if energies else None,
        "n_scf_energies": len(energies),
        "terminated_normally": "ORCA TERMINATED NORMALLY" in text,
        "optimization_converged": "THE OPTIMIZATION HAS CONVERGED" in text,
        "dipole_components_au": components_au,
        "dipole_components_D": components_D,
        "dipole_magnitude_D": (
            reported_magnitude if reported_magnitude is not None else converted_magnitude
        ),
        "dipole_conversion_reference": "2.541746473 D/a.u.; printed ORCA magnitude retained",
        # ORCA 6.1.1 prints Debye with a legacy conversion factor near 2.541798.
        "dipole_unit_consistent": (
            math.isclose(reported_magnitude, converted_magnitude, abs_tol=1e-5, rel_tol=3e-5)
            if reported_magnitude is not None and converted_magnitude is not None
            else None
        ),
        "alpha_iso_au": float(alpha[-1]) if alpha else None,
    }
    if geom_in and geom_in.exists():
        init = read_geom_xyz(geom_in)
        final = final_cartesian(text)
        res["bond_integrity"] = bond_integrity(init, final)
        res["n_atoms"] = len(init)
    return res


def interaction_energy(e_ab, e_a_frozen, e_b_frozen):
    """E_int = E_AB - E_A - E_B, all at the PAIR geometry (monomers frozen).

    Requires the two monomer single-point energies evaluated at the pair geometry.
    Returns None if any input is missing -- callers must treat that as NOT_TESTABLE.
    """
    if None in (e_ab, e_a_frozen, e_b_frozen):
        return None
    return e_ab - e_a_frozen - e_b_frozen


def deformation_energy(e_a_pair, e_a_opt, e_b_pair, e_b_opt):
    """E_def = sum_j [E_j(pair geom) - E_j(optimised)]."""
    if None in (e_a_pair, e_a_opt, e_b_pair, e_b_opt):
        return None
    return (e_a_pair - e_a_opt) + (e_b_pair - e_b_opt)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", required=True, help="dir with <run>/job.out and <run>/geom.xyz")
    args = ap.parse_args()
    root = Path(args.scan)
    rows = []
    for d in sorted(root.iterdir()):
        if not d.is_dir():
            continue
        job_out = d / "job.out"
        if not job_out.exists():
            continue
        geom = d / "geom.xyz"
        r = parse_output(job_out, geom if geom.exists() else None)
        rows.append(r)
    print(json.dumps(rows, ensure_ascii=False, indent=2))
    ok = [r for r in rows if r["terminated_normally"] and r["optimization_converged"]]
    valid = [r for r in ok if r.get("bond_integrity", {}).get("n_broken") == 0]
    print(
        f"\nscanned={len(rows)} terminated+converged={len(ok)} chemically_valid={len(valid)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
