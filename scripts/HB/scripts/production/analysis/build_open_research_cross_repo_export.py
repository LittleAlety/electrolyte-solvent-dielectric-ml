#!/usr/bin/env python3
"""WP-A4: build the CROSS_REPO_EXPORT table (23 neutral solvents).

Reads the WP-A1 unified table + pool/metadata; writes cross_repo_export.csv with
identity, method, xTB dipole/alpha, S_f/S_Li/D_coord, Li coordination geometry,
quality flags and per-row usage boundaries.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
PC = REPO / "outputs" / "physics_completion"
OUT = PC / "open_research" / "wp_a1_20261217"
UNIFIED = OUT / "unified_physical_response.csv"
EXPORT = OUT / "cross_repo_export.csv"
POOL = PC / "candidates" / "wp2_p0_pool.csv"
CHEAP = PC / "candidates" / "wp2_cheap_pool.csv"
BOUNDARY = ("gas-phase/SMD-ACN isolated-molecule quantities; NOT a liquid-phase "
            "solvation free energy; NOT an electrochemical window")


def _read(p):
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    rows = _read(UNIFIED)
    pool = {r["name"]: r for r in _read(POOL)}
    cheap = {r["name"]: r for r in _read(CHEAP)}
    out = []
    for r in rows:
        n = r["molecule"]
        p, c = pool.get(n, {}), cheap.get(n, {})
        out.append({
            "molecule": n, "family": r["family"], "cohort": r["cohort"],
            "smiles": p.get("smiles", "") or c.get("smiles", ""),
            "inchikey": c.get("inchikey", ""),
            "charge_neutral": 0, "multiplicity_neutral": 1,
            "method": "wB97X-D4/def2-TZVPD SMD(acetonitrile) AnFreq qRRHO (298.15 K)",
            "protocol_version": "v1.3",
            "dipole_debye_xtb": p.get("dipole_debye", ""),
            "polarizability_bohr3_xtb": p.get("aux_alpha_bohr3", ""),
            "S_f_ev": r["S_f_ev"], "S_Li_ev": r["S_Li_ev"],
            "D_coord_ev": r["D_coord_ev"],
            "S_f_kind": "ensemble" if r["ensemble_labeled"] == "yes" else "single_conformer",
            "dG_attach_neutral_ev": r["dG_attach_neutral_ev"],
            "dG_attach_cation_ev": r["dG_attach_cation_ev"],
            "Li_min_donor_plus_ang": r.get("Li_min_donor_LiM_plus_ang", ""),
            "Li_n_donors_plus": r.get("Li_n_donors_LiM_plus", ""),
            "Li_closest_donor_plus": r.get("Li_closest_donor_LiM_plus", ""),
            "Li_min_donor_2plus_ang": r.get("Li_min_donor_LiM_2plus_ang", ""),
            "Li_n_donors_2plus": r.get("Li_n_donors_LiM_2plus", ""),
            "Li_closest_donor_2plus": r.get("Li_closest_donor_LiM_2plus", ""),
            "ensemble_labeled": r["ensemble_labeled"],
            "method_band_ev": r.get("functional_effect_ev", ""),
            "D_ens_ev": r.get("D_ens_ev", ""),
            "usage_boundary": BOUNDARY,
        })
    with EXPORT.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print("wrote", EXPORT, len(out), "rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
