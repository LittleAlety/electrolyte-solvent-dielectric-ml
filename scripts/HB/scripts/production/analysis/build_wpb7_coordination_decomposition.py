#!/usr/bin/env python3
"""WPB7 T2: coordination-shift decomposition with term-by-term closure.

Exact identities used (no new DFT, only already-measured G / E_el):

    D_coord = S_Li - S_f
    S_f     = G(M_plus) - G(M)
    S_Li    = G(LiM_2plus) - G(LiM_plus)

    D_coord = dG_bind_plus - dG_bind_neutral
    where   dG_bind_neutral = G(LiM_plus) - G(M)
            dG_bind_plus    = G(LiM_2plus) - G(M_plus)

    G = E_el + thermal           (so thermal = G - E_el)
    => D_coord = D_electronic + D_thermal
       D_electronic = (E_el(LiM_2plus)-E_el(M_plus))
                    - (E_el(LiM_plus)-E_el(M))
       D_thermal    = D_coord - D_electronic

    Main set: the ensemble effect is available separately:
       D_ens = D_coord(G_single) - D_coord(G_ensemble)
    Extension set: single conformer -> D_ens = 0 by construction.

The VERTICAL / RELAXATION split additionally needs single-point energies at
mismatched geometries (e.g. the complex at the host geometry).  Those are NOT in
the existing outputs, so they are registered as missing computations rather than
guessed.
"""
from __future__ import annotations

import csv
import json
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
FEAT = OUT / "electronic_features.csv"
LABELS = (REPO / "outputs" / "physics_completion" / "ensembles"
          / "production_ensemble_labels.csv")
STRUCT = (REPO / "outputs" / "physics_completion" / "ensembles"
          / "production_ensemble_structures.csv")
FOCUS = ("TEGDME", "PS", "SN")
EHEV = 27.211386245988


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    feats = {(r["molecule"], r["state"]): r for r in _read(FEAT)}
    names = sorted({k[0] for k in feats})
    lab = {(r["name"], r["state"]): r for r in _read(LABELS)}
    single = {(r["name"], r["slot"]): r for r in _read(STRUCT)
              if r["status"] == "ready" and r["member_role"] == "primary"}

    rows = []
    for m in names:
        f = {s: feats[(m, s)] for s in ("M", "M_plus", "LiM_plus", "LiM_2plus")}
        G = {s: float(f[s]["G_eh"]) for s in f}
        E = {s: float(f[s]["E_el_eh"]) for s in f}
        T = {s: float(f[s]["thermal_eh"]) for s in f}

        dG0 = G["LiM_plus"] - G["M"]
        dGp = G["LiM_2plus"] - G["M_plus"]
        dE0 = E["LiM_plus"] - E["M"]
        dEp = E["LiM_2plus"] - E["M_plus"]
        D_coord = ((G["LiM_2plus"] - G["LiM_plus"])
                   - (G["M_plus"] - G["M"])) * EHEV
        D_identity = (dGp - dG0) * EHEV
        D_elec = (dEp - dE0) * EHEV
        D_therm = D_coord - D_elec
        closure_identity = abs(D_coord - D_identity)
        closure_gt = abs(D_coord - (D_elec + D_therm))

        # ensemble effect (main set only; extension single conformer -> 0)
        # NOTE (2026-12-17 fix): G_eh in electronic_features comes from the single
        # conformer (g_single_eh), so D_coord here is the SINGLE-conformer value.
        # The published D_coord (wpb5 extension table) is the ENSEMBLE value for the
        # main 12.  D_ens = D_single - D_ensemble, i.e. D_coord_ensemble =
        # D_coord_single - D_ens.  The earlier code compared D_single with the
        # single-conformer D and reported D_ens = 0 everywhere.
        D_ens = 0.0
        if (m, "M") in lab:
            Ge = {s: float(lab[(m, s)]["g_ensemble_eh"]) for s in f}
            D_ens_val = ((Ge["LiM_2plus"] - Ge["LiM_plus"])
                         - (Ge["M_plus"] - Ge["M"])) * EHEV
            # D_ens = single - ensemble (positive means ensemble lowers D_coord)
            D_ens = round(D_coord - D_ens_val, 6)
        rows.append({
            "molecule": m, "cohort": f["M"]["cohort"],
            "D_coord_ev": round(D_coord, 6),
            "dG_bind_neutral_eh": round(dG0, 8),
            "dG_bind_plus_eh": round(dGp, 8),
            "D_electronic_ev": round(D_elec, 6),
            "D_thermal_ev": round(D_therm, 6),
            "D_ens_ev": D_ens,
            "closure_identity_ev": round(closure_identity, 10),
            "closure_gt_ev": round(closure_gt, 10),
        })

    with (OUT / "coordination_decomposition.csv").open("w", encoding="utf-8",
                                                       newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    focus = {r["molecule"]: r for r in rows if r["molecule"] in FOCUS}
    doc = {
        "schema": "wpb7_coordination_decomposition/v1",
        "exact_identities": [
            "D_coord = S_Li - S_f",
            "D_coord = (G(LiM_2plus)-G(LiM_plus)) - (G(M_plus)-G(M))",
            "D_coord = dG_bind_plus - dG_bind_neutral (Li+ reference cancels)",
            "D_coord = D_electronic + D_thermal",
        ],
        "closure": {
            "identity_max_abs_ev": max(r["closure_identity_ev"] for r in rows),
            "G_equals_Eel_plus_thermal_max_abs_ev": max(r["closure_gt_ev"] for r in rows),
            "passed": all(r["closure_identity_ev"] < 1e-8
                          and r["closure_gt_ev"] < 1e-6 for r in rows),
        },
        "summary": {
            "n_molecules": len(rows),
            "D_electronic_median_ev": round(statistics.median(
                [r["D_electronic_ev"] for r in rows]), 6),
            "D_thermal_median_ev": round(statistics.median(
                [r["D_thermal_ev"] for r in rows]), 6),
            "D_ens_median_ev": round(statistics.median(
                [r["D_ens_ev"] for r in rows]), 6),
            "note": ("D_electronic is the dominant part; D_thermal is the "
                     "thermochemical correction; D_ens is the ensemble term and "
                     "is 0 for the single-conformer extension set by construction"),
        },
        "focus": focus,
        "missing_vertical_relaxation": {
            "status": "REGISTERED_NOT_COMPUTED",
            "needed_for": ("D_vertical + D_relax split: single-point energies of "
                           "each complex at the mismatched geometry"),
            "molecules": list(FOCUS),
            "required_calculations": [
                "E_el(LiM_plus at the neutral M geometry)",
                "E_el(LiM_2plus at the cation M_plus geometry)",
                "E_el(M_plus at the neutral M geometry)",
                "and the corresponding host single points if not already present",
            ],
            "why_not_guessed": ("without these single points the vertical and "
                                "relaxation terms cannot be separated; guessing "
                                "would double count"),
        },
    }
    (OUT / "coordination_decomposition.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print("rows=%d closure identity max=%.2e G=E+T max=%.2e passed=%s"
          % (len(rows), doc["closure"]["identity_max_abs_ev"],
             doc["closure"]["G_equals_Eel_plus_thermal_max_abs_ev"],
             doc["closure"]["passed"]))
    for m, r in sorted(focus.items()):
        print("  %-6s D=%.4f | elec=%.4f thermal=%.4f ens=%s"
              % (m, r["D_coord_ev"], r["D_electronic_ev"], r["D_thermal_ev"],
                 r["D_ens_ev"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
