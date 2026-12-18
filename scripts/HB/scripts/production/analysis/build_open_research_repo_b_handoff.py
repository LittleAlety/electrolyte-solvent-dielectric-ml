#!/usr/bin/env python3
"""WP-A4 second round: join Repo A's cross-repo export with Repo B's liquid data.

Zero new calculations.  Reads:
  A: outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv
  B: <REPO_B>/data/dielectric_v04.csv
     <REPO_B>/outputs/innovation/innov2/innov2_expanded_g_eff.csv
Writes a merged table plus the correlation summary (descriptive only).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a4_20261217"
A_EXPORT = (REPO / "outputs" / "physics_completion" / "open_research"
            / "wp_a1_20261217" / "cross_repo_export.csv")
REPO_B = Path(r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML")


def _f(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _read(p):
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    a = _read(A_EXPORT)
    b_die = {r["inchikey"]: r for r in _read(REPO_B / "data" / "dielectric_v04.csv")}
    b_gef = {r["inchikey"]: r for r in
             _read(REPO_B / "outputs" / "innovation" / "innov2"
                   / "innov2_expanded_g_eff.csv")}
    rows = []
    for r in a:
        d = b_die.get(r["inchikey"])
        if d is None:
            continue
        g = b_gef.get(r["inchikey"])
        rows.append({
            "molecule": r["molecule"], "family": r["family"],
            "inchikey": r["inchikey"], "cohort": r["cohort"],
            "S_f_ev": _f(r["S_f_ev"]), "S_Li_ev": _f(r["S_Li_ev"]),
            "D_coord_ev": _f(r["D_coord_ev"]), "S_f_kind": r["S_f_kind"],
            "xtb_dipole_debye": _f(r["dipole_debye_xtb"]),
            "xtb_alpha_bohr3": _f(r["polarizability_bohr3_xtb"]),
            "B_epsilon": _f(d.get("dielectric")), "B_T_K": _f(d.get("T_K")),
            "B_source_doi": d.get("source_doi", ""),
            "B_g_eff": _f(g.get("g_eff")) if g else None,
            "B_eps_inf": _f(g.get("eps_inf")) if g else None,
            "B_HBD": _f(g.get("HBD")) if g else None,
            "B_mu_dft": _f(g.get("mu_D_dft")) if g else None,
        })

    def corr(xs, ys):
        pairs = [(x, y) for x, y in zip(xs, ys)
                 if x is not None and y is not None]
        if len(pairs) < 4:
            return None, len(pairs)
        return (float(np.corrcoef([p[0] for p in pairs],
                                  [p[1] for p in pairs])[0, 1]), len(pairs))

    summary = {
        "schema": "open_research.wp_a4.repo_b_handoff/v1",
        "n_a_export": len(a),
        "n_joined_epsilon": len(rows),
        "n_joined_g_eff": sum(1 for r in rows if r["B_g_eff"] is not None),
        "not_in_b": [r["molecule"] for r in a if r["inchikey"] not in b_die],
        "corr_vs_B_epsilon": {},
        "corr_vs_B_g_eff": {},
        "caveats": [
            "these are descriptive correlations, not mechanisms",
            "S_f/D_coord are isolated-molecule SMD free energies; B's epsilon is a liquid property",
            "the 7 molecules that also carry B g_eff are all nonprotic and include low-dipole molecules whose g_eff is dominated by the inverse-dipole amplification",
        ],
    }
    for k in ("S_f_ev", "D_coord_ev", "xtb_dipole_debye", "xtb_alpha_bohr3"):
        c, n = corr([r[k] for r in rows], [r["B_epsilon"] for r in rows])
        summary["corr_vs_B_epsilon"][k] = {"r": c, "n": n}
        c2, n2 = corr([r[k] for r in rows if r["B_g_eff"] is not None],
                      [r["B_g_eff"] for r in rows if r["B_g_eff"] is not None])
        summary["corr_vs_B_g_eff"][k] = {"r": c2, "n": n2}

    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "ab_merged.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (OUT / "ab_handoff_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    print("joined %d/%d (g_eff %d)" % (len(rows), len(a),
                                       summary["n_joined_g_eff"]))
    for k, v in summary["corr_vs_B_epsilon"].items():
        print("  vs epsilon  %-20s r=%s n=%d" % (k, v["r"], v["n"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
