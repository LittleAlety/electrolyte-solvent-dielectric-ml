#!/usr/bin/env python3
"""OPEN RESEARCH 2.2 WP5: small reduction-state diagnostic (3 molecules).

Parses the already-run ORCA wB97X-D4/ma-def2-TZVPP gas and SMD(water) jobs in
work/or_2_2/wp5diag (neutral/anion, with STAB on anions) and writes a summary.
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
WORK = REPO / "work/or_2_2/wp5diag"
OUT = REPO / "outputs/physics_completion/open_research_2_2/wp5_20261217"
EH_TO_EV = 27.211386245988
MOLS = ("DMC", "AN", "DME")


def main() -> int:
    rows = []
    for mol in MOLS:
        for med, suf in (("gas", ""), ("water", "_water")):
            rec = {"molecule": mol, "medium": med}
            for state in ("neutral", "anion"):
                p = WORK / f"{mol}_{state}{suf}" / "job.out"
                if not p.exists():
                    rec[state + "_energy_eh"] = None
                    continue
                t = p.read_text(encoding="utf-8", errors="ignore")
                es = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
                rec[state + "_energy_eh"] = float(es[-1]) if es else None
                rec[state + "_ok"] = "ORCA TERMINATED NORMALLY" in t
                if state == "anion":
                    rec["stability_stable"] = "the wavefunction is stable" in t
                    s2 = re.search(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", t)
                    rec["anion_s2"] = float(s2.group(1)) if s2 else None
                    hs = re.search(r"FINAL SINGLE POINT ENERGY", t)
                    # HOMO from last orbital block is not parsed here
            if rec.get("neutral_energy_eh") and rec.get("anion_energy_eh"):
                rec["EA_ev"] = (rec["neutral_energy_eh"] - rec["anion_energy_eh"]) * EH_TO_EV
                rec["EA_positive"] = rec["EA_ev"] > 0
                rec["legality_ea_positive"] = rec["EA_positive"]
            rows.append(rec)
    OUT.mkdir(parents=True, exist_ok=True)
    fields = sorted({k for r in rows for k in r})
    with (OUT / "wp5_ma_def2_stab_diagnostic.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    s = {
        "schema": "open_research_2_2.wp5.reduction_diag/v1",
        "date": "2026-12-17",
        "method": "wB97X-D4/ma-def2-TZVPP TightSCF (diffuse), STAB on anions; SMD(water) for water rows",
        "n_molecules": len(MOLS),
        "rows": rows,
        "findings": {
            "gas_EA_all_negative": all((r.get("EA_ev") or 0) < 0 for r in rows if r["medium"] == "gas"),
            "water_DMC_EA_positive": next((r.get("EA_ev") for r in rows if r["molecule"] == "DMC" and r["medium"] == "water"), None),
            "anion_stability_stable": [r["molecule"] for r in rows if r["medium"] == "gas" and r.get("stability_stable")],
            "AN_anion_water_failed": next((r.get("anion_ok") for r in rows if r["molecule"] == "AN" and r["medium"] == "water"), None),
        },
        "notes": ["Small diagnostic only; not a full revival of the reduction axis.",
                   "Gas EA under diffuse basis is still negative for DMC/AN/DME; water DMC EA becomes positive.",
                   "AN anion water SCF failed (not converged) - must remain a failed case, not imputed."],
    }
    (OUT / "wp5_diag_summary.json").write_text(json.dumps(s, indent=2), encoding="utf-8")
    print("WP5 diag OK", [(r["molecule"], r["medium"], r.get("EA_ev")) for r in rows])
    return 0


if __name__ == "__main__":
    sys.exit(main())
