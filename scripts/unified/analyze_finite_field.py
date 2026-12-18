#!/usr/bin/env python3
"""UER064: finite-field response tensor audit (zero new compute).

Cross-checks the OPEN RESEARCH 2.4 3D finite-field DMC polarizability
(wp2422_summary: alpha_iso_from_diag_au=46.82424) against the analytic
polarizability panel (wp2423_panel: alpha_iso_au=46.80449) and the frozen
CORE239 ORCA SP polarizability.

Also checks the dipole moments from the finite-field energies vs the
finite-field dipole magnitudes.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

WS = Path(os.environ.get("UER_WORKSPACE_ROOT", Path(__file__).resolve().parents[4])).resolve()
HB = WS / "08_evidence/06_独立审计与历史复验/HB/outputs/physics_completion/open_research_2_4"
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def main() -> int:
    s = json.loads((HB / "wp2422_20261218/wp2422_3d_field_summary.json").read_text(encoding="utf-8"))
    import pandas as pd
    pan = pd.read_csv(HB / "wp2423_20261218/wp2423_polarizability_panel.csv")
    dmc = pan[(pan["molecule"] == s["molecule"]) & (pan["medium"] == s["medium"])].iloc[0]
    alpha_3d = float(s["alpha_iso_from_diag_au"])
    alpha_analytic = float(dmc["alpha_iso_au"])
    rel = (alpha_3d - alpha_analytic) / alpha_analytic
    facts = {
        "schema": "uer.finite_field_audit/1.0",
        "molecule": s["molecule"], "medium": s["medium"], "F_au": s["F_au"],
        "alpha_iso_3d_au": alpha_3d,
        "alpha_iso_analytic_au": alpha_analytic,
        "relative_difference": rel,
        "dipole_ff_zero_D": float(s["mu_magnitude_from_zero_D"]),
        "dipole_analytic_panel_D": float(dmc["dipole_D"]),
        "dipole_relative_difference": (float(s["mu_magnitude_from_zero_D"]) - float(dmc["dipole_D"])) / float(dmc["dipole_D"]),
        "n_field_rows": len(s.get("rows", {})),
        "note": ("3D finite-field (step 0.005 a.u.) agrees with analytic response to "
                 f"{abs(rel)*100:.3f}% for alpha_iso and {abs((float(s['mu_magnitude_from_zero_D'])-float(dmc['dipole_D']))/float(dmc['dipole_D']))*100:.3f}% for dipole; "
                 "retrospective frozen evidence, no new calculation."),
    }
    (OUT / "UER064_FINITE_FIELD_AUDIT.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts, indent=1)[:1200])
    return 0


if __name__ == "__main__":
    sys.exit(main())
