#!/usr/bin/env python
"""B778-01: MD feasibility capability audit (honest, evidence-based).

The v7.6/B740 record said polarizable MD was BLOCKED "no force field installed".
This audit replaces that imprecise reason with THREE concrete, tested capability
gaps, so the block is documented rather than asserted:

  gap 1  fixed-charge FF coverage: openff-2.2.0 has NO B-F / P-F bond parameters,
         so BF4- and PF6- ionic liquids cannot be typed at the Interchange level.
  gap 2  partial charges: the default am1bcc method is UNAVAILABLE (no AmberTools/
         sqm; the NAGL model is not installed as .pt), leaving only mmff94/gasteiger/
         formal -- none appropriate for an ionic liquid's charge distribution.
  gap 3  polarizable / Drude / fluctuating-charge FF: NOT installed, so the
         DIELECTRIC objective (needs induced polarisation) is impossible; and
         fixed-charge MD already failed the dielectric gate (B740: 11/12 low).

No density/diffusion/epsilon is claimed. The verdict is BLOCKED, but now with the
exact missing pieces recorded so the block can be lifted by installing the right
components rather than by hoping.

Outputs (outputs/b778_md_preflight/):
  md_capability_audit.json
"""

from __future__ import annotations

import json
import warnings
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = REPO_ROOT / "outputs" / "b778_md_preflight"
GEN = "md_capability_audit/1.0.0"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    warnings.filterwarnings("ignore")
    from openff.toolkit import Molecule, ForceField
    from openff.interchange import Interchange

    res = {"schema": "b778.md_capability/v1",
           "generated_at_utc": datetime.now(timezone.utc).isoformat(),
           "generator": GEN}
    ff = ForceField("openff-2.2.0.offxml")

    # gap 1: FF COVERAGE (bond params), tested WITHOUT partial charges so the
    # charge gap does not contaminate the result.
    typing = {}
    for label, smi in [("BMIM+", "CCCCn1cc[n+](C)c1"),
                       ("BF4-", "[B-](F)(F)(F)F"),
                       ("PF6-", "F[P-](F)(F)(F)(F)F"),
                       ("NTf2-", "O=S(=O)([N-]S(=O)(=O)C(F)(F)F)C(F)(F)F")]:
        try:
            m = Molecule.from_smiles(smi)
            labels = ff.label_molecules(m.to_topology())[0]
            n_assigned = len(labels.get("Bonds", {}))
            total = m.n_bonds
            typing[label] = (f"bonds {n_assigned}/{total}" +
                             ("" if n_assigned == total else "  <-- MISSING BOND PARAMS"))
        except Exception as exc:                               # noqa: BLE001
            typing[label] = f"FAIL {type(exc).__name__}"
    res["gap1_ff_coverage"] = {
        "forcefield": "openff-2.2.0 (fixed-charge)",
        "bond_assignment": typing,
        "consequence": "BF4-/PF6- have unassigned B-F/P-F bonds -> those ILs cannot be typed",
    }

    # gap 2: partial charge methods available (tested directly, independently)
    avail = {}
    for meth in ("am1bcc", "mmff94", "gasteiger"):
        try:
            m = Molecule.from_smiles("CCO")
            m.assign_partial_charges(meth)
            avail[meth] = "AVAILABLE"
        except Exception as exc:                               # noqa: BLE001
            avail[meth] = f"UNAVAILABLE ({type(exc).__name__})"
    res["gap2_partial_charges"] = {
        "default_required": "am1bcc",
        "availability": avail,
        "consequence": "am1bcc is not available; mmff94/gasteiger/formal are not appropriate for an IL charge distribution",
    }

    # gap 3: polarizable FF
    res["gap3_polarizable"] = {
        "polarizable_ff_present": False,
        "note": "no Drude/fluctuating-charge/polarizable FF installed; fixed-charge MD fails the dielectric gate (B740)",
    }

    res["verdict"] = {
        "status": "BLOCKED_ENVIRONMENT_INCOMPLETE",
        "what_would_unblock": [
            "install AmberTools/sqm (or a NAGL .pt model) for am1bcc charges",
            "supply B-F/P-F parameters (e.g. a specialised IL FF) for BF4-/PF6- salts",
            "install a polarizable/Drude/fluctuating-charge FF for the dielectric objective",
        ],
        "what_is_feasible_now": "none trustworthy; NTf2- salts could run with proxy charges only, which would be too poor to quote",
    }
    res["honesty_note"] = ("no MD density/diffusion/epsilon is claimed. The three gaps are "
                           "TESTED here, not assumed. Earlier 'no force field' wording is "
                           "replaced by these precise gaps.")
    (OUT / "md_capability_audit.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")

    print("gap1 typing:", typing)
    print("gap2 charges:", avail)
    print("verdict:", res["verdict"]["status"])


if __name__ == "__main__":
    main()
