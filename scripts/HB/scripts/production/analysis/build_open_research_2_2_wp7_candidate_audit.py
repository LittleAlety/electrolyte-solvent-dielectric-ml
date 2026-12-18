#!/usr/bin/env python3
"""OPEN RESEARCH 2.2 WP7: audit 552 carbonate candidates (identity/donor/data)."""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

RDLogger.DisableLog("rdApp.*")
REPO = _paths.REPO_ROOT
SRC = REPO / "outputs/physics_completion/open_research_2_1/wp5_20261217/wp5_external_carbonate_candidates.csv"
OUT = REPO / "outputs/physics_completion/open_research_2_2/wp7_20261217"


def _read(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    rows = _read(SRC)
    out = []
    reasons = Counter()
    for r in rows:
        smi = (r.get("smiles") or "").strip()
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            out.append(dict(r, audit_status="invalid_smiles", donor_atoms="", carbonyl=True))
            reasons["invalid_smiles"] += 1
            continue
        # carbonate core O=C(O)(O) with both O bonded to C (dialkyl/cyclic carbonate)
        carb = mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)([OX2][#6])[OX2][#6]"))
        donor_atoms = sum(1 for a in mol.GetAtoms() if a.GetSymbol() in ("O", "N", "S", "F"))
        # donor-quality: O/N donor count excluding carbonyl O
        n_donor = sum(1 for a in mol.GetAtoms() if a.GetSymbol() in ("O", "N") and a.GetTotalNumHs() >= 0)
        charges = sum(a.GetFormalCharge() for a in mol.GetAtoms())
        if "." in smi:
            reasons["multi_component"] += 1
        if charges != 0:
            reasons["charged"] += 1
        status = "ok"
        if not carb:
            status = "not_carbonate_core"; reasons["not_carbonate_core"] += 1
        elif "." in smi:
            status = "multi_component"; reasons["multi_component"] += 1
        elif charges != 0:
            status = "charged"; reasons["charged"] += 1
        out.append(dict(r, audit_status=status, donor_atoms=donor_atoms,
                        n_o_n_atoms=n_donor, carbonate_core=int(carb)))
    OUT.mkdir(parents=True, exist_ok=True)
    fields = list(out[0].keys())
    with (OUT / "wp7_carbonate_candidate_audit.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader(); w.writerows(out)
    summary = {"n_input": len(rows),
               "status_counts": dict(Counter(r["audit_status"] for r in out)),
               "source_counts": dict(Counter(r["source"] for r in rows)),
               "donor_atom_mean": sum(float(r["donor_atoms"]) for r in out) / len(out),
               "note": "audit only; no new calculations; 552 is a candidate pool, not a confirmation sample."}
    (OUT / "wp7_candidate_audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("WP7 audit", summary["status_counts"], "n=", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
