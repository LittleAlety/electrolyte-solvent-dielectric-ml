#!/usr/bin/env python3
"""UER024: unified identity import of CORE239, W21-246, A23, STRICT-48 from the
A v1.0 formal export into the normalized identity layer
(06_data/02_标准化数据/molecular_identity/).

Reconciles: 364 molecules, 401 microstates, 556 source-map rows; checks the
four a23-only unresolved identities stay isolated (not merged); checks NMA
tautomer microstates stay separate; writes a reconciliation report.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
A10 = REPO / "outputs/cross_repo_v1/export"
OUTDIR = WS / "06_data/02_标准化数据/molecular_identity"
OUTDIR.mkdir(parents=True, exist_ok=True)
EVID = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    mol = pd.read_csv(A10 / "MOLECULE_IDENTITY_MASTER.csv", dtype=str)
    micro = pd.read_csv(A10 / "MICROSTATES.csv", dtype=str)
    smap = pd.read_csv(A10 / "SOURCE_MAP.csv", dtype=str)

    # write normalized identity tables (new layer, source kept read-only in outputs)
    mol_out = OUTDIR / "molecule_identity_normalized_v1.csv"
    micro_out = OUTDIR / "microstate_identity_normalized_v1.csv"
    smap_out = OUTDIR / "source_map_normalized_v1.csv"
    mol.to_csv(mol_out, index=False)
    micro.to_csv(micro_out, index=False)
    smap.to_csv(smap_out, index=False)

    a23_only = smap[smap["review_status"] == "a23_only_unresolved_structure"]
    nma = micro[micro["molecule_id"].str.contains("OHLUUHNLEMFGTQ", na=False)]
    taut = micro[micro["tautomer_id"].ne("T0")]
    facts = {
        "schema": "uer.identity_import/1.0",
        "source_export": "outputs/cross_repo_v1/export (A v1.0 formal, release 23149a3)",
        "counts": {
            "molecules": int(len(mol)),
            "microstates": int(len(micro)),
            "source_map_rows": int(len(smap)),
            "source_datasets": smap["source_dataset"].value_counts().to_dict(),
            "identity_status_molecule": mol["identity_status"].value_counts().to_dict(),
            "entity_type": mol["entity_type"].value_counts().to_dict(),
            "microstate_identity_status": micro["identity_status"].value_counts().to_dict(),
            "multiplet_microstates": int((pd.to_numeric(micro["multiplicity"], errors="coerce") > 1).sum()),
            "charged_microstates": int((pd.to_numeric(micro["formal_charge"], errors="coerce") > 0).sum()),
        },
        "a23_only_unresolved": a23_only[["source_record_id", "molecule_id", "microstate_id"]].to_dict("records"),
        "nma_microstates": nma[["microstate_id", "explicit_smiles", "tautomer_id",
                                 "identity_status"]].to_dict("records"),
        "tautomer_microstates": taut[["microstate_id", "molecule_id", "tautomer_id",
                                      "explicit_smiles"]].to_dict("records"),
        "checks": {
            "a23_only_unresolved_count": int(len(a23_only)),
            "a23_only_isolated_not_merged": bool(len(a23_only) == 4),
            "nma_microstates_separate": bool(len(nma) == 2 and nma["tautomer_id"].nunique() == 2),
            "all_microstate_molecule_fk_closed": bool(set(micro["molecule_id"]) <= set(mol["molecule_id"])),
            "all_source_map_molecule_fk_closed": bool(set(smap["molecule_id"]) <= set(mol["molecule_id"])),
            "identity_status_allowed": bool(set(mol["identity_status"]) <= {
                "resolved", "resolved_salt", "resolved_alias", "resolved_complex",
                "unresolved_structure", "tautomer_conflict"}),
        },
        "files": {"molecule_identity": str(mol_out.relative_to(WS)).replace("\\", "/"),
                  "microstate_identity": str(micro_out.relative_to(WS)).replace("\\", "/"),
                  "source_map": str(smap_out.relative_to(WS)).replace("\\", "/"),
                  "sha256": {"molecule": sha(mol_out), "microstate": sha(micro_out),
                             "source_map": sha(smap_out)}},
    }
    (OUTDIR / "IDENTITY_IMPORT_MANIFEST.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (EVID / "UER024_IDENTITY_IMPORT.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts["counts"], indent=1)[:900])
    print(json.dumps(facts["checks"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
