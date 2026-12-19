#!/usr/bin/env python3
"""UER011/UER012: historical model/prediction asset inventory and known-error
impact register (zero-compute, from frozen artifacts).

* UER011: model registries (design07 MODEL_REGISTRY 60 entries, design06
  leaderboard, design08 release matrix) with run status counts.
* UER012: known errors and their affected scope: D06.1 weight bug, D06.1
  M50 tolerance mixing, D07 R42 log diagnostic, D05 freeze hash mismatch,
  D06 freeze drift, D07 prereg CRLF drift.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def main() -> int:
    mr = pd.read_csv(REPO / "docs/design07/MODEL_REGISTRY.csv")
    lb = pd.read_csv(REPO / "outputs/design06/metrics/leaderboard.csv")
    rel = pd.read_csv(REPO / "docs/design08/DESIGN08_RELEASE_MATRIX.csv")
    imp = pd.read_csv(REPO / "outputs/design06_1/impact_matrix_full.csv")
    repro = pd.read_csv(REPO / "outputs/cross_repo_v1_1/audit/REPRODUCED_FAILURES.csv")
    facts = {
        "schema": "uer.model_error_inventory/1.0",
        "UER011_models": {
            "design07_model_registry_rows": int(len(mr)),
            "design07_status": mr["status"].value_counts().to_dict(),
            "design06_leaderboard_rows": int(len(lb)),
            "design08_release_matrix_rows": int(len(rel)),
        },
        "UER012_known_errors": {
            "design06_1_impact_rows": int(len(imp)),
            "design06_1_affected": imp["affected"].value_counts().to_dict(),
            "reproduced_failures": repro.to_dict("records"),
            "notes": [
                "D06.1: task_weights bug (old sum 12.0664 -> correct 1.0); M47 contrast changed",
                "D06.1: M50 merged tol=1.0 and tol=0.5 (n=2208); must report separately",
                "D07: R42 log diagnostic bug (selected lambda unchanged; predictions unaffected)",
                "D05: freeze manifest hash mismatch pre-existing at baseline; not drift",
                "D06: prereg_freeze hashes differ from configs/data/folds at baseline; test side effect",
                "D07: prereg CRLF checkout drift (LF worktree vs CRLF manifest); content unchanged",
            ],
        },
    }
    (OUT / "UER011_012_MODEL_ERROR_INVENTORY.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts["UER011_models"], indent=1))
    print("errors:", facts["UER012_known_errors"]["design06_1_impact_rows"], "impact rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
