#!/usr/bin/env python3
"""UER055/UER056/UER066 zero-compute bundle.

* UER055 conformer vs method decomposition: conformer_count is
  'not_available_in_repo' for all 246 W21 rows -> conformer contribution is
  NOT_ESTIMABLE from frozen tables; method comparison is available (see
  UER051_052).
* UER056 cost-precision curve: actual CPU/ORCA cost is not recorded in the
  frozen tables; only job counts are known (HB ledger 178 rows, ML 0).  Cost
  curve NOT_ESTIMABLE.
* UER066 microphysics sufficiency model: the frozen evidence supports a
  conditional (dipole-block) model only; independent test NOT_TESTED.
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
    w21 = pd.read_csv(REPO / "outputs/cross_repo_v1/frozen/data/design04/repoA_handoff/w21_246_microphysics.csv")
    conf = w21["conformer_count"].astype(str).value_counts().to_dict()
    pi = json.loads((OUT / "UER083_094_PHYSICAL_INFORMATION.json").read_text(encoding="utf-8"))
    facts = {
        "schema": "uer.sufficiency_cost_bundle/1.0",
        "UER055_conformer_method": {
            "conformer_count_values": conf,
            "conformer_decomposition": "NOT_ESTIMABLE (conformer_count not available in repo)",
            "method_comparison": "available; see UER051_052_METHOD_COMPARISON.json",
        },
        "UER056_cost_precision": {
            "actual_cost_recorded": False,
            "reason": "frozen tables state historical actual CPU/ORCA cost not recorded; upgrade value cannot be cost-normalized",
            "status": "NOT_ESTIMABLE",
        },
        "UER066_sufficiency_model": {
            "conditional_support": ["dipole block adds gain on eps P1 (CI excludes 0)",
                                    "polarizability block CI crosses 0"],
            "not_supported": ["universal gain", "causal mechanism", "independent validation"],
            "status": "SUPPORTED_CONDITIONAL (retrospective)",
        },
        "note": "zero new compute; no new claim",
    }
    (OUT / "UER055_056_066_SUFFICIENCY.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts, indent=1)[:900])
    return 0


if __name__ == "__main__":
    sys.exit(main())
