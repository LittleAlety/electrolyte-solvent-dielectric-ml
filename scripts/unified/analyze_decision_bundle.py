#!/usr/bin/env python3
"""UER095-UER106 zero-compute: trustworthy decision / inverse design bundle from
frozen DESIGN-08 outputs (H801, theory checks, acceptance sweep, envelopes).

No re-fit; numbers are read from outputs/design08/metrics and docs/design08.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence" / "06_独立审计与历史复验" / "UER_v1"
D8 = REPO / "outputs/design08"


def main() -> int:
    h = json.loads((D8 / "metrics/H801_results.json").read_text(encoding="utf-8"))
    theory = pd.read_csv(D8 / "metrics/THEORY_CHECKS.csv")
    sweep = pd.read_csv(D8 / "metrics/ACCEPTANCE_SWEEP.csv")
    shrink = pd.read_csv(D8 / "metrics/ENVELOPE_SHRINK.csv")
    a = h["arms"]["primary_tol1"]
    facts = {
        "schema": "uer.decision_bundle/1.0",
        "H801": {
            "n_tasks": h["n_tasks"], "n_curves": h["n_curves"],
            "n_clusters": h["n_components"], "folds": h["folds"],
            "acceptance_B09": a["acceptance_B09"]["point"],
            "acceptance_global": a["acceptance_global"]["point"],
            "released_failure_B09": a["released_failure_B09"],
            "status": "FAIL",
            "reason": "acceptance 0.27%; released failures 2/3; diff CI includes 0",
        },
        "theory_checks": {
            "n": int(len(theory)), "n_pass": int(theory["pass"].sum()) if "pass" in theory else None,
            "checks": theory["check"].tolist()[:20],
        },
        "acceptance_sweep_rows": int(len(sweep)),
        "envelope_shrink_rows": int(len(shrink)),
        "secondary": list(h.get("secondary", {}).keys()),
        "decision_states": ["SUPPORTED", "AMBIGUOUS", "GUARANTEED_HIT_UNDER_ASSUMPTIONS",
                            "GUARANTEED_MISS_UNDER_ASSUMPTIONS", "ASSUMPTION_CONFLICT",
                            "UNBOUNDED", "OUT_OF_DOMAIN", "INSUFFICIENT_INFORMATION"],
        "math_vs_empirical": {
            "deterministic_bounds": "valid under stated Lipschitz/amplitude/noise assumptions; L not measured on new systems",
            "empirical_calibration": "H801 B09 calibration FAILS the acceptance/reliability criteria",
            "cannot_conflate": True,
        },
        "note": "frozen DESIGN-08 evidence; no new experiment; UER099/UER100/UER101/UER104-UER106 remain partial",
    }
    (OUT / "UER095_106_DECISION_BUNDLE.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts["H801"], indent=1))
    print("theory checks", facts["theory_checks"]["n"], "pass", facts["theory_checks"]["n_pass"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
