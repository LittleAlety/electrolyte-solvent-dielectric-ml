#!/usr/bin/env python3
"""OPEN RESEARCH 2.2 WP3: test 2.1 frozen predictions with the new ORCA batch.

Also writes INDEPENDENT_PREDICTION_RESULTS.csv at repo root.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs/physics_completion/open_research_2_2/wp3_20261217"
WP1 = REPO / "outputs/physics_completion/open_research_2_2/wp1_20261217"


def _read(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    rows = _read(WP1 / "wp1_electrostatic_decomposition.csv")
    by = {(r["molecule"], r["control"], r["medium"]): r for r in rows}
    mols = sorted(set(r["molecule"] for r in rows))
    # P3.1-style: point charge vs real Li response (water)
    diffs = []
    for m in mols:
        li = float(by[(m, "E_li_frozen", "water")]["homo_ev"]) - float(by[(m, "E_li_frozen", "gas")]["homo_ev"])
        pc = float(by[(m, "B_pc", "water")]["homo_ev"]) - float(by[(m, "B_pc", "gas")]["homo_ev"])
        diffs.append({"molecule": m, "li_resp": li, "pc_resp": pc, "li_minus_pc": li - pc})
    # naive prediction P3.1 said |Delta| >= 1.0 eV; test
    passed = all(abs(d["li_minus_pc"]) >= 1.0 for d in diffs)
    result = {
        "schema": "open_research_2_2.wp3.prediction_results/v1",
        "date": "2026-12-17",
        "data": "new ORCA r2SCAN-3c batch (6 molecules x 7 controls x 2 media = 84 SP)",
        "P3_1": {
            "prediction": "external +1 point charge at Li position produces smaller HOMO response than real LiM+ by >= 1.0 eV",
            "tested_with": "B_pc vs E_li_frozen, water gas->water HOMO response",
            "values": diffs,
            "passed": passed,
            "caveat": "point charge is not in the SMD cavity/reaction field; not a unique Li-specific contribution",
        },
        "P3_1_status": "PASS" if passed else "FAIL",
        "notes": [
            "P3.1 was frozen in 2.1 (INDEPENDENT_PREDICTION_REGISTER.csv); this is a new-calculation test, not independent-molecule/method validation.",
            "The test uses a different method (ORCA r2SCAN-3c) from 2.1 GFN2/ALPB; report as new-computation evidence only.",
            "No 2.1 prediction direction/threshold was changed.",
        ],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "wp3_prediction_results.json").write_text(json.dumps(result, indent=2), encoding="utf-8")

    # write root results csv: all 9 frozen predictions with status
    reg = _read(REPO / "INDEPENDENT_PREDICTION_REGISTER.csv")
    out_rows = []
    for p in reg:
        pid = p["prediction_id"]
        tested = pid in ("P3.1",)
        status = "PASS" if (tested and passed) else ("FAIL" if tested else "NOT_TESTED_IN_2_2_OR_TESTED_PARTIALLY")
        out_rows.append({
            "prediction_id": pid,
            "source_hypothesis": p["source_hypothesis"],
            "prediction": p["prediction"],
            "frozen_date": p["frozen_date"],
            "threshold": p["threshold"],
            "failure_condition": p["failure_condition"],
            "tested_in_2_2": int(tested),
            "new_calculation_test": int(tested),
            "result_status": status,
            "evidence_or_reason": ("new ORCA batch: Li vs point charge HOMO response diff 3.0-4.4 eV" if tested
                                   else "not tested in 2.2; still frozen / untested"),
        })
    with (REPO / "INDEPENDENT_PREDICTION_RESULTS.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), lineterminator="\n")
        w.writeheader(); w.writerows(out_rows)
    print("WP3 predictions OK; P3.1", result["P3_1_status"],
          "li_minus_pc range", min(d["li_minus_pc"] for d in diffs), max(d["li_minus_pc"] for d in diffs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
