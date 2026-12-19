#!/usr/bin/env python3
"""UER107-UER112 zero-compute: independent data / blind status audit.

Summarizes, from frozen evidence, which independent-validation claims are
NOT_TESTED / BLOCKED and which source overlaps are known:
* D07 blind status: NOT_TESTED (all D01-D06 DOIs already viewed)
* D07 new source Barthel 2000: post-hoc external, NOT pre-registered blind
* D07-G13 EC/DMC SI: BLOCKED_SOURCE (HTTP 403)
* CRAFT training overlap audit: exists in design01 artifacts; record path
* H801: uses D06/D07 M09 inverse tasks, not independent
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WS = Path(os.environ.get("UER_WORKSPACE_ROOT", REPO.parents[1])).resolve()
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def main() -> int:
    blind = json.loads((REPO / "outputs/design07/blind/BLIND_STATUS.json").read_text(encoding="utf-8"))
    ext = json.loads((REPO / "outputs/design07/new_sources/external_summary.json").read_text(encoding="utf-8"))
    # locate craft overlap artifacts
    craft_files = []
    for p in (REPO / "docs").rglob("*craft*"):
        craft_files.append(str(p.relative_to(REPO)).replace("\\", "/"))
    facts = {
        "schema": "uer.independent_validation_audit/1.0",
        "UER107_source_recovery": {
            "d07_new_source": "Barthel 2000 DOI 10.1021/je000098x (post-hoc, user-authorized)",
            "d07_blind_status": blind["status"],
            "d07_blind_reason": blind["reason"],
            "external_summary_role": ext.get("role"),
        },
        "UER108_111_new_independent_data": {
            "status": "NOT_TESTED",
            "reason": "no new independent dielectric/viscosity/mixture/electrochemical dataset is present in the frozen evidence; Barthel 2000 is post-hoc external only",
        },
        "UER112_craft_overlap_audit": {
            "status": "BLOCKED_INPUT",
            "reason": "CRAFT-epsilon baseline NOT RUN historically (missing conformer records); overlap audit artifacts reference design01 outputs that are not in the unified tree",
            "craft_files_found": craft_files[:10],
        },
        "UER113_116": {
            "status": "NOT_TESTED",
            "reason": "no frozen independent microphysics/environment/liquid/ML blind predictions exist",
        },
        "UER117_118": {
            "status": "NOT_TESTED",
            "reason": "no prospective experiment budget or preregistered candidates under independent resources",
        },
        "UER120_independent_audit": {
            "status": "PARTIAL",
            "reason": "independent re-acceptance done for historical fixes (UER032-042); full scientific audit pending",
        },
        "note": "no claim of independent validation; statuses copied from frozen evidence",
    }
    (OUT / "UER107_120_INDEPENDENT_AUDIT.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(facts, indent=1)[:900])
    return 0


if __name__ == "__main__":
    sys.exit(main())
