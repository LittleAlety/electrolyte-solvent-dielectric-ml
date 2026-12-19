#!/usr/bin/env python3
"""UER061/UER062/UER063/UER065/UER057/UER059/UER060/UER064 zero-compute bundle:
environment response, ion specificity, explicit shell, many-body, DEC minimum,
electron binding, finite field — read from the frozen OPEN RESEARCH 2.4
outputs (no new calculation).

Also records the capability matrix verdicts (ORCA point charges NOT in the SMD
reaction field -> Li specificity NOT_IDENTIFIABLE).
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pandas as pd

WS = Path(os.environ.get("UER_WORKSPACE_ROOT", Path(__file__).resolve().parents[4])).resolve()
HB = WS / "08_evidence/06_独立审计与历史复验/HB/outputs/physics_completion/open_research_2_4"
OUT = WS / "08_evidence/06_独立审计与历史复验/UER_v1"


def main() -> int:
    facts = {"schema": "uer.environment_response/1.0",
             "source": str(HB.relative_to(WS)).replace("\\", "/")}
    # UER061/063/065 explicit shell
    ex = HB / "wp2433_20261218/wp2433_explicit_cluster_summary.csv"
    if ex.exists():
        d = pd.read_csv(ex)
        facts["explicit_cluster"] = d.to_dict("records")
    # UER062 ion specificity K summary
    k = HB / "wp2412_20261218/wp2412_K_summary.csv"
    if k.exists():
        d = pd.read_csv(k)
        facts["ion_K_summary"] = d.to_dict("records")
    # UER064 finite field
    ff = OUT / "UER064_FINITE_FIELD_AUDIT.json"
    if ff.exists():
        facts["finite_field"] = json.loads(ff.read_text(encoding="utf-8"))
    # UER059/060 electron binding
    eb = OUT / "UER059_060_ELECTRON_BINDING.json"
    if eb.exists():
        facts["electron_binding"] = json.loads(eb.read_text(encoding="utf-8"))
    # UER057 DEC minimum search
    dec = HB / "wp2446_20261218/wp2446_dec_search_summary.json"
    if dec.exists():
        facts["dec_minimum"] = json.loads(dec.read_text(encoding="utf-8"))
    # capability matrix
    cap = HB / "wp2409_20261218/EMBEDDING_CAPABILITY_MATRIX.csv"
    if cap.exists():
        d = pd.read_csv(cap)
        facts["capability_matrix"] = d.to_dict("records")
    # core reference anomaly (2.4 wp2401)
    w1 = HB / "wp2401_20261218/wp2401_audit.json"
    if w1.exists():
        facts["wp2401_audit"] = json.loads(w1.read_text(encoding="utf-8"))
    facts["scientific_status"] = {
        "Li_specificity": "NOT_IDENTIFIABLE (point charge not in SMD reaction field; Li~Na~K)",
        "many_body": "NOT_IDENTIFIABLE (no trimer table in frozen evidence)",
        "reduction_axis": "NOT_ESTABLISHED (AN/DME water anions STAB unstable)",
        "DEC_minimum": "saddle found with 1 imaginary mode -61.36 cm-1; legal minimum still incomplete",
        "common_shift": "gauge-consistent decomposition; core-reference anomaly explained as reference-definition mixing",
    }
    facts["note"] = ("frozen 2.4 evidence; zero new compute; high-cost WP (057/062/063/065) "
                     "remain partial pending resource/value review")
    (OUT / "UER057_065_ENVIRONMENT_BUNDLE.json").write_text(
        json.dumps(facts, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: (len(v) if isinstance(v, list) else "ok") for k, v in facts.items()}, indent=1)[:900])
    return 0


if __name__ == "__main__":
    sys.exit(main())
