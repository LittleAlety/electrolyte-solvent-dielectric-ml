#!/usr/bin/env python3
"""UER043: consolidate all historical negative results, counterexamples and
inconclusive/not-testable verdicts into one UER evidence register (no
selection, no deletion; each row links to its original file).

Reads existing frozen gate/hypothesis/negative-result tables; writes a single
machine-readable register under 08_evidence/.../UER_v1/.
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

SOURCES = [
    ("design08", REPO / "docs/design08/GATE_STATUS.csv", "gate", "status", "evidence"),
    ("design07", REPO / "docs/design07/GATE_STATUS.csv", "gate", "status", "evidence"),
    ("cross_repo_v1_1", REPO / "docs/cross_repo_v1_1/GATE_STATUS.csv", "gate", "status", "evidence"),
    ("cross_repo_v1", REPO / "docs/cross_repo_v1/GATE_REASSESSMENT.csv", "gate", "status", None),
    ("design04", REPO / "docs/legacy/ML/docs/design04/DESIGN04_GATE_STATUS.csv", "gate", "status", None),
    ("design05", REPO / "docs/legacy/ML/docs/design05/DESIGN05_GATE_STATUS.csv", "gate", "status", None),
]


def main() -> int:
    rows = []
    for name, path, gcol, scol, ecol in SOURCES:
        if not path.exists():
            rows.append({"source": name, "gate": "", "status": "SOURCE_MISSING",
                         "evidence": "", "source_path": str(path.relative_to(REPO))})
            continue
        try:
            df = pd.read_csv(path)
        except Exception as exc:
            rows.append({"source": name, "gate": "", "status": "PARSE_ERROR",
                         "evidence": str(exc)[:200],
                         "source_path": str(path.relative_to(REPO))})
            continue
        for _, r in df.iterrows():
            st = str(r.get(scol, "")).strip()
            rows.append({"source": name, "gate": str(r.get(gcol, "")),
                         "status": st,
                         "evidence": str(r.get(ecol, ""))[:500] if ecol else "",
                         "source_path": str(path.relative_to(REPO))})
    reg = pd.DataFrame(rows)
    neg_words = ("FAIL", "NOT_ESTIMABLE", "NOT_TESTED", "NOT_SUPPORTED",
                 "INCONCLUSIVE", "NEGATIVE", "BLOCKED", "FALSIFIED",
                 "INVALID", "REVERSAL", "PARTIAL", "FAIL_CONFIRMATORY")
    mask = reg["status"].str.upper().apply(lambda s: any(w in s for w in neg_words))
    negative = reg[mask].copy()
    negative.to_csv(OUT / "UER043_NEGATIVE_AND_INCONCLUSIVE_REGISTER.csv", index=False)
    summary = {"schema": "uer.negative_register/1.0",
               "source_tables": [s[0] for s in SOURCES],
               "total_rows": int(len(reg)),
               "negative_or_inconclusive_rows": int(len(negative)),
               "status_counts": reg["status"].value_counts().to_dict(),
               "sources_present": [s[0] for s in SOURCES if s[1].exists()],
               "note": ("consolidation only; original files untouched; no gate is "
                        "re-adjudicated here")}
    (OUT / "UER043_NEGATIVE_AND_INCONCLUSIVE_REGISTER.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1)[:1200])
    return 0


if __name__ == "__main__":
    sys.exit(main())
