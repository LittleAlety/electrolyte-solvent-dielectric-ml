#!/usr/bin/env python3
"""OPEN RESEARCH 2.4 reproducibility manifest + SHA256SUMS."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
DATE = "2026-12-18"

FILES = [
    # 30 core deliverables (manifest/SHA excluded from the hash list itself)
    "OPEN_RESEARCH_2_4_MASTER_PLAN.md",
    "OPEN_RESEARCH_2_3_INDEPENDENT_AUDIT.md",
    "CORE_REFERENCE_ANOMALY_REPORT.md",
    "GAUGE_CONSISTENT_RESPONSE_THEORY.md",
    "ORBITAL_MATCHING_REPORT.md",
    "MATCHED_REACTION_FIELD_REPORT_2_4.md",
    "EMBEDDING_CAPABILITY_MATRIX.csv",
    "ION_SPECIFICITY_THEORY_2_4.md",
    "ION_SPECIFICITY_COMPETING_MECHANISMS.csv",
    "MOLECULAR_RESPONSE_TENSOR_THEORY.md",
    "POLARIZABILITY_TENSOR_PANEL.csv",
    "FIELD_RESPONSE_VALIDITY_DOMAIN.csv",
    "MANY_BODY_RESPONSE_THEORY_2_4.md",
    "PAIR_AND_CLUSTER_RESPONSE_DATASET.csv",
    "DEC_MINIMUM_SEARCH_REPORT_2_4.md",
    "CONFORMATIONAL_SUFFICIENCY_C3_REPORT.md",
    "ELECTRON_BINDING_DIAGNOSTICS_2_4.md",
    "ORP5_DIAGNOSTIC_REPORT_2_4.md",
    "RESPONSE_TRANSFERABILITY_THEORY_2_4.md",
    "MODEL_COMPETITION_RESULTS.csv",
    "INFORMATION_ABLATION_RESULTS.csv",
    "INDEPENDENT_PREDICTION_RESULTS_2_4.csv",
    "CROSS_REPO_HANDOFF_2_4.md",
    "NOVELTY_AND_COMPETING_THEORIES_2_4.md",
    "HYPOTHESIS_REGISTER_2_4.md",
    "OPEN_RESEARCH_2_4_GATE_STATUS.csv",
    "OPEN_RESEARCH_2_4_NEGATIVE_RESULTS.md",
    "OPEN_RESEARCH_2_4_FINAL_REPORT.md",
    # persistent 2.4 state / registers
    "RESEARCH_STATE.json",
    "ACTIVE_TASKS.csv",
    "BLOCKED_TASKS.csv",
    "COMPLETED_TASKS.csv",
    "DECISION_LOG.md",
    "MODEL_CALL_LEDGER.csv",
    "HPC_RESOURCE_LEDGER.csv",
    "HYPOTHESIS_REGISTER_2_4.csv",
    "PREDICTION_REGISTER_2_4.csv",
    "MODEL_REGISTRY_2_4.yaml",
    "CALCULATION_REGISTRY_2_4.csv",
    "EVIDENCE_REGISTER_2_4.csv",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    missing = [f for f in FILES if not (REPO / f).is_file()]
    if missing:
        print("missing files:", missing)
        return 1
    sums = [(f, sha256(REPO / f)) for f in FILES]
    (REPO / "SHA256SUMS.txt").write_text(
        "".join(f"{h}  {f}\n" for f, h in sums), encoding="utf-8", newline="\n")
    # count jobs from the ledger (2.4 rows)
    import csv
    with (REPO / "HPC_RESOURCE_LEDGER.csv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    n24 = sum(1 for r in rows if "or_2_4" in r["job_dir"])
    ok24 = sum(1 for r in rows if "or_2_4" in r["job_dir"] and r["status"] == "ok")
    try:
        head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
        log = subprocess.check_output(["git", "log", "--oneline", "-8"], cwd=REPO,
                                      text=True).strip().splitlines()
    except Exception:
        head, log = None, []
    manifest = {
        "schema": "open_research_2_4.reproducibility_manifest/v1",
        "date": DATE,
        "baseline": "e245f91",
        "branch": "research/open-research-2.4",
        "repo_b_anchor": "cdf8f7e(design05)",
        "new_orca_jobs": n24,
        "new_orca_jobs_ok": ok24,
        "historical_orca_jobs": 143,
        "current_git_head_before_2_4_commit": head,
        "git_log_recent": log,
        "files": {f: h for f, h in sums},
        "note": ("key numbers from structured outputs/raw ORCA; "
                 f"{n24} new 2.4 ORCA jobs ({ok24} ok); tests: "
                 "python -X utf8 -m pytest tests/test_repo_layout.py tests/test_open_research_2_4*.py -q -p no:cacheprovider"),
    }
    (REPO / "REPRODUCIBILITY_MANIFEST.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"manifest OK files={len(FILES)} 2.4_jobs={n24} ok={ok24}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
