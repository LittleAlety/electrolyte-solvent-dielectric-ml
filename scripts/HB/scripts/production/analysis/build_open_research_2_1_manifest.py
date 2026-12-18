#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 reproducibility manifest.

Collects key WP outputs, scripts, tests, docs and SHA256 hashes into
REPRODUCIBILITY_MANIFEST.json.  No new calculations.
"""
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
OUT = REPO / "REPRODUCIBILITY_MANIFEST.json"
DATE_LABEL = "2026-12-17"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    wps = ["wp1", "wp2", "wp3", "wp4", "wp5", "wp6", "wp7", "wp8", "wp9"]
    out_dirs = {wp: REPO / "outputs/physics_completion/open_research_2_1" / f"{wp}_20261217" for wp in wps}
    docs = {
        "plan": REPO / "OPEN_RESEARCH_2_1_PLAN.md",
        "hypothesis_register": REPO / "HYPOTHESIS_REGISTER_2_1.md",
        "theory": REPO / "PHYSICAL_THEORY_CANDIDATES.md",
        "mechanisms": REPO / "COMPETING_MECHANISMS_MATRIX.csv",
        "predictions": REPO / "INDEPENDENT_PREDICTION_REGISTER.csv",
        "state_validity": REPO / "ELECTRONIC_STATE_VALIDITY_AUDIT.md",
        "conformer": REPO / "CONFORMATIONAL_DECOMPOSITION_REPORT.md",
        "power": REPO / "POWER_AND_COMPUTE_BUDGET.md",
        "handoff": REPO / "CROSS_REPO_HANDOFF_2_1.md",
        "open_questions": REPO / "OPEN_QUESTIONS_AND_NEXT_RESEARCH.md",
        "final_report": REPO / "OPEN_RESEARCH_2_1_FINAL_REPORT.md",
    }
    scripts = [
        "scripts/production/analysis/build_open_research_2_1_wp1_identity.py",
        "scripts/production/analysis/build_open_research_2_1_wp2_transfer.py",
        "scripts/production/analysis/build_open_research_2_1_wp3_origin.py",
        "scripts/production/analysis/build_open_research_2_1_wp4_ensemble.py",
        "scripts/production/analysis/build_open_research_2_1_wp5_power.py",
        "scripts/production/analysis/build_open_research_2_1_wp6_state_validity.py",
        "scripts/production/analysis/build_open_research_2_1_wp7_explicit.py",
        "scripts/production/analysis/build_open_research_2_1_wp8_wp9.py",
        "scripts/production/analysis/build_open_research_2_1_manifest.py",
    ]
    tests = [
        "tests/test_open_research_2_1_wp1.py",
        "tests/test_open_research_2_1_wp2.py",
        "tests/test_open_research_2_1_wp3.py",
        "tests/test_open_research_2_1_wp4.py",
        "tests/test_open_research_2_1_wp5.py",
        "tests/test_open_research_2_1_wp6.py",
        "tests/test_open_research_2_1_wp7.py",
        "tests/test_open_research_2_1_wp8_wp9.py",
        "tests/test_open_research_2_1_final.py",
    ]
    file_entries = {}
    for label, p in docs.items():
        file_entries[label] = {"path": str(p.relative_to(REPO)), "exists": p.exists(),
                               "sha256": sha256(p) if p.exists() else None}
    for p in scripts + tests:
        pp = REPO / p
        file_entries[p] = {"path": p, "exists": pp.exists(),
                           "sha256": sha256(pp) if pp.exists() else None}
    wp_entries = {}
    for wp, d in out_dirs.items():
        files = sorted(d.glob("*")) if d.is_dir() else []
        wp_entries[wp] = {
            "dir": str(d.relative_to(REPO)) if d.is_dir() else None,
            "n_files": len(files),
            "files": [{"name": f.name, "size": f.stat().st_size, "sha256": sha256(f)} for f in files if f.is_file()],
        }
    def git_head():
        try:
            return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO,
                                           text=True).strip()
        except Exception:
            return None
    def git_log():
        try:
            return subprocess.check_output(["git", "log", "--oneline", "-15"], cwd=REPO,
                                           text=True).strip().splitlines()
        except Exception:
            return []
    manifest = {
        "schema": "open_research_2_1.reproducibility_manifest/v1",
        "date": DATE_LABEL,
        "historical_baseline": "3d27995",
        "repo_b_readonly_anchor": "617be6c",
        "current_git_head": git_head(),
        "git_log_recent": git_log(),
        "zero_new_calculations": True,
        "historical_negatives_preserved": [
            "STRICT-48", "H701-H703 FAIL", "OR-P6 FAIL", "Gate 1 NOT_PASSED", "T6 not started",
        ],
        "documents": file_entries,
        "wp_outputs": wp_entries,
        "tests_expected": tests,
        "test_command": ("python -X utf8 -m pytest tests/test_repo_layout.py "
                         "tests/test_open_research_2_1_wp1.py ... wp7.py -q -p no:cacheprovider"),
        "notes": [
            "All key numbers are produced by the WP scripts from frozen Repo A/B data.",
            "Repo B working-tree uncommitted changes were not used as evidence.",
            "WP8 predictions are frozen prospective predictions, not validated results.",
        ],
    }
    OUT.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                   encoding="utf-8", newline="\n")
    print(f"manifest OK  docs={len(docs)} scripts={len(scripts)} tests={len(tests)} wp_dirs={len(wps)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
