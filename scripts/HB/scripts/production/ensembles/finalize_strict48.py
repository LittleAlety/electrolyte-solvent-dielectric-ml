#!/usr/bin/env python3
"""WP2-STRICT-48 finalization orchestrator.

Runs the sanctioned pipeline in the ONLY order that is internally consistent:

  1. aggregator            -> dedup.csv / weights.csv / labels (first pass)
  2. coverage reviews      -> reviews derived from the dedup clusters
  3. aggregator (2nd pass) -> applies the reviews to acceptance_status
  4. acceptance gate       -> exit 0 only at 48/48

Why two aggregator passes: the coverage reviewer reads the DEDUP clusters and the
weighted kept pool, both of which pass 1 produces; the aggregator reads the
reviews, which pass 2 consumes.  Running a single pass leaves the reviews one
cycle stale -- that is the "computed but the number never moved" shape.

Why it fails closed
-------------------
Every step is fail-closed by construction (the aggregator/reviewer/gate all exit
non-zero on inconsistency), and this orchestrator stops at the first failure
instead of continuing on stale ledgers.  It imports nothing from the network and
never submits a job; fetching results from the cluster is a separate, authorised
step.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
SCRIPTS = REPO / "scripts" / "production" / "ensembles"

STEPS = [
    ("aggregator (pass 1: dedup + weights + labels)",
     [sys.executable, str(SCRIPTS / "build_production_ensemble_aggregator.py")]),
    ("coverage reviews (derive from dedup clusters)",
     [sys.executable, str(SCRIPTS / "build_coverage_reviews.py")]),
    ("aggregator (pass 2: apply reviews)",
     [sys.executable, str(SCRIPTS / "build_production_ensemble_aggregator.py")]),
    ("acceptance gate (exit 0 only at 48/48)",
     [sys.executable, str(SCRIPTS / "build_strict48_acceptance.py")]),
]


def main(argv=None) -> int:
    args = argv if argv is not None else sys.argv[1:]
    # Dry run is the DEFAULT.  Step 1 rewrites labels/weights/dedup and step 2
    # rewrites coverage_reviews.csv, so running this uncontrolled would mutate
    # committed outputs -- and this checkout already reports ledger drift, so an
    # unattended write could silently "fix" history instead of reporting it.
    apply = "--apply" in args
    if not apply:
        print("DRY RUN (no writes). Re-run with --apply once the fetched results "
              "are imported AND the write path is authorised.\n")
    for label, cmd in STEPS:
        print(f"\n=== {label}")
        print("   $", " ".join(cmd))
        if not apply:
            continue
        proc = subprocess.run(cmd, cwd=str(REPO))
        if proc.returncode != 0:
            print(f"\nSTOP: step failed with exit {proc.returncode}")
            print("Later steps are NOT run -- continuing on stale ledgers would "
                  "produce a review/acceptance pair that disagrees with the "
                  "structures ledger.")
            return proc.returncode
    print("\n" + ("All steps completed." if apply else "Dry run finished."))
    return 0


if __name__ == "__main__":
    sys.exit(main())
