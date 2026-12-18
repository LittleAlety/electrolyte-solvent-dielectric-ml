#!/usr/bin/env python3
"""D0 baseline snapshot for PLAN WP2-STRICT-48.

Records the exact bytes the plan builds on: the frozen protocol, the ledger
inputs, the code that wires recovery roles, and the three target states'
current acceptance.  Written to
outputs/physics_completion/recovery/strict48_v2/baseline_snapshot.json

Read-only: it computes hashes, never mutates a ledger.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (repo root + scripts/production/* on sys.path)

import csv
import hashlib
import json
import platform
import subprocess
from datetime import datetime, timezone

REPO = _paths.REPO_ROOT
OUTDIR = REPO / "outputs" / "physics_completion" / "recovery" / "strict48_v2"

TARGET_STATES = [("DMC", "M_plus"), ("DMC", "LiM_2plus"), ("EC", "LiM_2plus")]
# DOL/LiM_2plus is already accepted via single_basin_verified -- recorded only
# as a guard so a later run cannot silently re-open it.
GUARD_STATES = [("DOL", "LiM_2plus")]

FROZEN_PROTOCOL = [
    "config/scientific_definitions.yaml",
    "config/production_method_freeze_v1.json",
    "config/qc_state_machine_v1.json",
    "config/physics_completion_v1.yaml",
    "config/recovery_start_activation_v1.json",
    "config/recovery_start_activation_v2_ec_campaign.json",
]

LEDGERS = [
    "outputs/physics_completion/ensembles/production_ensemble_labels.csv",
    "outputs/physics_completion/ensembles/production_ensemble_candidates.csv",
    "outputs/physics_completion/ensembles/production_ensemble_structures.csv",
    "outputs/physics_completion/ensembles/production_ensemble_dispositions.csv",
    "outputs/physics_completion/recovery/coverage_reviews.csv",
    "outputs/physics_completion/recovery/strict_recovery_v1_report.md",
]

CODE = [
    "scripts/production/ensembles/build_production_ensemble_aggregator.py",
    "scripts/production/ensembles/build_coverage_reviews.py",
    "scripts/production/ensembles/build_production_ensemble_manifest.py",
    "scripts/production/ensembles/build_torsion_probe_package.py",
    "scripts/production/ingest/import_ensemble_structures.py",
    "scripts/production/ensembles/recovery_roles.py",
]

#: Tests that already fail at the baseline commit, BEFORE any strict48 change.
#: Verified 2026-12-10 by stashing every strict48 edit and re-running the exact
#: same node IDs: the with-changes run produced an IDENTICAL failure set (7/7).
#: The plan lists ``pytest -q`` as the final gate, so each of these must get an
#: explicit disposition (fix or documented exemption) before 48/48 is claimed.
#: Silently deselecting them is not allowed.
KNOWN_PREEXISTING_FAILURES = [
    {
        "test": "tests/test_a00_v1_3_contract.py::test_every_claim_has_a_verifiable_source",
        "cause": "A00 v1.3 contract pins the sha256 of "
                 "work/evidence18_strict_closure_20261116_codex/FINAL_VERDICT.json, "
                 "which is git-ignored via `work/*` and therefore unversioned; the "
                 "working-tree bytes no longer match the pin.",
        "disposition": "open -- unversioned artifact pinned by hash",
    },
    {
        "test": "tests/test_a00_v1_3_contract.py::test_rebuild_is_deterministic_at_document_level",
        "cause": "same A00 document family",
        "disposition": "open",
    },
    {
        "test": "tests/test_refreeze_manifest.py::test_repository_manifests_all_verify",
        "cause": "outputs/week3/SHA256SUMS is stale for 3 files no strict48 change "
                 "touched: scripts/run_t2_opt_freq.py, tests/test_run_t2_opt_freq.py, "
                 "scripts/build_conformers.py",
        "disposition": "open -- needs a sanctioned refreeze, not --deselect",
    },
    {
        "test": "tests/test_terminal_site.py::test_repo_inventory_matches_the_repository",
        "cause": "src/electrolyte_ranking advertises 18 files while git publishes 19",
        "disposition": "open -- stale site inventory",
    },
    {
        "test": "tests/test_terminal_site.py::test_counts_describe_the_repository_not_the_working_tree",
        "cause": "same stale site inventory",
        "disposition": "open",
    },
    {
        "test": "tests/test_terminal_site.py::test_check_mode_reports_the_site_as_consistent",
        "cause": "same stale site inventory",
        "disposition": "open",
    },
    {
        "test": "tests/test_wp2_cost_semantics.py::test_wp2_progress_is_indexed_and_production_layout_is_registered",
        "cause": "WP2 progress index / production layout registry not updated",
        "disposition": "open -- stale registry",
    },
    {
        "test": "tests/test_run_wp2_pool_p0.py (fixture ERRORs, several)",
        "cause": "fixture setup failure; not exercised by any strict48 change",
        "disposition": "open -- needs separate diagnosis",
    },
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args: str) -> str:
    try:
        return subprocess.run(["git", *args], cwd=REPO, capture_output=True,
                              text=True, check=True).stdout.strip()
    except Exception as exc:                                  # pragma: no cover
        return f"<unavailable: {exc}>"


def acceptance_by_state() -> dict:
    p = REPO / "outputs/physics_completion/ensembles/production_ensemble_labels.csv"
    rows = list(csv.DictReader(p.open(encoding="utf-8")))
    out = {}
    for r in rows:
        out[f'{r["name"]}|{r["state"]}'] = {
            "acceptance_status": r["acceptance_status"],
            "coverage_status": r["coverage_status"],
            "coverage_review_id": r["coverage_review_id"],
            "n_members": int(r["n_members"]),
            "n_registered": r["n_registered"],
            "n_pending": r["n_pending"],
            "n_unresolved": r["n_unresolved"],
            "limitation_reason": r["limitation_reason"],
        }
    return out


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    acc = acceptance_by_state()
    counts = {}
    for v in acc.values():
        counts[v["acceptance_status"]] = counts.get(v["acceptance_status"], 0) + 1

    snap = {
        "plan": "WP2-STRICT-48",
        "schema": "strict48_baseline_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "generated_by": "scripts/production/ensembles/build_strict48_baseline.py",
        "repo": str(REPO),
        "git": {
            "head": git("rev-parse", "HEAD"),
            "describe": git("describe", "--always", "--dirty"),
            "subject": git("log", "-1", "--pretty=%s"),
        },
        "host": {"python": sys.version.split()[0], "platform": platform.platform()},
        "ensemble_counts": {
            "total_states": len(acc),
            **counts,
        },
        "target_states": {
            f"{n}|{s}": acc.get(f"{n}|{s}") for n, s in TARGET_STATES
        },
        "guard_states_must_stay_accepted": {
            f"{n}|{s}": acc.get(f"{n}|{s}") for n, s in GUARD_STATES
        },
        "known_preexisting_test_failures": KNOWN_PREEXISTING_FAILURES,
        "sha256": {},
    }

    for group, paths in (("frozen_protocol", FROZEN_PROTOCOL),
                         ("ledgers", LEDGERS),
                         ("code", CODE)):
        snap["sha256"][group] = {}
        for rel in paths:
            p = REPO / rel
            snap["sha256"][group][rel] = sha256(p) if p.is_file() else None

    missing = [k for g in snap["sha256"].values() for k, v in g.items() if v is None]
    snap["missing_inputs"] = missing

    out = OUTDIR / "baseline_snapshot.json"
    out.write_text(json.dumps(snap, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(f"wrote {out.relative_to(REPO)}")
    print(f"states={len(acc)} counts={counts}")
    for k, v in snap["target_states"].items():
        print(f"  TARGET {k:<16} {v['acceptance_status']:<12} cov={v['coverage_status']}")
    for k, v in snap["guard_states_must_stay_accepted"].items():
        print(f"  GUARD  {k:<16} {v['acceptance_status']}")
    if missing:
        print(f"WARNING missing inputs: {missing}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
