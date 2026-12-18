#!/usr/bin/env python3
"""WPB5-D7.1: strict stop-budget recomputation + exhaustion sensitivity.

Confirmation endpoint (UNCHANGED, frozen): O3 >= 2/3 AND R3_mean <= 0.10 eV,
with the joint rule requiring >= 16 of the SAME 20 repeats to satisfy it at two
CONSECUTIVE non-exhausted budget points.

This script does NOT change that rule.  It adds:

  * the original per-axis first-satisfying budget and the per-budget success rate;
  * how many unqueried candidates remain at that budget, so a "pass" that is
    really pool exhaustion is visible rather than flattering;
  * a SENSITIVITY table at "remaining >= 3 / 4 / 5" which is explicitly a
    post-D5 supplementary diagnostic, not a redefinition of the endpoint.

n_T=12 is pool exhaustion (0 unqueried).  It is reported for completeness and
marked, but it is NOT evidence of acquisition efficiency.
"""
from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
OUT = RR / "task_difficulty"

VERSIONS = ("knn_v1", "model_v2")
O3_THRESHOLD = 2.0 / 3.0
R3_THRESHOLD_EV = 0.10
JOINT_MIN_REPEATS = 16
N_POOL = 12


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def success(row: dict) -> bool:
    o3 = _f(row.get("O_3"))
    r3 = _f(row.get("R_3_mean_ev"))
    if o3 is None or r3 is None:
        return False
    return o3 >= O3_THRESHOLD and r3 <= R3_THRESHOLD_EV


def per_axis(version: str) -> list[dict]:
    """For one version, per axis: success rate per budget + first joint budget."""
    grid = defaultdict(dict)     # axis -> {(repeat, n_T): success}
    for r in _read(RR / version / "AB_round_summary.csv"):
        axis = (r["task"], r["baseline"], r["executed_model"])
        grid[axis][(int(r["repeat"]), int(r["n_T"]))] = success(r)
    out = []
    for axis, g in sorted(grid.items()):
        rates = {}
        for nt in range(4, 13):
            vals = [g.get((rep, nt), False) for rep in range(20)]
            rates[nt] = sum(vals) / 20.0
        first_joint = None
        # FROZEN semantics (wp5_replay_contract.empirical_stop_budget), two rules
        # that an earlier version of this script missed and which change the
        # answer from 25/32 to 14/32:
        #   1. a round with n_T >= n_pool is the trivially perfect
        #      "everything is visible" round and NEVER counts as ability;
        #   2. the SAME batch of repeats must pass at BOTH points -- the
        #      INTERSECTION of the passing sets, never two independent counts;
        #   3. the reported budget is the SECOND of the two points (n_t + 1).
        passing = {}
        for nt in range(4, 13):
            if nt >= N_POOL:
                continue                      # exhausted-pool point
            passing[nt] = {rep for rep in range(20) if g.get((rep, nt), False)}
        for nt in sorted(passing):
            joint = passing[nt] & passing.get(nt + 1, set())
            if len(joint) >= JOINT_MIN_REPEATS:
                first_joint = nt + 1          # reported budget is the SECOND point
                break
        out.append({
            "version": version, "task": axis[0], "baseline": axis[1],
            "executed_model": axis[2],
            "success_rate_by_n_T": rates,
            "first_joint_budget": first_joint,
            "unqueried_at_joint": (N_POOL - first_joint) if first_joint else None,
            "joint_requires_non_exhausted": (first_joint is not None
                                             and N_POOL - first_joint >= 1),
        })
    return out


def sensitivity(axes: list[dict]) -> dict:
    """How many axes still 'pass' when we demand k unqueried candidates left."""
    out = {}
    for k in (1, 2, 3, 4, 5):
        keep = [a for a in axes
                if a["first_joint_budget"] is not None
                and N_POOL - a["first_joint_budget"] >= k]
        out[str(k)] = len(keep)
    return out


def build() -> dict:
    per_version = {}
    for v in VERSIONS:
        axes = per_axis(v)
        per_version[v] = {
            "n_axes": len(axes),
            "n_reached": sum(1 for a in axes if a["first_joint_budget"] is not None),
            "axes": axes,
            "sensitivity_min_unqueried": sensitivity(axes),
        }
    return {
        "schema": "wpb5_stop_budget_recompute/v1",
        "frozen_rule": {
            "O3_threshold": O3_THRESHOLD,
            "R3_threshold_ev": R3_THRESHOLD_EV,
            "joint_min_repeats": JOINT_MIN_REPEATS,
            "joint_requires_consecutive": True,
            "note": "UNCHANGED from the frozen confirmation endpoint",
        },
        "supplementary_diagnostic": {
            "what": ("sensitivity of the reach count to requiring k unqueried "
                     "candidates remaining"),
            "status": "post-D5 addition; does NOT redefine the endpoint",
            "why": ("a pass with 0-2 candidates left is indistinguishable from "
                    "pool exhaustion and must not be read as acquisition efficiency"),
        },
        "n_pool": N_POOL,
        "exhaustion_point": 12,
        "exhaustion_note": "n_T=12 leaves 0 unqueried candidates; not efficiency evidence",
        "versions": per_version,
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "stop_budget_recompute.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    rows = []
    for v, blob in doc["versions"].items():
        for a in blob["axes"]:
            r = {
                "version": v, "task": a["task"], "baseline": a["baseline"],
                "executed_model": a["executed_model"],
                "first_joint_budget": "" if a["first_joint_budget"] is None
                                      else a["first_joint_budget"],
                "unqueried_at_joint": "" if a["unqueried_at_joint"] is None
                                      else a["unqueried_at_joint"],
            }
            for nt, rate in a["success_rate_by_n_T"].items():
                r["success_rate_n_T_%d" % nt] = "%.4f" % rate
            rows.append(r)
    cols = (["version", "task", "baseline", "executed_model",
             "first_joint_budget", "unqueried_at_joint"]
            + ["success_rate_n_T_%d" % nt for nt in range(4, 13)])
    with (OUT / "stop_budget_axes.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote stop_budget_recompute: %d axis rows -> %s" % (len(rows), OUT))


def crosscheck_against_frozen() -> list:
    """Recompute every axis with wp5_replay_contract.empirical_stop_budget.

    This script duplicates the frozen rule to expose the per-budget success
    rates and the exhaustion sensitivity.  A duplicate can drift, so it is
    checked against the canonical implementation on every run and any
    disagreement is a hard failure rather than a silent difference.
    """
    sys.path.insert(0, str(REPO / "scripts" / "production" / "analysis"))
    import wp5_replay_contract as contract
    problems = []
    for v in VERSIONS:
        by_axis = {}
        for r in _read(RR / v / "AB_round_summary.csv"):
            by_axis.setdefault(
                (r["task"], r["baseline"], r["executed_model"]), []).append(r)
        for axis, rows in sorted(by_axis.items()):
            frozen = contract.empirical_stop_budget(rows)
            mine = None
            grid = {(int(r["repeat"]), int(r["n_T"])): success(r) for r in rows}
            passing = {}
            for nt in range(4, 13):
                if nt >= N_POOL:
                    continue
                passing[nt] = {rep for rep in range(20) if grid.get((rep, nt), False)}
            for nt in sorted(passing):
                if len(passing[nt] & passing.get(nt + 1, set())) >= JOINT_MIN_REPEATS:
                    mine = nt + 1
                    break
            if frozen != mine:
                problems.append("%s %s: frozen=%s mine=%s" % (v, axis, frozen, mine))
    return problems


def main(argv=None) -> int:
    doc = build()
    problems = crosscheck_against_frozen()
    doc["crosscheck_against_frozen"] = {
        "ok": not problems,
        "problems": problems[:10],
        "note": "this script duplicates the frozen rule; disagreement is fatal",
    }
    write(doc)
    if problems:
        print("CROSSCHECK FAILED against wp5_replay_contract:")
        for p in problems[:10]:
            print("  -", p)
        return 1
    print("crosscheck OK -- matches wp5_replay_contract.empirical_stop_budget")
    return 0


if __name__ == "__main__":
    sys.exit(main())
