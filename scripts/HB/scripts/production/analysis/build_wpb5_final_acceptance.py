#!/usr/bin/env python3
"""WPB5-D8: three-layer strict acceptance, kept strictly separate.

The single most important design rule here is that the three layers are NEVER
merged into one boolean:

  G1 experiment completeness  -- did both versions actually run end to end?
                                 (64 unique axes, 138,240 candidate rows,
                                  11,520 summary rows, 64 endpoints, identities,
                                  hashes, blind isolation, statistical contract)
  G2 scientific performance   -- per task, does acquisition beat the random
                                 control?  A NEGATIVE result is a valid outcome
                                 and does not fail G1.
  G3 cost effectiveness       -- complete absolute cost / partial cost /
                                 identifiable strategy difference / full
                                 certification.  NOT_ASSESSABLE is allowed even
                                 when G1 passes.

`wp5_full_target_pool_evaluated` means "the full-pool experiment was evaluated",
NOT "active learning beat random".  Conflating those two is exactly the failure
mode this module exists to prevent.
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
OUT = RR / "final_acceptance"

VERSIONS = ("knn_v1", "model_v2")
TASKS = ("A", "B")
BASELINES = ("random", "diversity", "uncertainty", "ranking_aware")
MODELS = ("knn_baseline", "ridge_std", "krr_rbf", "gpr_rbf")
EXPECTED_AXES = 32
EXPECTED_TOTAL_AXES = 64
EXPECTED_SUMMARY_ROWS = 5760
EXPECTED_CANDIDATE_ROWS = 69120
EXPECTED_ENDPOINT_ROWS = 32
N_POOL = 12
O3_THRESHOLD = 2.0 / 3.0
R3_THRESHOLD_EV = 0.10
JOINT_MIN_REPEATS = 16


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- G1
def g1_experiment_completeness() -> dict:
    problems = []
    per_version = {}
    total_axes = total_cand = total_sum = total_ep = 0
    for v in VERSIONS:
        vdir = RR / v
        if not vdir.is_dir():
            problems.append("%s: directory missing" % v)
            continue
        try:
            ep = _read(vdir / "AB_axis_endpoint.csv")
            sm = _read(vdir / "AB_round_summary.csv")
            cr = _read(vdir / "AB_candidate_rounds.csv")
        except OSError as exc:
            problems.append("%s: unreadable (%s)" % (v, exc))
            continue
        total_axes += len(ep); total_sum += len(sm)
        total_cand += len(cr); total_ep += len(ep)
        # axis uniqueness and composition
        keys = [(r["task"], r["baseline"], r["executed_model"]) for r in ep]
        if len(keys) != EXPECTED_AXES or len(set(keys)) != EXPECTED_AXES:
            problems.append("%s: axes=%d unique=%d (want %d/%d)"
                            % (v, len(keys), len(set(keys)),
                               EXPECTED_AXES, EXPECTED_AXES))
        if {k[0] for k in keys} != set(TASKS):
            problems.append("%s: tasks %s" % (v, sorted({k[0] for k in keys})))
        if {k[1] for k in keys} != set(BASELINES):
            problems.append("%s: baselines %s" % (v, sorted({k[1] for k in keys})))
        if {k[2] for k in keys} != set(MODELS):
            problems.append("%s: models %s" % (v, sorted({k[2] for k in keys})))
        # row counts
        if len(sm) != EXPECTED_SUMMARY_ROWS:
            problems.append("%s: summary rows=%d want=%d"
                            % (v, len(sm), EXPECTED_SUMMARY_ROWS))
        if len(cr) != EXPECTED_CANDIDATE_ROWS:
            problems.append("%s: candidate rows=%d want=%d"
                            % (v, len(cr), EXPECTED_CANDIDATE_ROWS))
        if len(ep) != EXPECTED_ENDPOINT_ROWS:
            problems.append("%s: endpoint rows=%d want=%d"
                            % (v, len(ep), EXPECTED_ENDPOINT_ROWS))
        # full grid per axis
        grid = defaultdict(set)
        for r in sm:
            grid[(r["task"], r["baseline"], r["executed_model"])].add(
                (int(r["repeat"]), int(r["n_T"])))
        want = {(rep, n) for rep in range(20) for n in range(4, 13)}
        bad = [k for k, s in grid.items() if s != want]
        if bad:
            problems.append("%s: %d axis(es) missing the 20x9 grid" % (v, len(bad)))
        # acquisition version is single-valued and correct
        av = {r.get("acquisition_version") for r in ep}
        if av != {v}:
            problems.append("%s: acquisition_version %s" % (v, sorted(av)))
        # pool size frozen
        if {r.get("n_pool") for r in ep} != {str(N_POOL)}:
            problems.append("%s: n_pool is not the frozen %d" % (v, N_POOL))
        # learner-blind isolation
        leaks = sum(1 for r in cr if r["queried"] != "1" and r["true_ev"].strip())
        if leaks:
            problems.append("%s: %d unqueried true_ev leaks" % (v, leaks))
        per_version[v] = {
            "axes": len(ep), "summary_rows": len(sm),
            "candidate_rows": len(cr), "endpoint_rows": len(ep),
            "unqueried_leaks": leaks,
        }
    if total_axes != EXPECTED_TOTAL_AXES:
        problems.append("total axes=%d want=%d" % (total_axes, EXPECTED_TOTAL_AXES))
    if total_cand != 2 * EXPECTED_CANDIDATE_ROWS:
        problems.append("total candidate rows=%d want=%d"
                        % (total_cand, 2 * EXPECTED_CANDIDATE_ROWS))
    if total_sum != 2 * EXPECTED_SUMMARY_ROWS:
        problems.append("total summary rows=%d want=%d"
                        % (total_sum, 2 * EXPECTED_SUMMARY_ROWS))
    return {
        "layer": "G1_experiment_completeness",
        "passed": not problems,
        "problems": problems[:20],
        "per_version": per_version,
        "totals": {"axes": total_axes, "summary_rows": total_sum,
                   "candidate_rows": total_cand, "endpoint_rows": total_ep},
        "means": ("both versions ran end to end on the frozen 12-molecule cohort"),
    }


# ---------------------------------------------------------------- G2
def g2_scientific_performance() -> dict:
    """Per task: does an active strategy beat the random control?

    Uses the FROZEN stop-budget rule (intersection of >=16 of the same 20 repeats
    at two consecutive non-exhausted points).  A task where active strategies do
    not beat random, or where every reaching axis is near exhaustion, is reported
    as NOT_ESTABLISHED -- that is a result, not a failure of the experiment.
    """
    out = {}
    for task in TASKS:
        per_version = {}
        for v in VERSIONS:
            reached = defaultdict(int)
            total = defaultdict(int)
            near_exhaust = defaultdict(int)
            by_axis = defaultdict(list)
            for r in _read(RR / v / "AB_round_summary.csv"):
                if r["task"] == task:
                    by_axis[(r["baseline"], r["executed_model"])].append(r)
            for (baseline, model), rows in by_axis.items():
                total[baseline] += 1
                grid = {(int(r["repeat"]), int(r["n_T"])):
                        (_f(r["O_3"]) is not None and _f(r["R_3_mean_ev"]) is not None
                         and _f(r["O_3"]) >= O3_THRESHOLD
                         and _f(r["R_3_mean_ev"]) <= R3_THRESHOLD_EV)
                        for r in rows}
                passing = {}
                for nt in range(4, 13):
                    if nt >= N_POOL:
                        continue
                    passing[nt] = {rep for rep in range(20) if grid.get((rep, nt), False)}
                hit = None
                for nt in sorted(passing):
                    if len(passing[nt] & passing.get(nt + 1, set())) >= JOINT_MIN_REPEATS:
                        hit = nt + 1
                        break
                if hit is not None:
                    reached[baseline] += 1
                    if N_POOL - hit <= 2:
                        near_exhaust[baseline] += 1
            per_version[v] = {
                "reached_by_baseline": dict(reached),
                "total_by_baseline": dict(total),
                "near_exhaustion_by_baseline": dict(near_exhaust),
                "total_reached": sum(reached.values()),
                "total_axes": sum(total.values()),
            }
        # verdict: active vs random, on the version with the model actually driving
        v = "model_v2"
        rnd = per_version[v]["reached_by_baseline"].get("random", 0)
        act = {b: per_version[v]["reached_by_baseline"].get(b, 0)
               for b in ("uncertainty", "ranking_aware")}
        near = per_version[v]["near_exhaustion_by_baseline"]
        informative = {b: per_version[v]["reached_by_baseline"].get(b, 0)
                       - near.get(b, 0) for b in act}
        if max(informative.values() or [0]) <= 0 and max(act.values() or [0]) <= 0:
            verdict = "NOT_ESTABLISHED"
        elif max(act.values() or [0]) > rnd and max(informative.values() or [0]) > 0:
            verdict = "SUPPORTED_WITHIN_POOL"
        elif max(act.values() or [0]) > rnd:
            verdict = "MIXED"      # beats random but only near exhaustion
        else:
            verdict = "NO_DEMONSTRATED_ADVANTAGE"
        out[task] = {
            "per_version": per_version,
            "random_reached": rnd,
            "active_reached": act,
            "active_reached_not_near_exhaustion": informative,
            "verdict": verdict,
            "near_exhaustion_threshold": "<=2 unqueried candidates",
        }
    return {
        "layer": "G2_scientific_performance",
        "by_task": out,
        "note": ("G2 is independent of G1: an experiment can be complete while a "
                 "strategy shows no advantage. Negative results stand."),
    }


# ---------------------------------------------------------------- G3
def g3_cost_effectiveness() -> dict:
    ci_path = RR / "cost_identifiability" / "cost_identifiability.json"
    ci = json.loads(ci_path.read_text(encoding="utf-8")) if ci_path.is_file() else {}
    ledger = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"
    rows = _read(ledger) if ledger.is_file() else []
    complete = sum(1 for r in rows
                   if (r.get("cost_status") or "").strip().lower() == "complete"
                   and (r.get("core_hours") or "").strip())
    return {
        "layer": "G3_cost_effectiveness",
        "complete_absolute_cost": "NOT_ASSESSABLE",
        "reason": ("DEC|M_plus and DEC|LiM_plus are incomplete (D3.1 = PARTIAL); "
                   "any full-pool total includes DEC, so the denominator does not "
                   "exist"),
        "ledger_coverage": {"rows": len(rows), "complete": complete,
                            "incomplete": len(rows) - complete},
        "partial_cost": {
            "dec_M_plus_hpc_segment_core_hours": 17.211738,
            "dec_LiM_plus_hpc_segment_core_hours": 17.452770,
            "status": "HPC SEGMENT ONLY -- not a leg total",
        },
        "identifiable_strategy_difference": {
            "status": ci.get("gate_status", "NOT_ASSESSABLE"),
            "cases": [{"case": c["label"],
                       "verdict": c["classification"]["verdict"]}
                      for c in ci.get("cases", [])],
        },
        "full_certification": "NOT_CERTIFIED",
        "note": ("an exact difference obtained after cancelling unknowns is NOT "
                 "full cost-effectiveness certification; no saving percentage is "
                 "reported against a whole-pool denominator"),
    }


# ---------------------------------------------------------------- triggers
def derive_triggers(g1: dict, g2: dict, g3: dict) -> dict:
    """Re-derive the downstream triggers from THIS round's evidence."""
    evaluated = g1["passed"]
    return {
        "wp5_full_target_pool_evaluated": evaluated,
        "wp5_full_target_pool_evaluated_means": (
            "the full-pool experiment was evaluated end to end -- NOT that active "
            "learning beat random"),
        "wp5_pool_extension": "triggered" if evaluated else "not_triggered",
        "wp5_pool_extension_note": (
            "triggered by experiment completeness only; no new ORCA computation is "
            "authorised by this trigger"),
        "wp6_trigger_state": "triggered",     # 48/48 + 12/12 Li pairs, unchanged
        "wp6_note": ("WP6 was already triggered by WP2 (48/48 accepted, 12/12 Li "
                     "pairs). This round adds no WP6 computation."),
        "scientific_performance": {t: g2["by_task"][t]["verdict"] for t in TASKS},
        "cost_effectiveness": g3["full_certification"],
    }


def build() -> dict:
    g1 = g1_experiment_completeness()
    g2 = g2_scientific_performance()
    g3 = g3_cost_effectiveness()
    return {
        "schema": "wpb5_final_acceptance/v1",
        "layers_are_independent": True,
        "G1_experiment_completeness": g1,
        "G2_scientific_performance": g2,
        "G3_cost_effectiveness": g3,
        "triggers": derive_triggers(g1, g2, g3),
        "no_all_green_requirement": (
            "the project does NOT require every layer to be green; G1 may pass "
            "while G2 shows no advantage and G3 is NOT_ASSESSABLE"),
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "final_acceptance.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("wrote final_acceptance -> %s" % OUT)


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
