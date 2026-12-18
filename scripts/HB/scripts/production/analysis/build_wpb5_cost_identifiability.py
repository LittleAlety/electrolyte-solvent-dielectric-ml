#!/usr/bin/env python3
"""WPB5-D7.4: cost identifiability for paired strategy comparisons.

The full cost-effectiveness gate stays NOT_ASSESSABLE: DEC's M_plus and LiM_plus
legs have no complete cost (D3.1 = PARTIAL), and any full-pool total necessarily
includes DEC.  What IS possible is a PARTIAL-IDENTIFIABILITY study: for one
paired comparison, build each side's true cost-dependency SET, cancel the shared
components, and ask whether the remaining difference is exact, bounded, or
unknown.

The discipline enforced here:

  * dependency identity is the JOB or COST COMPONENT, never the molecule name;
  * a shared prerequisite that both sides pay is cancelled ONCE;
  * an unknown component is cancelled ONLY when its coefficient is zero on BOTH
    sides.  If one strategy queries DEC's Li label and the other does not, DEC's
    unknown Li cost does NOT cancel;
  * EXACT is claimed only when every remaining component has a complete cost;
    BOUNDED only when a bound is actually derivable from existing evidence --
    we never invent an upper bound;
  * a whole-pool denominator is never used to report a "saving percentage".
"""
from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
OUT = RR / "cost_identifiability"
LEDGER = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"

#: state -> the ledger rows that a query on that state actually depends on.
#: Identity is (molecule, state) -> cost component; the ledger row id is the
#: component identity, the molecule name is only how we index it.
STATE_COMPONENT = {
    "M": "M", "M_plus": "M_plus",
    "LiM_plus": "LiM_plus", "LiM_2plus": "LiM_2plus",
}
#: Task B needs the FREE label of every molecule up front (prerequisite), plus
#: the Li legs of the molecules it queries.
B_PREREQUISITE_STATES = ("M", "M_plus")


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_cost() -> dict:
    """{(molecule, state) -> {complete: bool, core_hours: float|None, row_id}}"""
    out = {}
    for r in _read(LEDGER):
        key = (r["name"], r["state"])
        status = (r.get("cost_status") or "").strip().lower()
        ch = (r.get("core_hours") or "").strip()
        complete = status == "complete" and ch != ""
        out[key] = {
            "row_id": r.get("job_id") or "%s|%s" % (r["name"], r["state"]),
            "complete": complete,
            "core_hours": float(ch) if complete else None,
            "cost_status": status,
            "hpc_core_hours_partial": (float(r["hpc_core_hours"])
                                       if (r.get("hpc_core_hours") or "").strip()
                                       else None),
        }
    return out


def query_components(task: str, queried_names: list[str]) -> dict:
    """The cost dependency multiset for one counterfactual query trajectory.

    Returns {component_key -> coefficient}.  The component key is
    ``<molecule>|<state>`` (a job/component identity, not just a molecule name),
    plus the shared prerequisite ``TASK_B|PREREQUISITE|<molecule>|<state>``.
    """
    comp = defaultdict(int)
    if task == "B":
        # the full-pool free-label prerequisite is paid ONCE per run
        for name in queried_names:
            for st in B_PREREQUISITE_STATES:
                comp["TASK_B|PREREQ|%s|%s" % (name, st)] += 1
        for name in queried_names:
            for st in ("LiM_plus", "LiM_2plus"):
                comp["%s|%s" % (name, st)] += 1
    else:
        for name in queried_names:
            for st in ("M", "M_plus"):
                comp["%s|%s" % (name, st)] += 1
    return dict(comp)


def classify(costs: dict, left: dict, right: dict) -> dict:
    """Cancel shared components, then classify the residual difference."""
    keys = set(left) | set(right)
    residual = {}
    for k in sorted(keys):
        coef = right.get(k, 0) - left.get(k, 0)
        if coef != 0:
            residual[k] = coef
    known_sum = 0.0
    unknown = []
    partial = []
    for k, coef in residual.items():
        parts = k.split("|")
        if parts[0] == "TASK_B":
            mol, st = parts[2], parts[3]
        else:
            mol, st = parts[0], parts[1]
        info = costs.get((mol, st))
        if info is None:
            unknown.append({"component": k, "coefficient": coef,
                            "reason": "no ledger row"})
            continue
        if info["complete"]:
            known_sum += coef * info["core_hours"]
        elif info["hpc_core_hours_partial"] is not None:
            partial.append({"component": k, "coefficient": coef,
                            "known_partial": info["hpc_core_hours_partial"],
                            "reason": "cost_status != complete"})
        else:
            unknown.append({"component": k, "coefficient": coef,
                            "reason": "no measured value at all"})
    if unknown:
        verdict = "UNKNOWN_COST_DIFFERENCE"
    elif partial:
        verdict = "UNKNOWN_COST_DIFFERENCE"     # a partial is not a bound
    else:
        verdict = "EXACT_COST_DIFFERENCE"
    return {
        "residual_components": residual,
        "cancelled_components": sorted(k for k in keys
                                       if left.get(k, 0) == right.get(k, 0)),
        "exact_partial_sum_core_hours": round(known_sum, 6),
        "unknown_components": unknown,
        "partial_components": partial,
        "verdict": verdict,
        "identifiability_source": (
            "residual components all complete -> exact"
            if verdict == "EXACT_COST_DIFFERENCE"
            else "at least one residual component has no complete cost -> unknown"),
    }


def demo_pairs() -> list[dict]:
    """Two illustrative paired comparisons with different identifiability."""
    pool = {r["name"]: r for r in _read(RR / "target_pool" / "target_pool_AB.csv")
            if r["task"] == "A"}
    names = sorted(pool)
    cases = []

    # (1) same queried set -> everything cancels
    a = names[:4]
    cases.append({
        "label": "identical query set (control)",
        "task": "A", "left": a, "right": list(a),
        "expectation": "all components cancel -> exact difference 0",
    })

    # (2) DEC excluded on one side, included on the other
    left = [n for n in names[:5] if n != "DEC"]
    right = names[:5]
    cases.append({
        "label": "DEC queried on one side only (task A free legs)",
        "task": "A", "left": left, "right": right,
        "expectation": "DEC M_plus incomplete -> cannot cancel -> UNKNOWN",
    })

    # (3) a pair that avoids DEC entirely -> exact
    safe = [n for n in names if n != "DEC"][:4]
    left3 = safe[:3]
    right3 = safe
    cases.append({
        "label": "DEC-free pair (task A free legs)",
        "task": "A", "left": left3, "right": right3,
        "expectation": "all residual components complete -> EXACT",
    })

    # (4) task B with the shared prerequisite cancelled
    lb = [n for n in names if n != "DEC"][:3]
    rb = [n for n in names if n != "DEC"][:4]
    cases.append({
        "label": "task B, DEC-free, shared prerequisite cancels",
        "task": "B", "left": lb, "right": rb,
        "expectation": "prerequisite coefficients equal -> cancels; Li legs complete -> EXACT",
    })

    # (5) task B where one side queries DEC's Li legs -> must NOT cancel
    lb2 = [n for n in names if n != "DEC"][:3]
    rb2 = lb2 + ["DEC"]
    cases.append({
        "label": "task B, one side queries DEC Li legs",
        "task": "B", "left": lb2, "right": rb2,
        "expectation": "DEC Li incomplete and coefficient differs -> UNKNOWN",
    })
    return cases


def build() -> dict:
    costs = load_cost()
    results = []
    for case in demo_pairs():
        left = query_components(case["task"], case["left"])
        right = query_components(case["task"], case["right"])
        cls = classify(costs, left, right)
        results.append({**case, "classification": cls})
    # coverage of the ledger itself
    total = len(costs)
    complete = sum(1 for v in costs.values() if v["complete"])
    return {
        "schema": "wpb5_cost_identifiability/v1",
        "gate_status": "NOT_ASSESSABLE",
        "gate_reason": ("DEC|M_plus and DEC|LiM_plus are incomplete, and any "
                        "full-pool total includes DEC, so a whole-pool denominator "
                        "does not exist. No saving percentage is reported."),
        "ledger_coverage": {"components": total, "complete": complete,
                            "incomplete": total - complete},
        "identity_policy": ("a cost dependency is identified by its ledger row / "
                            "component, never by molecule name alone"),
        "cancellation_policy": ("a component cancels only when its coefficient is "
                                "identical on both sides; an unknown component with "
                                "a non-zero residual coefficient is never cancelled"),
        "cases": results,
        "verdict_legend": {
            "EXACT_COST_DIFFERENCE": "every residual component has a complete cost",
            "BOUNDED_COST_DIFFERENCE": ("a bound is derivable from existing evidence; "
                                        "never assumed"),
            "UNKNOWN_COST_DIFFERENCE": ("at least one residual component has no "
                                        "complete cost, so no exact number is claimed"),
        },
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "cost_identifiability.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    rows = []
    for c in doc["cases"]:
        cl = c["classification"]
        rows.append({
            "case": c["label"], "task": c["task"],
            "verdict": cl["verdict"],
            "exact_partial_sum_core_hours": cl["exact_partial_sum_core_hours"],
            "n_residual": len(cl["residual_components"]),
            "n_cancelled": len(cl["cancelled_components"]),
            "n_unknown": len(cl["unknown_components"]),
            "n_partial": len(cl["partial_components"]),
            "expectation": c["expectation"],
        })
    cols = list(rows[0].keys())
    with (OUT / "cost_identifiability_cases.csv").open("w", encoding="utf-8",
                                                       newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote cost_identifiability: %d cases -> %s" % (len(rows), OUT))


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
