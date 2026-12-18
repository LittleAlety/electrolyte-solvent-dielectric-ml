#!/usr/bin/env python3
"""WPB5 G3 re-assessment: price the FROZEN replay on the measured AnFreq basis.

D8 recorded ``G3_cost_effectiveness = NOT_ASSESSABLE`` for one reason: the ledger's
DEC rows (``DEC|M_plus``, ``DEC|LiM_plus``) were incomplete, and any full-pool total
includes DEC, so no denominator existed.  That was a DATA gap, not a scientific
result.  ``build_anfreq_cost_basis.py`` closed it with 48/48 measured legs on the
accepted protocol, so the same question can now be asked properly.

What this module does -- and deliberately does NOT do
-----------------------------------------------------
It re-prices the EXISTING replay; it does not re-run it, and it does not touch any
frozen artifact.  For every (variant, task, acquisition, executed model, repeat,
n_T) row of the replay it reconstructs the queried molecule set, multiplies it by the
measured per-label cost, and reports:

  * a complete absolute cost denominator (every molecule priced, DEC included);
  * the cost each acquisition strategy actually spends for its n_T labels;
  * a paired cost difference against the same comparison D7.2 used for quality.

Then it re-classifies the closed-form identifiability cases on the new basis, and
states G3 as ASSESSABLE with an explicit outcome.  The outcome is allowed to be
"no advantage" -- a cost denominator existing does not create a benefit.

Cost model (identical to D7.4's dependency identity, now with measured values):

  task A  a query on molecule X pays X's free-label pair  (M + M_plus)
  task B  pays the free-label pair of ALL pool molecules ONCE (prerequisite),
          plus the Li pair of each queried molecule      (LiM_plus + LiM_2plus)

The ``M`` component is the accepted ``M_tzvpd`` leg, which is what the basis prices
under the label ``M``.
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
OUT = RR / "cost_reassessment"
BASIS = REPO / "outputs" / "physics_completion" / "cost" / "anfreq_cost_basis.csv"

VARIANTS = ("model_v2", "knn_v1")
TASKS = ("A", "B")
ACQ = ("random", "diversity", "uncertainty", "ranking_aware")
FREE = ("M", "M_plus")
LI = ("LiM_plus", "LiM_2plus")
FOCUS_NT = tuple(range(4, 10))
EXCLUDED_NT = (12,)


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_basis() -> tuple:
    """{(molecule, label) -> {leg, prep, total}} plus the coverage record.

    A label costs TWO AnFreq passes: the prep pass that produced its start geometry
    and the evidence pass that was accepted.  Both are measured; ``leg`` is the
    slurm-accounted evidence pass and ``prep`` the wall-derived prep pass.
    """
    cost = {}
    meta = {}
    for r in _read(BASIS):
        if (r.get("cost_status") or "") != "complete":
            continue
        leg = float(r["core_hours"])
        prep = float(r["prep_core_hours"]) if r.get("prep_core_hours") else None
        cost[(r["molecule"], r["state"])] = {
            "leg": leg, "prep": prep,
            "total": float(r["label_total_core_hours"]) if prep is not None else leg,
        }
        meta[(r["molecule"], r["state"])] = {"measure": r["measure"],
                                             "leg": r["cohort_leg"],
                                             "provenance": r["accepted_run_provenance"]}
    return cost, meta


def load_queries(variant: str) -> dict:
    """{(task, acq, model, repeat, n_T) -> [molecule, ...]} for one replay variant."""
    path = RR / variant / "AB_candidate_rounds.csv"
    out = defaultdict(list)
    for r in _read(path):
        if r.get("queried") == "1":
            out[(r["task"], r["baseline"], r["executed_model"],
                 r["repeat"], r["n_T"])].append(r["candidate"])
    return out


def pool_names(cost: dict) -> list:
    return sorted({m for (m, _s) in cost})


def label_cost(cost: dict, task: str, mol: str) -> dict:
    """Cost of one query on ``mol``, split into evidence pass and prep pass."""
    states = FREE if task == "A" else LI
    parts = [cost[(mol, s)] for s in states]
    return {"leg": sum(p["leg"] for p in parts),
            "prep": sum(p["prep"] for p in parts if p["prep"] is not None),
            "total": sum(p["total"] for p in parts)}


def prerequisite_cost(cost: dict, task: str, pool: list) -> dict:
    if task != "B":
        return {"leg": 0.0, "prep": 0.0, "total": 0.0}
    parts = [cost[(m, s)] for m in pool for s in FREE]
    return {"leg": sum(p["leg"] for p in parts),
            "prep": sum(p["prep"] for p in parts if p["prep"] is not None),
            "total": sum(p["total"] for p in parts)}


def build() -> dict:
    cost, meta = load_basis()
    pool = pool_names(cost)
    missing = [(m, s) for m in pool for s in FREE + LI if (m, s) not in cost]
    if missing:
        raise SystemExit("basis is not complete for the cost model: %s" % missing[:5])

    prereq = {t: prerequisite_cost(cost, t, pool) for t in TASKS}
    free_pair = {m: label_cost(cost, "A", m) for m in pool}
    li_pair = {m: label_cost(cost, "B", m) for m in pool}

    rows = []
    for variant in VARIANTS:
        queries = load_queries(variant)
        for r in _read(RR / variant / "AB_round_summary.csv"):
            key = (r["task"], r["baseline"], r["executed_model"],
                   r["repeat"], r["n_T"])
            q = queries.get(key)
            if q is None:
                raise SystemExit("no candidate rows for replay key %s" % (key,))
            task = r["task"]
            pair = free_pair if task == "A" else li_pair
            labels = sum(pair[m]["total"] for m in q)
            legs = sum(pair[m]["leg"] for m in q)
            prep = sum(pair[m]["prep"] for m in q)
            total = labels + prereq[task]["total"]
            rows.append({
                "variant": variant, "task": task, "acquisition": r["baseline"],
                "executed_model": r["executed_model"], "repeat": int(r["repeat"]),
                "n_T": int(r["n_T"]), "O_3": float(r["O_3"]) if r["O_3"] else None,
                "n_queried": len(q),
                "labels_leg_core_hours": round(legs, 6),
                "labels_prep_core_hours": round(prep, 6),
                "labels_core_hours": round(labels, 6),
                "prerequisite_leg_core_hours": round(prereq[task]["leg"], 6),
                "prerequisite_prep_core_hours": round(prereq[task]["prep"], 6),
                "prerequisite_core_hours": round(prereq[task]["total"], 6),
                "total_core_hours": round(total, 6),
                "cost_status": "complete",
                "cost_measure": ("anfreq_cost_basis label_total (evidence pass + prep "
                                 "pass, 48/48 measured)"),
            })

    # --- aggregate over the 20 query repetitions -------------------------------
    agg = defaultdict(list)
    for r in rows:
        agg[(r["variant"], r["task"], r["acquisition"], r["executed_model"],
             r["n_T"])].append(r)
    summary = []
    for (variant, task, acq, em, n_T), rs in sorted(agg.items()):
        tot = [x["total_core_hours"] for x in rs]
        o3 = [x["O_3"] for x in rs if x["O_3"] is not None]
        summary.append({
            "variant": variant, "task": task, "acquisition": acq,
            "executed_model": em, "n_T": n_T, "repeats": len(rs),
            "mean_total_core_hours": round(statistics.mean(tot), 6),
            "mean_prerequisite_core_hours": round(prereq[task]["total"], 6),
            "mean_labels_core_hours": round(
                statistics.mean([x["labels_core_hours"] for x in rs]), 6),
            "sd_total_core_hours": round(statistics.pstdev(tot), 6),
            "min_total_core_hours": round(min(tot), 6),
            "max_total_core_hours": round(max(tot), 6),
            "cost_per_label_core_hours": round(
                statistics.mean(tot) / n_T if task == "A" else
                statistics.mean([x["labels_core_hours"] for x in rs]) / n_T, 6),
            "mean_O_3": round(statistics.mean(o3), 6) if o3 else None,
            "in_focus_band": n_T in FOCUS_NT,
        })

    # --- paired cost difference: model_v2 vs knn_v1 on the same quality axis ---
    by_key = {(r["variant"], r["task"], r["acquisition"], r["executed_model"],
               r["repeat"], r["n_T"]): r for r in rows}
    paired = []
    for (variant, task, acq, em, rep, n_T), r in by_key.items():
        if variant != "model_v2":
            continue
        other = by_key.get(("knn_v1", task, acq, em, rep, n_T))
        if other is None:
            continue
        paired.append({
            "task": task, "acquisition": acq, "executed_model": em,
            "repeat": rep, "n_T": n_T,
            "d_total_core_hours": round(r["total_core_hours"] -
                                        other["total_core_hours"], 6),
            "d_O_3": (round(r["O_3"] - other["O_3"], 6)
                      if (r["O_3"] is not None and other["O_3"] is not None) else None),
        })
    paired_agg = defaultdict(list)
    for p in paired:
        paired_agg[(p["task"], p["acquisition"], p["n_T"])].append(p)
    paired_summary = []
    for (task, acq, n_T), ps in sorted(paired_agg.items()):
        dcost = [x["d_total_core_hours"] for x in ps]
        do3 = [x["d_O_3"] for x in ps if x["d_O_3"] is not None]
        paired_summary.append({
            "task": task, "acquisition": acq, "n_T": n_T, "pairs": len(ps),
            "mean_d_total_core_hours": round(statistics.mean(dcost), 6),
            "sd_d_total_core_hours": round(statistics.pstdev(dcost), 6),
            "mean_d_O_3": round(statistics.mean(do3), 6) if do3 else None,
            "cost_identical_across_variants": all(abs(x) < 1e-9 for x in dcost),
        })

    # --- how far can one strategy's spend per label differ at all? ------------
    per_label = {m: free_pair[m]["total"] for m in pool}
    li_per_label = {m: li_pair[m]["total"] for m in pool}
    cost_range = {
        "pool": pool,
        "free_pair_core_hours_by_molecule": {m: round(v, 6) for m, v in per_label.items()},
        "li_pair_core_hours_by_molecule": {m: round(v, 6) for m, v in li_per_label.items()},
        "free_pair_min_max": [round(min(per_label.values()), 6),
                              round(max(per_label.values()), 6)],
        "li_pair_min_max": [round(min(li_per_label.values()), 6),
                            round(max(li_per_label.values()), 6)],
        "cheapest_free": min(per_label, key=per_label.get),
        "priciest_free": max(per_label, key=per_label.get),
        "prerequisite_core_hours": {t: round(prereq[t]["total"], 6) for t in TASKS},
        "meaning": ("two strategies querying the same NUMBER of labels can still "
                    "differ in cost, because molecules differ in price; this range "
                    "bounds what a cost-effectiveness claim could ever be about"),
    }

    # --- identifiability reclassification on the complete basis ---------------
    ident = _identifiability(cost, prereq, pool)

    # --- verdict --------------------------------------------------------------
    focus = [p for p in paired_summary if p["n_T"] in FOCUS_NT]
    cost_never_differs = all(p["cost_identical_across_variants"] for p in paired_summary)
    return {
        "schema": "wpb5_cost_reassessment/v1",
        "unit_of_comparison": ("paired on (task, acquisition, executed_model, repeat, "
                               "n_T); the two sides differ only in the acquisition "
                               "model suite (model_v2 vs knn_v1)"),
        "repeats_are": ("20 random query repetitions on one fixed 12-molecule pool, "
                        "NOT 20 independent chemistry experiments"),
        "cost_basis": {
            "source": "outputs/physics_completion/cost/anfreq_cost_basis.csv",
            "accepted_states": 48, "complete": len(cost),
            "missing": 48 - len(cost),
            "measures": sorted({m["measure"] for m in meta.values()}),
            "note": ("the accepted M slot is the M_tzvpd leg, which is what the "
                     "basis prices under the label M"),
        },
        "g3_status": {
            "previous": "NOT_ASSESSABLE",
            "previous_reason": ("DEC|M_plus and DEC|LiM_plus incomplete in the "
                                "ledger, so no full-pool denominator existed"),
            "complete_absolute_cost": "ASSESSABLE",
            "why_now": ("all 48 accepted legs are measured on the accepted AnFreq "
                        "protocol, DEC included"),
            "verdict": "COST_DENOMINATOR_EXISTS_NO_ADVANTAGE_TO_CERTIFY",
            "full_certification": "NOT_CERTIFIED",
            "certification_blocker": (
                "certification needs a quality advantage to purchase; D7.2 found no "
                "demonstrated advantage, so there is nothing for the cost saving to "
                "buy. A denominator existing does not create a benefit."),
        },
        "cost_range": cost_range,
        "reprice_summary": summary,
        "paired_cost": paired_summary,
        "paired_cost_focus_band": focus,
        "cost_never_differs_between_variants": cost_never_differs,
        "identifiability": ident,
        "quality_reference": {
            "source": "paired_comparison/paired_comparison.json",
            "verdict_counts": _verdict_counts(),
            "note": ("quality verdicts are D7.2's and are not recomputed here; this "
                     "module only adds the cost side"),
        },
        "policy": ("no saving percentage is reported against a whole-pool "
                   "denominator; costs are measured per label, never estimated"),
    }


def _verdict_counts() -> dict:
    p = RR / "paired_comparison" / "paired_comparison.json"
    if not p.is_file():
        return {}
    return json.loads(p.read_text(encoding="utf-8")).get("verdict_counts", {})


def _identifiability(cost: dict, prereq: dict, pool: list) -> dict:
    """The D7.4 closed-form cases, re-run against the COMPLETE basis."""
    names = sorted(pool)

    def components(task, names_q):
        comp = defaultdict(int)
        if task == "B":
            for n in names_q:
                for s in FREE:
                    comp["TASK_B|PREREQ|%s|%s" % (n, s)] += 1
            for n in names_q:
                for s in LI:
                    comp["%s|%s" % (n, s)] += 1
        else:
            for n in names_q:
                for s in FREE:
                    comp["%s|%s" % (n, s)] += 1
        return dict(comp)

    def classify(left, right):
        residual, cancelled, known, unknown = {}, [], 0.0, []
        for k in sorted(set(left) | set(right)):
            coef = right.get(k, 0) - left.get(k, 0)
            if coef == 0:
                cancelled.append(k)
                continue
            residual[k] = coef
            parts = k.split("|")
            mol, st = (parts[2], parts[3]) if parts[0] == "TASK_B" else (parts[0], parts[1])
            ch = cost.get((mol, st))
            if ch is None:
                unknown.append({"component": k, "coefficient": coef,
                                "reason": "no measured cost"})
            else:
                known += coef * ch["total"]
        return {
            "residual_components": residual,
            "cancelled_components": cancelled,
            "exact_sum_core_hours": round(known, 6),
            "unknown_components": unknown,
            "verdict": ("EXACT_COST_DIFFERENCE" if not unknown
                        else "UNKNOWN_COST_DIFFERENCE"),
        }

    cases = []
    a = names[:4]
    cases.append(("identical query set (control)", "A", a, list(a),
                  "all components cancel -> exact difference 0"))
    left = [n for n in names[:5] if n != "DEC"]
    right = names[:5]
    cases.append(("DEC queried on one side only (task A free legs)", "A", left, right,
                  "DEC is now measured -> exact, no longer UNKNOWN"))
    safe = [n for n in names if n != "DEC"][:4]
    cases.append(("DEC-free pair (task A free legs)", "A", safe[:3], safe,
                  "all residual components complete -> EXACT"))
    lb = [n for n in names if n != "DEC"][:3]
    rb = [n for n in names if n != "DEC"][:4]
    cases.append(("task B, DEC-free, shared prerequisite cancels", "B", lb, rb,
                  "prerequisite cancels; Li legs complete -> EXACT"))
    lb2 = [n for n in names if n != "DEC"][:3]
    rb2 = lb2 + ["DEC"]
    cases.append(("task B, one side queries DEC Li legs", "B", lb2, rb2,
                  "DEC Li now measured -> exact, no longer UNKNOWN"))

    out = []
    for label, task, l, r, expectation in cases:
        cl = classify(components(task, l), components(task, r))
        out.append({"case": label, "task": task, "left": l, "right": r,
                    "expectation": expectation, "classification": cl})
    return {
        "cases": out,
        "all_exact": all(c["classification"]["verdict"] == "EXACT_COST_DIFFERENCE"
                         for c in out),
        "meaning": ("on the ledger basis two cases were UNKNOWN because DEC was "
                    "unpriced; on the measured basis every residual component has "
                    "a measured cost, so the differences are exact"),
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "cost_reassessment.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")

    def dump(name, rows, cols=None):
        if not rows:
            return
        cols = cols or list(rows[0].keys())
        with (OUT / name).open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    dump("cost_reprice_summary.csv", doc["reprice_summary"])
    dump("paired_cost.csv", doc["paired_cost"])
    dump("identifiability_cases.csv", [
        {"case": c["case"], "task": c["task"],
         "verdict": c["classification"]["verdict"],
         "exact_sum_core_hours": c["classification"]["exact_sum_core_hours"],
         "n_residual": len(c["classification"]["residual_components"]),
         "n_cancelled": len(c["classification"]["cancelled_components"]),
         "expectation": c["expectation"]}
        for c in doc["identifiability"]["cases"]])
    print("wrote cost_reassessment -> %s" % OUT)
    print("  complete absolute cost: %s" % doc["g3_status"]["complete_absolute_cost"])
    print("  all identifiability cases exact: %s"
          % doc["identifiability"]["all_exact"])
    print("  cost identical between variants: %s"
          % doc["cost_never_differs_between_variants"])


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
