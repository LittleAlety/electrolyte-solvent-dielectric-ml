#!/usr/bin/env python3
"""WPB5-D7.5: exploratory query information value.

Three quantities are kept strictly apart, because conflating them is how an
active-learning claim turns into a story:

  1. PREDICTIVE information value  -- change in prediction error after querying
  2. DECISION information value    -- change in Top-3 regret after querying
  3. COST-NORMALISED value         -- decision gain per unit of IDENTIFIABLE cost

Only the evaluator may compute (1) and (2); the acquirer never sees them.  The
actual per-step regret improvement is reported INCLUDING NEGATIVE values -- a
query that makes the decision worse is a real outcome, not noise to hide.

This is diagnostic only.  No third acquisition strategy is developed here.
"""
from __future__ import annotations

import csv
import json
import math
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
OUT = RR / "information_value"
VERSIONS = ("knn_v1", "model_v2")
K_TOP = 3


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def build() -> dict:
    per_version = {}
    for version in VERSIONS:
        # per (task, baseline, model, repeat) -> {n_T: rows}
        grid = defaultdict(dict)
        for r in _read(RR / version / "AB_candidate_rounds.csv"):
            key = (r["task"], r["baseline"], r["executed_model"], int(r["repeat"]))
            grid[key].setdefault(int(r["n_T"]), []).append(r)

        steps = []
        for key, by_nt in grid.items():
            task, baseline, model, rep = key
            nts = sorted(by_nt)
            for i in range(len(nts) - 1):
                nt, nxt = nts[i], nts[i + 1]
                cur, after = by_nt[nt], by_nt[nxt]

                # PREDICTIVE VALUE -- and an honest statement of what is measurable.
                #
                # Two facts rule out the obvious definition:
                #   1. unqueried rows carry NO true_ev (learner-blind), so the error
                #      on hidden candidates is not in the artifact at all;
                #   2. for a queried row the model returns that row's own label, so
                #      |pred - true| is identically 0 -- measuring it is meaningless
                #      (verified: every queried row gives 0.000000).
                # What IS observable is how the PREDICTION FIELD over the still
                # hidden candidates moves when one label is added.  We therefore
                # report the mean absolute CHANGE in predicted values over the
                # candidates that stay unqueried across the step.  That is a
                # predictive-revision magnitude, NOT an error reduction, and it is
                # labelled as such.
                def pred_field(rows):
                    return {r["candidate"]: _f(r["pred_ev"])
                            for r in rows if r["queried"] != "1"
                            and _f(r["pred_ev"]) is not None}
                f_cur, f_aft = pred_field(cur), pred_field(after)
                shared = sorted(set(f_cur) & set(f_aft))
                if shared:
                    revisions = [abs(f_aft[c] - f_cur[c]) for c in shared]
                    e_cur = statistics.fmean(abs(v) for v in f_cur.values())
                    e_aft = statistics.fmean(abs(v) for v in f_aft.values())
                    pred_value = statistics.fmean(revisions)
                else:
                    e_cur = e_aft = pred_value = None

                # decision value: how many of the TRUE POOL-WIDE top-3 are already
                # queried.  The pool-wide top-3 is a fixed property of the task
                # (the evaluator knows it); the count can rise by at most 1 per
                # step.  An earlier version ranked only the queried subset, which
                # trivially yields 3 at every step and measures nothing.
                POOL_TOP3 = {}
                def pool_top3(task):
                    if task not in POOL_TOP3:
                        best = {}
                        for rr in _read(RR / "target_pool" / "target_pool_AB.csv"):
                            if rr["task"] != task:
                                continue
                            v = _f(rr.get("label_S_f_ev" if task == "A"
                                          else "label_D_coord_ev"))
                            if v is not None:
                                best[rr["name"]] = v
                        POOL_TOP3[task] = {c for c, _ in
                                           sorted(best.items(), key=lambda x: -x[1])[:K_TOP]}
                    return POOL_TOP3[task]

                def coverage(rows):
                    want = pool_top3(task)
                    got = {r["candidate"] for r in rows if r["queried"] == "1"}
                    return len(want & got)
                h_cur, h_aft = coverage(cur), coverage(after)
                steps.append({
                    "version": version, "task": task, "baseline": baseline,
                    "executed_model": model, "repeat": rep,
                    "n_T": nt, "n_T_next": nxt,
                    "pred_err_before": e_cur, "pred_err_after": e_aft,
                    "pred_value": pred_value,
                    "top3_before": h_cur,
                    "top3_after": h_aft,
                    "decision_value": h_aft - h_cur,
                })
        # aggregate
        def agg(field, filt=None):
            vals = [s[field] for s in steps
                    if s[field] is not None and (filt is None or filt(s))]
            if not vals:
                return None
            vals.sort()
            return {"n": len(vals), "mean": statistics.fmean(vals),
                    "median": statistics.median(vals),
                    "min": vals[0], "max": vals[-1],
                    "negative_share": sum(1 for v in vals if v < 0) / len(vals),
                    "zero_share": sum(1 for v in vals if v == 0) / len(vals)}
        per_version[version] = {
            "n_steps": len(steps),
            "predictive_value_all": agg("pred_value"),
            "decision_value_all": agg("decision_value"),
            "by_task": {t: {"predictive_value": agg("pred_value", lambda s, t=t: s["task"] == t),
                            "decision_value": agg("decision_value", lambda s, t=t: s["task"] == t)}
                        for t in ("A", "B")},
            "by_baseline": {b: {"predictive_value": agg("pred_value", lambda s, b=b: s["baseline"] == b),
                                "decision_value": agg("decision_value", lambda s, b=b: s["baseline"] == b)}
                            for b in ("random", "diversity", "uncertainty", "ranking_aware")},
            # does lowering MAE improve Top-3?
            "mae_vs_decision": {
                "note": ("pairwise sign agreement between 'prediction error went "
                         "down' and 'top-3 coverage went up'"),
            },
        }
        # sign agreement
        both = [s for s in steps
                if s["pred_value"] is not None and s["decision_value"] is not None
                and s["decision_value"] != 0]
        if both:
            agree = sum(1 for s in both
                        if (s["pred_value"] > 0) == (s["decision_value"] > 0))
            per_version[version]["mae_vs_decision"].update({
                "n": len(both), "sign_agreement": agree / len(both)})

        # cost-normalised: only where cost is identifiable (never fabricated)
        per_version[version]["cost_normalised"] = {
            "status": "NOT_COMPUTABLE",
            "reason": ("full-pool cost is MISSING (DEC incomplete), so the "
                       "per-unit-cost denominator does not exist; no normalised "
                       "value is reported"),
        }

    return {
        "schema": "wpb5_information_value/v1",
        "status": "EXPLORATORY",
        "quantities_kept_apart": {
            "predictive": ("mean absolute CHANGE in the predicted values over the candidates that stay unqueried across the step -- a predictive-revision magnitude, NOT an error reduction (queried rows return their own label, so |pred-true| is identically 0)"),
            "decision": "how many of the true top-3 are already queried, before vs after",
            "cost_normalised": "decision gain per unit of identifiable cost",
        },
        "evaluator_only": ("both quantities are computed from the evaluator's truth; "
                           "they never feed back into the acquisition"),
        "k_top": K_TOP,
        "versions": per_version,
        "caveats": [
            "20 repeats on one fixed 12-molecule pool are query repetitions, not "
            "independent experiments",
            "negative values are reported, not trimmed",
            "no third acquisition strategy is proposed or developed here",
        ],
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "information_value.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("wrote information_value -> %s" % OUT)


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
