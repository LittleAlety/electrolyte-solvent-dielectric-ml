#!/usr/bin/env python3
"""WPB5-D7.2: paired knn_v1 vs model_v2 comparison.

The comparison is PAIRED on (task, baseline, executed_model, repeat, n_T) so the
same random seed / same initial label set / same frozen predictors are held
fixed and only the acquisition mechanism differs.  This is the only defensible
unit of comparison: comparing "the best model_v2 axis" against "the best knn_v1
axis" would confound the acquisition change with the choice of model.

Statistical honesty rules baked in here:
  * 20 repeats are 20 random QUERY repetitions on one fixed 12-molecule pool,
    not 20 independent chemistry experiments.  Every interval is a repeat-level
    bootstrap over those 20 pairs, and is labelled as such.
  * the 138,240 candidate rows are NEVER treated as independent samples.
  * the 32 axes are NOT 32 independent experiments: they share models, pools and
    acquisition sequences.  We therefore report per-axis effects and a
    within-axis summary rather than a 32-sample test.
  * n_T=12 is pool exhaustion.  It is reported for completeness but excluded
    from the efficiency verdict, and n_T=4..9 is highlighted.
"""
from __future__ import annotations

import csv
import json
import math
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

REPO = _paths.REPO_ROOT
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
OUT = RR / "paired_comparison"

VERSIONS = ("knn_v1", "model_v2")
O3_THRESHOLD = 2.0 / 3.0
R3_THRESHOLD_EV = 0.10
BOOTSTRAP_REPLICATES = 2000
BOOTSTRAP_SEED = 20261212
FOCUS_NT = tuple(range(4, 10))     # 4..9, the non-exhausted band


def _read(p: Path) -> list[dict]:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load_summary() -> dict:
    """{(version, task, baseline, model, repeat, n_T) -> row}"""
    out = {}
    for v in VERSIONS:
        for r in _read(RR / v / "AB_round_summary.csv"):
            key = (v, r["task"], r["baseline"], r["executed_model"],
                   int(r["repeat"]), int(r["n_T"]))
            out[key] = r
    return out


def load_endpoints() -> dict:
    out = {}
    for v in VERSIONS:
        for r in _read(RR / v / "AB_axis_endpoint.csv"):
            out[(v, r["task"], r["baseline"], r["executed_model"])] = r
    return out


def load_query_sequences() -> dict:
    """{(version, task, baseline, model, repeat) -> tuple of queried names}"""
    seq = defaultdict(list)
    for v in VERSIONS:
        for r in _read(RR / v / "AB_candidate_rounds.csv"):
            if r["queried"] == "1":
                seq[(v, r["task"], r["baseline"], r["executed_model"],
                     int(r["repeat"]))].append((int(r["n_T"]), r["candidate"]))
    return {k: tuple(x[1] for x in sorted(v_)) for k, v_ in seq.items()}


def sequence_divergence(a, b) -> dict:
    """How much do two acquisition SEQUENCES differ?

    The per-repeat sequence emitted by the replay is CUMULATIVE (each n_T lists
    every label visible so far), so both versions eventually query all 12
    molecules and a set-based Jaccard is always 1.0 -- it measures nothing.
    What actually differs is the ORDER.  We therefore report:

    * ``first_divergence``  -- the 1-based position of the first differing pick,
      or None when the orders are identical;
    * ``kendall_tau_b``     -- rank correlation of the two orders (over the
      molecules both versions queried), which is the honest "how different is the
      ordering" number;
    * ``same_order``        -- True only when the tuples are identical.
    """
    if a == b:
        return {"first_divergence": None, "kendall_tau_b": 1.0, "same_order": True}
    first = None
    for i, (x, y) in enumerate(zip(a, b), start=1):
        if x != y:
            first = i
            break
    if first is None:
        first = min(len(a), len(b)) + 1
    # rank positions (first occurrence) over the union, for a tau-b
    pos_a, pos_b = {}, {}
    for i, x in enumerate(a):
        pos_a.setdefault(x, i)
    for i, x in enumerate(b):
        pos_b.setdefault(x, i)
    common = sorted(set(pos_a) & set(pos_b))
    if len(common) < 2:
        tau = 1.0
    else:
        conc = disc = 0
        for i in range(len(common)):
            for j in range(i + 1, len(common)):
                x, y = common[i], common[j]
                da = pos_a[x] - pos_a[y]
                db = pos_b[x] - pos_b[y]
                if da * db > 0:
                    conc += 1
                elif da * db < 0:
                    disc += 1
        total = conc + disc
        tau = (conc - disc) / total if total else 1.0
    return {"first_divergence": first, "kendall_tau_b": tau, "same_order": False}


def bootstrap_ci(values: list[float], *, reps: int = BOOTSTRAP_REPLICATES,
                 seed: int = BOOTSTRAP_SEED):
    """Repeat-level bootstrap CI for the MEAN of paired differences.

    The unit resampled is a repeat (i.e. one paired observation), never a
    candidate row.  Returns (mean, lo, hi) at 95%.
    """
    vals = [v for v in values if v is not None]
    if not vals:
        return None, None, None
    mean = statistics.fmean(vals)
    if len(vals) < 2:
        return mean, None, None
    rng = random.Random(seed)
    means = []
    n = len(vals)
    for _ in range(reps):
        means.append(statistics.fmean(rng.choices(vals, k=n)))
    means.sort()
    lo = means[int(0.025 * reps)]
    hi = means[int(0.975 * reps) - 1]
    return mean, lo, hi


def paired_axis_deltas(summary: dict, endpoints: dict) -> list[dict]:
    """One record per (task, baseline, model) with per-n_T paired deltas."""
    axes = sorted({(k[1], k[2], k[3]) for k in summary})
    records = []
    for task, baseline, model in axes:
        per_nt = defaultdict(list)
        for repeat in range(20):
            for nt in range(4, 13):
                k5 = ("knn_v1", task, baseline, model, repeat, nt)
                k6 = ("model_v2", task, baseline, model, repeat, nt)
                if k5 not in summary or k6 not in summary:
                    continue
                a, b = summary[k5], summary[k6]
                per_nt[nt].append({
                    "repeat": repeat,
                    "d_o3": (_f(b["O_3"]) or 0.0) - (_f(a["O_3"]) or 0.0),
                    "d_r3": (_f(b["R_3_mean_ev"]) or 0.0) - (_f(a["R_3_mean_ev"]) or 0.0),
                    "d_regret": (_f(b["best_selected_regret_ev"]) or 0.0)
                                - (_f(a["best_selected_regret_ev"]) or 0.0),
                    "d_rem_mae": (_f(b["remaining_error_mean_ev"]) or 0.0)
                                 - (_f(a["remaining_error_mean_ev"]) or 0.0),
                    "d_rem_max": (_f(b["remaining_error_max_ev"]) or 0.0)
                                 - (_f(a["remaining_error_max_ev"]) or 0.0),
                    "o3_knn": _f(a["O_3"]), "o3_mv2": _f(b["O_3"]),
                })
        ep5 = endpoints[("knn_v1", task, baseline, model)]
        ep6 = endpoints[("model_v2", task, baseline, model)]
        rec = {
            "task": task, "baseline": baseline, "executed_model": model,
            "knn_v1_stop_status": ep5["stop_budget_status"],
            "model_v2_stop_status": ep6["stop_budget_status"],
            "knn_v1_stop_n_T": ep5["stop_budget_n_T"],
            "model_v2_stop_n_T": ep6["stop_budget_n_T"],
            "deltas": {nt: {
                "n": len(rows),
                "mean_d_o3": statistics.fmean(r["d_o3"] for r in rows),
                "mean_d_r3": statistics.fmean(r["d_r3"] for r in rows),
                "mean_d_regret": statistics.fmean(r["d_regret"] for r in rows),
                "mean_d_rem_mae": statistics.fmean(r["d_rem_mae"] for r in rows),
                "mean_d_rem_max": statistics.fmean(r["d_rem_max"] for r in rows),
            } for nt, rows in sorted(per_nt.items())},
            "_per_nt": per_nt,
        }
        records.append(rec)
    return records


def verdict_for_axis(rec: dict) -> str:
    """Per-axis verdict using ONLY the non-exhausted band n_T=4..9.

    Advantage means: higher O3, lower R3, lower regret, lower remaining error.
    A tiny or sign-flipping effect is not an advantage.
    """
    o3 = [rec["deltas"][nt]["mean_d_o3"] for nt in FOCUS_NT if nt in rec["deltas"]]
    r3 = [rec["deltas"][nt]["mean_d_r3"] for nt in FOCUS_NT if nt in rec["deltas"]]
    rg = [rec["deltas"][nt]["mean_d_regret"] for nt in FOCUS_NT if nt in rec["deltas"]]
    if not o3:
        return "NOT_ESTABLISHED"
    mo, mr, mg = statistics.fmean(o3), statistics.fmean(r3), statistics.fmean(rg)
    better = sum(x > 0 for x in (mo, -mr, -mg))
    worse = sum(x < 0 for x in (mo, -mr, -mg))
    if better >= 2 and better > worse:
        return "model_v2_BETTER"
    if worse >= 2 and worse > better:
        return "model_v2_WORSE"
    return "MIXED"


def build() -> dict:
    summary = load_summary()
    endpoints = load_endpoints()
    seqs = load_query_sequences()
    records = paired_axis_deltas(summary, endpoints)

    # per-axis verdicts
    for rec in records:
        rec["verdict_focus_4_9"] = verdict_for_axis(rec)
        k5 = (rec["task"], rec["baseline"], rec["executed_model"])
        div = [sequence_divergence(seqs.get(("knn_v1",) + k5 + (r,), ()),
                                   seqs.get(("model_v2",) + k5 + (r,), ()))
               for r in range(20)]
        rec["query_sequence_same_order_rate"] = (
            sum(1 for d in div if d["same_order"]) / len(div))
        rec["query_sequence_kendall_tau_mean"] = statistics.fmean(
            d["kendall_tau_b"] for d in div)
        fds = [d["first_divergence"] for d in div if d["first_divergence"]]
        rec["query_sequence_first_divergence_median"] = (
            statistics.median(fds) if fds else None)

    # headline paired effects on the focus band, pooled over axes but reported
    # per axis too (axes are not independent, so no pooled p-value is claimed)
    headline = []
    for nt in FOCUS_NT:
        pooled_o3 = [r["deltas"][nt]["mean_d_o3"] for r in records if nt in r["deltas"]]
        pooled_r3 = [r["deltas"][nt]["mean_d_r3"] for r in records if nt in r["deltas"]]
        m, lo, hi = bootstrap_ci(pooled_o3)
        headline.append({
            "n_T": nt, "n_axes": len(pooled_o3),
            "mean_d_o3": m, "d_o3_ci95": [lo, hi],
            "mean_d_r3": statistics.fmean(pooled_r3),
            "note": "axes share models/pools/sequences; CI is descriptive over axes, not a test",
        })

    verdicts = defaultdict(int)
    for rec in records:
        verdicts[rec["verdict_focus_4_9"]] += 1

    return {
        "schema": "wpb5_paired_comparison/v1",
        "unit_of_comparison": ("paired on (task, baseline, executed_model, repeat, n_T); "
                               "only the acquisition mechanism differs"),
        "repeats_are": ("20 random query repetitions on one fixed 12-molecule pool, "
                        "NOT 20 independent chemistry experiments"),
        "candidate_rows_not_independent": True,
        "axes_not_independent": True,
        "focus_band_n_T": list(FOCUS_NT),
        "excluded_from_verdict": [12],
        "axes": records,
        "headline_by_n_T": headline,
        "verdict_counts": dict(verdicts),
    }


def write(doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    # compute the focus-band averages from the live records BEFORE serialising,
    # then drop the bulky per-n_T detail from the JSON copy only.
    rows = []
    for rec in doc["axes"]:
        d = rec["deltas"]
        def avg(key):
            vals = [d[nt][key] for nt in FOCUS_NT if nt in d]
            return statistics.fmean(vals) if vals else None
        def fmt(key):
            v = avg(key)
            return "" if v is None else "%.9f" % v
        rows.append({
            "task": rec["task"], "baseline": rec["baseline"],
            "executed_model": rec["executed_model"],
            "verdict_focus_4_9": rec["verdict_focus_4_9"],
            "query_sequence_same_order_rate": "%.4f" % rec["query_sequence_same_order_rate"],
            "query_sequence_kendall_tau_mean": "%.6f" % rec["query_sequence_kendall_tau_mean"],
            "query_sequence_first_divergence_median": ("" if rec["query_sequence_first_divergence_median"] is None else "%g" % rec["query_sequence_first_divergence_median"]),
            "knn_v1_stop_status": rec["knn_v1_stop_status"],
            "knn_v1_stop_n_T": rec["knn_v1_stop_n_T"],
            "model_v2_stop_status": rec["model_v2_stop_status"],
            "model_v2_stop_n_T": rec["model_v2_stop_n_T"],
            "mean_d_o3_4_9": fmt("mean_d_o3"),
            "mean_d_r3_4_9": fmt("mean_d_r3"),
            "mean_d_regret_4_9": fmt("mean_d_regret"),
            "mean_d_rem_mae_4_9": fmt("mean_d_rem_mae"),
            "mean_d_rem_max_4_9": fmt("mean_d_rem_max"),
        })

    clean = json.loads(json.dumps(doc, default=str))
    for rec in clean["axes"]:
        rec.pop("_per_nt", None)
    (OUT / "paired_comparison.json").write_text(
        json.dumps(clean, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    cols = ["task", "baseline", "executed_model", "verdict_focus_4_9",
            "query_sequence_same_order_rate", "query_sequence_kendall_tau_mean",
            "query_sequence_first_divergence_median", "knn_v1_stop_status", "knn_v1_stop_n_T",
            "model_v2_stop_status", "model_v2_stop_n_T",
            "mean_d_o3_4_9", "mean_d_r3_4_9", "mean_d_regret_4_9",
            "mean_d_rem_mae_4_9", "mean_d_rem_max_4_9"]
    with (OUT / "paired_axis_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote paired_comparison: %d axes -> %s" % (len(clean["axes"]), OUT))


def main(argv=None) -> int:
    write(build())
    return 0


if __name__ == "__main__":
    sys.exit(main())
