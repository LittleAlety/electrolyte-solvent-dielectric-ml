#!/usr/bin/env python3
"""WPB5 price-aware acquisition replay (pre-registered, pure computation).

Adds ONE new acquisition baseline, ``price_aware``, on top of the frozen replay
without touching a frozen file: the frozen module is imported and its ``Acquirer``
is subclassed for the duration of this script.

Formula (docs/WPB5_PRICE_AWARE_PREREGISTRATION_20261215.md): the same top-k
membership entropy the existing ``ranking_aware`` baseline uses, divided by the
molecule's MEASURED label cost from ``anfreq_cost_basis.csv`` (free pair for
task A, Li pair for task B).

Costs for BOTH the new arm and the frozen reference arms are recomputed from the
queried sets using the measured basis, because the frozen replay's own
``total_core_hours_incl_prerequisite`` is empty (it was priced from the legacy
ledger).
"""
from __future__ import annotations

import csv
import json
import math
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import run_wp5_AB_replay as R  # noqa: E402

REPO = _paths.REPO_ROOT
RR = (REPO / "outputs" / "physics_completion" / "active_learning"
      / "wpb5_full12_20261211")
OUT = RR / "price_aware"
BASIS = REPO / "outputs" / "physics_completion" / "cost" / "anfreq_cost_basis.csv"
O3_T, R3_T = 2.0 / 3.0, 0.10


def load_prices() -> dict:
    rows = list(csv.DictReader(BASIS.open(encoding="utf-8")))
    per = {(r["molecule"], r["state"]): float(r["label_total_core_hours"])
           for r in rows}
    names = sorted({r["molecule"] for r in rows})
    return {"A": {m: per[(m, "M")] + per[(m, "M_plus")] for m in names},
            "B": {m: per[(m, "LiM_plus")] + per[(m, "LiM_2plus")] for m in names}}


class PriceAwareAcquirer(R.Acquirer):
    """ranking_aware score divided by the measured label price."""
    PRICES: dict = {}
    INDEX_TO_NAME: list = []

    def next_index(self):
        if self.baseline != "price_aware":
            return super().next_index()
        unl = self._unlabeled()
        if not unl:
            return None
        if self._model_v2():
            scores = self._model_scores(unl)["topk_entropy"]
        else:
            k = min(3, len(self.visible))
            spreads = {}
            for i in unl:
                dists = sorted(
                    (math.sqrt(sum((a - b) ** 2 for a, b in
                                   zip(self.features[i], self.features[j]))), j)
                    for j in self.visible)
                neigh = [j for _, j in dists[:k]]
                vals = [self.y_vis[self.visible.index(j)] for j in neigh]
                mean = statistics.fmean(vals)
                sd = statistics.pstdev(vals) if len(vals) > 1 else 0.0
                spreads[i] = (mean, sd if sd > 0 else 1e-6)
            best_three = sorted(spreads, key=lambda i: -spreads[i][0])[:3]
            third = spreads[best_three[-1]][0] if best_three else 0.0
            scores = {}
            for i in unl:
                mean, sd = spreads[i]
                z = (third - mean) / sd
                p = 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))
                p = min(max(p, 1e-12), 1.0 - 1e-12)
                scores[i] = -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
        return max(unl, key=lambda i: (
            scores.get(i, 0.0) / max(self.PRICES.get(self.INDEX_TO_NAME[i], 1.0), 1e-6),
            -i))


def run_price_aware(repeats: int = 20) -> tuple:
    prices = load_prices()
    names_by_task = {}
    for task in ("A", "B"):
        _, _, names, _ = R._pool(task, run_root=RR)
        names_by_task[task] = names

    cand, sums = [], []
    for model in R.MODELS:
        for task in sorted(R.TASK_LABEL):
            PriceAwareAcquirer.INDEX_TO_NAME = names_by_task[task]
            PriceAwareAcquirer.PRICES = prices[task]
            for repeat in range(repeats):
                c, s = R.replay_one(task, "price_aware", repeat, model,
                                    "model_v2", run_root=RR)
                for r in c + s:
                    r["executed_model"] = model
                    r["variant"] = "model_v2"
                cand.extend(c)
                sums.extend(s)
    return prices, cand, sums


def queried_costs(cand_rows: list, prices: dict) -> dict:
    """{(task, acq, model, repeat, n_T) -> measured total core-hours}"""
    out = {}
    for r in cand_rows:
        key = (r.get("variant", ""), r["task"], r["baseline"],
               r["executed_model"], int(r["repeat"]), int(r["n_T"]))
        if r.get("queried") != "1":
            continue
        cost = out.setdefault(key, 0.0)
        out[key] = cost + prices[r["task"]][r["candidate"]]
    # task B prerequisite: the free pair of every pool molecule, paid once
    prereq = sum(prices["A"].values())
    return out, prereq


def success_cost(summary_rows: list, cand_costs: dict, prereq: float,
                 task: str, baseline: str, model: str, variant: str) -> dict:
    by_rep = {}
    for r in summary_rows:
        if r["task"] != task or r["baseline"] != baseline:
            continue
        if r.get("executed_model") != model or r.get("variant") != variant:
            continue
        by_rep.setdefault(int(r["repeat"]), []).append(r)
    succ = []
    for rep, rs in by_rep.items():
        rs = sorted(rs, key=lambda r: int(r["n_T"]))
        for r in rs:
            if (float(r["O_3"]) >= O3_T and float(r["R_3_mean_ev"]) <= R3_T):
                key = (variant, task, baseline, model, rep, int(r["n_T"]))
                cost = cand_costs.get(key, 0.0) + (prereq if task == "B" else 0.0)
                succ.append({"repeat": rep, "n_T": int(r["n_T"]), "cost": cost})
                break
    return {"n_success": len(succ), "n_repeats": len(by_rep),
            "median_cost_to_success": (statistics.median([x["cost"] for x in succ])
                                       if succ else None)}


def main() -> int:
    prices, cand, sums = run_price_aware()
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "AB_candidate_rounds.csv").open("w", encoding="utf-8", newline="") as fh:
        cols = list(cand[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader(); w.writerows(cand)
    with (OUT / "AB_round_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        cols = list(sums[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader(); w.writerows(sums)

    ref_cand, ref_sum = [], []
    for variant in ("knn_v1", "model_v2"):
        base = RR / variant
        if not (base / "AB_candidate_rounds.csv").is_file():
            continue
        with (base / "AB_candidate_rounds.csv").open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                r["variant"] = variant
                ref_cand.append(r)
        with (base / "AB_round_summary.csv").open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                r["variant"] = variant
                ref_sum.append(r)

    pa_costs, prereq = queried_costs(cand, prices)
    ref_costs, _ = queried_costs(ref_cand, prices)

    report = {"schema": "wpb5_price_aware/v1", "preregistration":
              "docs/WPB5_PRICE_AWARE_PREREGISTRATION_20261215.md",
              "prices": prices, "prerequisite_core_hours": prereq,
              "comparisons": {}}
    for task in ("A", "B"):
        for model in R.MODELS:
            for baseline in ("ranking_aware", "uncertainty"):
                pa = success_cost(sums, pa_costs, prereq, task, "price_aware",
                                  model, "model_v2")
                rb = success_cost(ref_sum, ref_costs, prereq, task, baseline,
                                  model, "model_v2")

                def verdict(a, b):
                    if a["n_success"] == 0 or b["n_success"] == 0:
                        return "INSUFFICIENT_SUCCESS"
                    if (a["n_success"] >= b["n_success"]
                            and a["median_cost_to_success"]
                            <= 0.8 * b["median_cost_to_success"]):
                        return "LOWER_COST"
                    return "NOT_DEMONSTRATED"
                key = "%s|%s|%s|model_v2" % (task, model, baseline)
                report["comparisons"][key] = {
                    "price_aware": pa, "reference": rb,
                    "verdict": verdict(pa, rb),
                }
    (OUT / "price_aware_report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("wrote", OUT)
    for k, v in report["comparisons"].items():
        print("  %-45s pa=%s ref=%s -> %s"
              % (k, v["price_aware"]["n_success"], v["reference"]["n_success"],
                 v["verdict"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
