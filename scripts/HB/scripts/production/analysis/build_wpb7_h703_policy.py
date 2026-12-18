#!/usr/bin/env python3
"""WPB7 H703: retrospective test of the decision-interval acquisition policy V(q).

Policy: pick the unqueried q that maximises
    V(q) = (R_max(D) - R_max(D_q)) / C(q)
where D carries intervals (centre = label if visible else model prediction,
half-width = h for visible, h + bootstrap sigma for unlabelled) and querying q
collapses its width to h.  Costs are the measured label costs.

Reference arms: the frozen replay's random / diversity / uncertainty /
ranking_aware predictions (same pool, same executed models, same repeats),
scored with the SAME "determined" rule: M_k > 0 on prediction-centred intervals
of half-width h.

Pre-registered success: median cumulative cost to a determined Top-k at least
20% below ranking_aware AND no fewer successful repeats.
"""
from __future__ import annotations

import csv
import json
import random
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import run_wp5_AB_replay as R  # noqa: E402

REPO = _paths.REPO_ROOT
RR = (REPO / "outputs" / "physics_completion" / "active_learning"
      / "wpb5_full12_20261211")
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
POOL = RR / "target_pool" / "target_pool_AB.csv"
COSTBASIS = REPO / "outputs" / "physics_completion" / "cost" / "anfreq_cost_basis.csv"
H = {"A": 0.0456, "B": 0.1074}
VALCOL = {"A": "label_S_f_ev", "B": "label_D_coord_ev"}
K = 4
REPEATS = 20


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _costs() -> dict:
    per = {}
    for r in _read(COSTBASIS):
        per.setdefault(r["molecule"], {})[r["state"]] = float(r["label_total_core_hours"])
    return {m: d.get("M", 0.0) + d.get("M_plus", 0.0) for m, d in per.items()}


def _margin(centers: dict, h, k) -> float:
    names = sorted(centers, key=lambda n: -centers[n])
    if len(names) <= k:
        return 0.0
    T = names[:k]
    return min(centers[n] - (h[n] if isinstance(h, dict) else h) for n in T) - max(
        centers[n] + (h[n] if isinstance(h, dict) else h) for n in names[k:])


def _rmax(centers: dict, half: dict, k) -> float:
    """worst-case selection regret on the box (vertex search, same as T3)."""
    names = sorted(centers)
    U = {n: centers[n] + half[n] for n in names}
    L = {n: centers[n] - half[n] for n in names}
    T = set(sorted(names, key=lambda n: -centers[n])[:k])
    nonT = [n for n in names if n not in T]
    best = 0.0

    def regret(x):
        topset = set(sorted(names, key=lambda n: (-x[n], n))[:k])
        return sum(x[n] for n in topset) - sum(x[n] for n in T)

    for m in range(0, k + 1):
        A = sorted(nonT, key=lambda n: -U[n])[:m]
        B = sorted(T, key=lambda n: L[n])[:m]
        S = (T - set(B)) | set(A)
        best = max(best, regret({n: (U[n] if n in S else L[n]) for n in names}))
    return best


def policy_run(task: str, model: str, repeat: int, cost: dict, h: float) -> dict:
    X, yvec, nm, _ = R._pool(task, run_root=RR)
    n = len(nm)
    y = {i: float(yvec[i]) for i in range(n)}
    visible = sorted(R.initial_visible("AB|" + task, repeat, n,
                                       R.INITIAL_SEED_SIZE))
    rng = random.Random(R.stable_seed("AB|" + task, repeat,
                                      "acquisition|decision_value"))
    rounds = []
    while True:
        preds = R._predict(X, [y[i] for i in range(n)], visible, n, model)
        unl = [i for i in range(n) if i not in visible]
        centers = {i: (y[i] if i in visible else float(preds[i]))
                   for i in range(n)}
        half = {i: h for i in visible}
        if unl:
            acq = R.Acquirer(X, visible, [y[i] for i in visible],
                             "ranking_aware", rng, acq_version="model_v2",
                             model=model,
                             bootstrap_seed=R._bootstrap_seed_for(
                                 task, repeat, model, len(visible)))
            sc = acq._model_scores(unl)
            sigma = list(sc["uncertainty"])
            for j, i in enumerate(unl):
                half[i] = h + float(sigma[j])
        else:
            sigma = []
        M = _margin(centers, {i: h for i in centers}, K)
        rounds.append({"n_T": len(visible),
                       "cum_cost": round(sum(cost[nm[i]] for i in visible), 4),
                       "M_k": round(M, 6), "determined": M > 0})
        if M > 0 or not unl:
            break
        R0 = _rmax(centers, half, K)
        best = None
        for j, i in enumerate(unl):
            h2 = dict(half)
            h2[i] = h
            R1 = _rmax(centers, h2, K)
            c = cost[nm[i]]
            v = (R0 - R1) / c if c else 0.0
            if best is None or v > best[0]:
                best = (v, i)
        if best is None:
            break
        visible = sorted(visible + [best[1]])
        if len(visible) >= n:
            break
    det = [r for r in rounds if r["determined"]]
    return {"reached": bool(det),
            "cost": det[0]["cum_cost"] if det else None,
            "rounds": len(rounds)}


def main() -> int:
    pool = {}
    for r in _read(POOL):
        if r["task"] in ("A", "B") and r.get(VALCOL[r["task"]]):
            pool.setdefault(r["task"], {})[r["name"]] = float(r[VALCOL[r["task"]]])
    cost = _costs()

    results = {"schema": "wpb7_h703_policy/v1",
               "policy": "decision_value", "k": K, "h": H,
               "criteria": {"cost_ratio": 0.8, "success_not_lower": True},
               "arms": {}}

    # new policy
    for task in ("A", "B"):
        names = list(pool[task])
        X, yvec, nm, _ = R._pool(task, run_root=RR)
        y = dict(zip(nm, yvec))
        arm = {}
        for model in R.FORMAL_MODELS:
            rs = [policy_run(task, model, rep, cost, H[task])
                  for rep in range(REPEATS)]
            succ = [r["cost"] for r in rs if r["reached"]]
            arm[model] = {"n_success": len(succ),
                          "median_cost": round(statistics.median(succ), 4)
                          if succ else None}
        results["arms"]["policy|%s" % task] = arm

    # reference arms from the frozen replay
    for task in ("A", "B"):
        names = list(pool[task])
        for variant in ("knn_v1", "model_v2"):
            cand = _read(RR / variant / "AB_candidate_rounds.csv")
            groups = {}
            for r in cand:
                if r["task"] != task:
                    continue
                key = (r["baseline"], int(r["repeat"]), int(r["n_T"]))
                groups.setdefault(key, []).append(r)
            for model in R.FORMAL_MODELS:
                for baseline in ("random", "diversity", "uncertainty",
                                 "ranking_aware"):
                    succ = []
                    by_rep = {}
                    for (bm, rep, nt), rows in groups.items():
                        if bm != baseline:
                            continue
                        by_rep.setdefault(rep, {})[nt] = rows
                    for rep, rounds in by_rep.items():
                        for nt in sorted(rounds):
                            rows = rounds[nt]
                            if not any(r["executed_model"] == model
                                       for r in rows):
                                continue
                            vis = {r["candidate"] for r in rows
                                   if r["queried"] == "1"}
                            centers = {r["candidate"]: float(r["pred_ev"])
                                       for r in rows}
                            M = _margin(centers, {c: H[task] for c in centers}, K)
                            if M > 0:
                                succ.append(sum(cost.get(n, 0.0) for n in vis))
                                break
                    key = "%s|%s|%s" % (variant, baseline, model)
                    arm = results["arms"].setdefault("ref|%s" % task, {})
                    arm.setdefault(key, {})[task] = {
                        "n_success": len(succ),
                        "median_cost": round(statistics.median(succ), 4)
                        if succ else None}

    (OUT / "h703_policy.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    print("policy arms:")
    for k, v in results["arms"].items():
        if k.startswith("policy"):
            print(" ", k, v)
    return 0


if __name__ == "__main__":
    sys.exit(main())
