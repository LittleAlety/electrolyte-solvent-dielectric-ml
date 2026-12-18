#!/usr/bin/env python3
"""WPB7 T4: reduced validation of the interval decision model on the frozen replay.

For each (variant, task, baseline, repeat) at its final round we take the
VISIBLE labels (queried candidates) from the replay, attach the measured
independent half-widths h (S_f: 0.0456, S_Li: 0.0618 eV), and compute
  * M_k  -- the Top-k decision safety margin (k = 4)
  * R_max -- the worst-case selection regret inside the interval box
and compare them with the replay's own endpoint:
  * O_3 (predicted top-k overlap with the true top-k)
  * endpoint_status (O_3 >= 2/3 and R_3 <= 0.10 eV).

This is a REDUCED validation: it asks whether the decision model's "safe" verdict
coincides with the replay's own endpoint verdict, not yet whether V(q) picks the
right next query (H702 / H703 are pre-registered for that).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
RR = (REPO / "outputs" / "physics_completion" / "active_learning"
      / "wpb5_full12_20261211")
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
POOL = RR / "target_pool" / "target_pool_AB.csv"
H = {"A": 0.0456, "B": 0.1074}
K = 4
VAL_COL = {"A": "label_S_f_ev", "B": "label_D_coord_ev"}


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def margin_and_regret(vals: dict, h: float, k: int) -> tuple:
    names = sorted(vals, key=lambda n: -(vals[n]))
    if len(names) < k:
        return None
    T = set(names[:k])
    ins = min(vals[n] - h for n in T)
    outs = vals[names[k]] if k < len(names) else None
    if outs is None:
        return None
    M = ins - (outs + h)
    U = {n: vals[n] + h for n in names}
    L = {n: vals[n] - h for n in names}
    nonT = [n for n in names if n not in T]

    def regret(x):
        order = sorted(names, key=lambda n: (-x[n], n))
        topset = set(order[:k])
        return sum(x[n] for n in topset) - sum(x[n] for n in T)

    best = 0.0
    for m in range(0, k + 1):
        A = sorted(nonT, key=lambda n: -U[n])[:m]
        B = sorted(T, key=lambda n: L[n])[:m]
        S = (T - set(B)) | set(A)
        best = max(best, regret({n: (U[n] if n in S else L[n]) for n in names}))
        best = max(best, regret({n: (U[n] if n in T else L[n]) for n in names}))
    return round(M, 6), round(best, 6)


def main() -> int:
    pool = {}
    for r in _read(POOL):
        if r["task"] in ("A", "B") and r.get(VAL_COL[r["task"]]):
            pool.setdefault(r["task"], {})[r["name"]] = float(r[VAL_COL[r["task"]]])

    rows = []
    for variant in ("knn_v1", "model_v2"):
        cand = _read(RR / variant / "AB_candidate_rounds.csv")
        summ = {(r["task"], r["baseline"], int(r["repeat"]), int(r["n_T"])):
                r for r in _read(RR / variant / "AB_round_summary.csv")}
        groups = {}
        for r in cand:
            key = (r["task"], r["baseline"], int(r["repeat"]))
            groups.setdefault(key, {}).setdefault(int(r["n_T"]), []).append(r)
        for (task, baseline, repeat), rounds in groups.items():
            nT = max(rounds)
            vis = {r["candidate"] for r in rounds[nT] if r["queried"] == "1"}
            vals = {n: pool[task][n] for n in vis if n in pool.get(task, {})}
            mr = margin_and_regret(vals, H[task], K)
            if mr is None:
                continue
            s = summ.get((task, baseline, repeat, nT))
            rows.append({
                "variant": variant, "task": task, "baseline": baseline,
                "repeat": repeat, "n_T": nT, "M_k": mr[0], "R_max": mr[1],
                "O_3": float(s["O_3"]) if s else None,
                "endpoint_status": s["endpoint_status"] if s else None,
                "determined": mr[0] > 0,
            })
    doc = {
        "schema": "wpb7_replay_validation/v1",
        "reduced": True,
        "note": ("endpoint check only: does the interval model's determined flag "
                 "agree with the replay endpoint?  V(q) ranking (H702/H703) is "
                 "not validated here."),
        "n_rows": len(rows),
        "by_variant": {},
    }
    for v in ("knn_v1", "model_v2"):
        rs = [r for r in rows if r["variant"] == v]
        det = [r for r in rs if r["determined"]]
        passed = [r for r in rs if r["endpoint_status"] == "pass"]
        doc["by_variant"][v] = {
            "n": len(rs), "n_determined": len(det), "n_pass": len(passed),
            "determined_and_pass": sum(1 for r in det
                                       if r["endpoint_status"] == "pass"),
            "M_k_median": round(sorted(r["M_k"] for r in rs)[len(rs) // 2], 4),
            "R_max_median": round(sorted(r["R_max"] for r in rs)[len(rs) // 2], 4),
        }
    (OUT / "replay_validation.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    print(json.dumps(doc["by_variant"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
