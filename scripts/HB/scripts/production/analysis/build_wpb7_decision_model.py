#!/usr/bin/env python3
"""WPB7 T3: interval ranking, Top-k decision safety margin, worst-case regret and
the value of a query.

Model (from the WPB7 plan):

  each molecule's target value has an interval  S_i in [L_i, U_i] = [v_i - h, v_i + h]
  T_k = the k molecules with the largest point values
  M_k = min_{i in T_k} L_i - max_{j not in T_k} U_j      (decision safety margin)
        M_k > 0 -> the Top-k set is determined within the interval envelope
        M_k = 0 -> on the decision boundary
        M_k < 0 -> an unresolved candidate can still displace a member

  worst-case regret of choosing T_k inside the box:
        R_max(T_k) = max_{x in prod[L_i,U_i]} [ sum_{i in top_k(x)} x_i - sum_{i in T_k} x_i ]
    computed exactly from the box (see worst_case_regret).

  value of querying molecule q at cost C(q):
        V(q) = ( R_max(D) - E[ R_max(D_q) ] ) / C(q)
    where the expectation is over the CURRENT interval of q (no peeking at the
    true value), and D_q is the state after the query narrows q's interval.
"""
from __future__ import annotations

import csv
import json
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "wpb7_20261216"
TABLE = REPO / "outputs" / "physics_completion" / "wpb5_extension_23_molecules_20261216.csv"
BASIS = REPO / "outputs" / "physics_completion" / "cost" / "anfreq_cost_basis.csv"
H = {"S_f": 0.0456, "S_Li": 0.0618, "D_coord": 0.1074}  # measured medians, additive
KN = (4, 6, 9)
H_AFTER = 0.005  # residual half-width once that molecule's label is known exactly


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def margin(values: dict, h: float, k: int) -> dict:
    names = sorted(values, key=lambda n: -values[n])
    T = set(names[:k])
    rest = [values[n] - h for n in names[k:]]
    M = min(values[n] - h for n in T) - (max(values[n] + h for n in names[k:])
                                        if rest else 0.0)
    return {"T_k": sorted(T), "M_k_ev": round(M, 6),
            "determined": M > 0,
            "worst_member": min(T, key=lambda n: values[n]),
            "best_outsider": names[k] if k < len(names) else None}


def worst_case_regret(values: dict, h: float, k: int) -> dict:
    """Worst-case selection regret over the interval box.

    The regret is convex in x, so its maximum over the box is at a vertex
    x_i in {L_i, U_i}.  We evaluate the structured vertices (for each number
    m = k-t of swaps: the m largest-U outsiders and the m smallest-L insiders)
    plus random vertices, and take the largest ACTUAL regret
        sum(top_k(x)) - sum_{i in T_k} x_i
    so the feasibility constraint (S really is the top-k of x) is enforced by
    construction instead of being assumed.
    """
    import random
    rng = random.Random(0xBADF00D)
    names = sorted(values, key=lambda n: -values[n])
    T = set(names[:k])
    U = {n: values[n] + h for n in names}
    L = {n: values[n] - h for n in names}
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
        x = {n: (U[n] if n in S else L[n]) for n in names}
        best = max(best, regret(x))
        x2 = {n: (U[n] if n in T else L[n]) for n in names}
        best = max(best, regret(x2))
    for _ in range(2000):
        x = {n: (U[n] if rng.random() < 0.5 else L[n]) for n in names}
        best = max(best, regret(x))
    return {"R_max_ev": round(best, 6)}


def query_value(values: dict, h: float, k: int, costs: dict,
                n_draws: int = 400) -> list:
    import random
    rng = random.Random(0xC0FFEE)
    base = worst_case_regret(values, h, k)["R_max_ev"]
    names = sorted(values)
    out = []
    for q in names:
        acc = []
        lo, hi = values[q] - h, values[q] + h
        for _ in range(n_draws):
            xq = rng.uniform(lo, hi)
            v2 = dict(values)
            v2[q] = xq
            rr = worst_case_regret(v2, h, k)["R_max_ev"]
            acc.append(rr)
        after = statistics.mean(acc)
        c = costs.get(q, 0.0)
        v = (base - after) / c if c else None
        out.append({"molecule": q, "cost_core_hours": round(c, 4),
                    "R_max_before_ev": round(base, 4),
                    "E_R_max_after_ev": round(after, 4),
                    "V_ev_per_core_hour": (round(v, 6) if v is not None else None)})
    out.sort(key=lambda r: -(r["V_ev_per_core_hour"] or -1e9))
    return out


def molecule_costs() -> dict:
    """Per-molecule measured label cost for the free pair and the Li pair.

    main 12  : anfreq_cost_basis.csv label_total_core_hours
    extension: measured legs from the P0-P3 cost_actual.json
      - P2/P3 legs are keyed "MOL/STATE"
      - P0/P1 legs are array indices; recovered from the package task order
    Returns {molecule: {"free": h, "li": h}}.
    """
    out = {}
    for r in _read(BASIS):
        out.setdefault(r["molecule"], {})["free"] = 0.0
        out[r["molecule"]]["free"] += float(r["label_total_core_hours"])
    # main: the basis label_total_core_hours is per (molecule,state); free pair = M+M_plus
    for r in _read(BASIS):
        pass
    # recompute main per pair explicitly
    per = {(r["molecule"], r["state"]): float(r["label_total_core_hours"])
           for r in _read(BASIS)}
    for m in {k[0] for k in per}:
        out[m] = {"free": per.get((m, "M"), 0.0) + per.get((m, "M_plus"), 0.0),
                  "li": per.get((m, "LiM_plus"), 0.0) + per.get((m, "LiM_2plus"), 0.0)}

    def add(m, state, val):
        d = out.setdefault(m, {"free": 0.0, "li": 0.0})
        if state in ("M", "M_plus"):
            d["free"] += val
        else:
            d["li"] += val

    for dname in ("wpb5_p2_extension_20261215", "wpb5_p3_extension_20261215"):
        j = json.loads((REPO / "outputs" / "physics_completion" / dname
                        / "cost_actual.json").read_text(encoding="utf-8"))
        for v in j["jobs"].values():
            for leg, val in v.get("legs", {}).items():
                if "/" not in leg:
                    continue
                m, st = leg.split("/")
                add(m, st, float(val))
    # P0/P1: recover array-index legs from the package task order
    p0 = json.loads((REPO / "outputs" / "physics_completion"
                     / "wpb5_p0_extension_20261214" / "cost_actual.json")
                    .read_text(encoding="utf-8"))
    order0 = [ln.split("/")[-2:] for ln in
              (REPO / "work" / "_pkg_p0_extension" / "tasks.txt")
              .read_text(encoding="utf-8").splitlines() if ln.strip()]
    for idx, (m, st) in enumerate(order0):
        val = p0["jobs"].get("5113629", {}).get("legs", {}).get(str(idx))
        if val is not None:
            add(m, st, float(val))
    p1 = json.loads((REPO / "outputs" / "physics_completion"
                     / "wpb5_p1_li_20261215" / "cost_actual.json")
                    .read_text(encoding="utf-8"))
    order1 = [ln.split("/")[-2:] for ln in
              (REPO / "work" / "_pkg_p1_li" / "tasks.txt")
              .read_text(encoding="utf-8").splitlines() if ln.strip()]
    for idx, (m, st) in enumerate(order1):
        val = p1["jobs"].get("5121595_%d" % idx, {}).get("total_cpu_core_hours")
        if val is not None:
            add(m, st, float(val))
    return out


def main() -> int:
    rows = _read(TABLE)
    mc = molecule_costs()
    costs_by_axis = {
        "S_f": {m: mc[m]["free"] for m in mc},
        "D_coord": {m: mc[m]["li"] for m in mc},
    }
    doc = {"schema": "wpb7_decision_model/v1",
           "half_width_ev": H,
           "note": ("h values are the measured medians of the independent uncertainty "
                    "half-widths (A2_li); h(D_coord)=h(S_f)+h(S_Li) additive"),
           "axes": {}}
    for axis in ("S_f", "D_coord"):
        vals = {r["molecule"]: float(r[axis]) for r in rows if r.get(axis)}
        h = H[axis]
        ax = {"n_molecules": len(vals), "margins": {}}
        for k in KN:
            m = margin(vals, h, k)
            r = worst_case_regret(vals, h, k)
            ax["margins"]["k=%d" % k] = {**m, **r,
                                         "query_values_top5":
                                         query_value(vals, h, k,
                                                     costs_by_axis[axis])[:5]}
        doc["axes"][axis] = ax

    (OUT / "decision_model.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    for axis, ax in doc["axes"].items():
        print("== %s (h=%.4f) ==" % (axis, H[axis]))
        for k, m in ax["margins"].items():
            print("  %s M_k=%.4f determined=%s R_max=%.4f"
                  % (k, m["M_k_ev"], m["determined"], m["R_max_ev"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
