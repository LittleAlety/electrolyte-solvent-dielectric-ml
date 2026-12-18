#!/usr/bin/env python3
"""OR-P6 (pre-registered, zero new calculations): magnitude of the three-term
decomposition of the coordination shift, D_coord = D_elec + D_thermal + C_ens.

Pre-registration: docs/OPEN_RESEARCH_PREREG_ORP6_20261217.md
Data (frozen): outputs/physics_completion/open_research/wp_a1_20261217/
unified_physical_response.csv and
outputs/physics_completion/wpb7_20261216/coordination_decomposition.csv.

Sign convention (do not mix):
    D_ens (repo)      = D_coord_single - D_coord_ensemble
    C_ens (additive)  = D_coord_ensemble - D_coord_single = -D_ens
    D_coord_single    = D_electronic + D_thermal            (exact)
    D_coord_ensemble  = D_electronic + D_thermal + C_ens    (exact, main 12)

Criteria (frozen in the pre-registration, never rewritten here):
    a  closure < 1e-5 eV on all 12
    b  >= 9/12 molecules have |D_thermal| and |C_ens| each >= 10% of
       |D_coord_ensemble|
    c  electronic-only ordering != ensemble ordering: Spearman rho < 0.95 OR
       Top-6 membership differs
    OR-P6 = a AND b AND c
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "open_research" / "wp_a2_20261217"
UNIFIED = (REPO / "outputs" / "physics_completion" / "open_research"
           / "wp_a1_20261217" / "unified_physical_response.csv")
DECOMP = (REPO / "outputs" / "physics_completion" / "wpb7_20261216"
          / "coordination_decomposition.csv")

THRESHOLD_EV = 1e-5
FRACTION = 0.10
MIN_COUNT = 9
SPEARMAN_CUT = 0.95
TOP_K = 6


def _read(path: Path) -> list:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _rankdata(values: list) -> np.ndarray:
    """Average ranks, ascending (1 = smallest), tie-safe."""
    a = np.asarray(values, dtype=float)
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(len(a), dtype=float)
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and a[order[j + 1]] == a[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _spearman(x: list, y: list) -> float:
    rx, ry = _rankdata(x), _rankdata(y)
    if np.std(rx) == 0 or np.std(ry) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def _topk(names: list, values: list, k: int) -> list:
    order = sorted(range(len(values)), key=lambda i: (-values[i], names[i]))
    return [names[i] for i in order[:k]]


def main() -> int:
    uni = {r["molecule"]: r for r in _read(UNIFIED)}
    dec = {r["molecule"]: r for r in _read(DECOMP)}

    main = sorted(m for m, r in uni.items() if r.get("cohort") == "main")
    rows = []
    for m in main:
        u, d = uni[m], dec[m]
        d_ens_val = _f(u["D_coord_ev"])
        d_single = _f(u["D_coord_single_ev"])
        d_elec = _f(d["D_electronic_ev"])
        d_therm = _f(d["D_thermal_ev"])
        d_ens = _f(d["D_ens_ev"])
        c_ens = -d_ens
        closure = abs(d_ens_val - (d_elec + d_therm + c_ens))
        denom = abs(d_ens_val)
        rows.append({
            "molecule": m,
            "D_coord_ensemble_ev": d_ens_val,
            "D_coord_single_ev": d_single,
            "D_electronic_ev": d_elec,
            "D_thermal_ev": d_therm,
            "D_ens_single_minus_ensemble_ev": d_ens,
            "C_ens_ensemble_minus_single_ev": c_ens,
            "closure_ev": round(closure, 12),
            "share_D_electronic": d_elec / denom,
            "share_D_thermal": d_therm / denom,
            "share_C_ens": c_ens / denom,
        })

    shares = {k: [r[k] for r in rows]
              for k in ("share_D_electronic", "share_D_thermal", "share_C_ens")}

    def _stats(vals):
        a = np.asarray(vals, dtype=float)
        return {"mean": float(a.mean()), "median": float(np.median(a)),
                "min": float(a.min()), "max": float(a.max())}

    # --- criterion a: closure ---
    max_closure = max(r["closure_ev"] for r in rows)
    a_passed = max_closure < THRESHOLD_EV

    # --- criterion b: magnitude comparability (>= 10% each, both terms, >= 9/12) ---
    count_thermal = sum(1 for r in rows if abs(r["share_D_thermal"]) >= FRACTION)
    count_c_ens = sum(1 for r in rows if abs(r["share_C_ens"]) >= FRACTION)
    count_both = sum(1 for r in rows
                     if abs(r["share_D_thermal"]) >= FRACTION
                     and abs(r["share_C_ens"]) >= FRACTION)
    b_passed = count_both >= MIN_COUNT

    # --- criterion c: electronic-only ordering ---
    names = [r["molecule"] for r in rows]
    elec_vals = [r["D_electronic_ev"] for r in rows]
    full_vals = [r["D_coord_ensemble_ev"] for r in rows]
    rho = _spearman(elec_vals, full_vals)
    top_e = _topk(names, elec_vals, TOP_K)
    top_f = _topk(names, full_vals, TOP_K)
    top_same = set(top_e) == set(top_f)
    c_passed = bool((rho < SPEARMAN_CUT) or (not top_same))

    verdict = "PASS" if (a_passed and b_passed and c_passed) else "FAIL"
    reasons = []
    if not a_passed:
        reasons.append("closure >= 1e-5 eV")
    if not b_passed:
        reasons.append("only %d/12 have both |D_thermal| and |C_ens| >= 10%% "
                       "of |D_coord_ensemble| (need >= 9/12)" % count_both)
    if not c_passed:
        reasons.append("electronic-only ordering is equivalent (rho=%.3f, top-%d same)"
                       % (rho, TOP_K))

    out = {
        "schema": "open_research.orp6.decomposition_ratios/v1",
        "status": "PREREGISTERED_CONFIRMATORY",
        "prereg": "docs/OPEN_RESEARCH_PREREG_ORP6_20261217.md",
        "n_main": len(rows),
        "sign_convention": {
            "D_ens_repo": "D_coord_single - D_coord_ensemble",
            "C_ens_additive": "D_coord_ensemble - D_coord_single = -D_ens_repo",
            "D_coord_single": "D_electronic + D_thermal",
            "D_coord_ensemble": "D_electronic + D_thermal + C_ens",
        },
        "criteria": {
            "a_closure": {
                "requirement": "max |D_coord_ensemble - (D_elec + D_thermal + C_ens)| < 1e-5 eV",
                "max_abs_ev": max_closure, "passed": a_passed,
            },
            "b_magnitude": {
                "requirement": ">= 9/12 with |D_thermal| and |C_ens| each >= 10% of |D_coord_ensemble|",
                "fraction_threshold": FRACTION, "min_count": MIN_COUNT,
                "count_thermal_ge": count_thermal,
                "count_c_ens_ge": count_c_ens,
                "count_both_ge": count_both,
                "passed": b_passed,
            },
            "c_ordering": {
                "requirement": "Spearman rho < 0.95 OR Top-6 set differs",
                "spearman_rho": rho, "top_k": TOP_K,
                "top_k_electronic": top_e, "top_k_ensemble": top_f,
                "top_k_same": top_same, "passed": c_passed,
            },
        },
        "verdict": verdict,
        "verdict_reason": "; ".join(reasons) if reasons else "all criteria passed",
        "summary": {
            "share_D_electronic": _stats(shares["share_D_electronic"]),
            "share_D_thermal": _stats(shares["share_D_thermal"]),
            "share_C_ens": _stats(shares["share_C_ens"]),
            "abs_share_D_electronic": _stats(
                [abs(x) for x in shares["share_D_electronic"]]),
            "abs_share_D_thermal": _stats(
                [abs(x) for x in shares["share_D_thermal"]]),
            "abs_share_C_ens": _stats(
                [abs(x) for x in shares["share_C_ens"]]),
            "median_abs_D_ens_ev": float(np.median(
                [abs(r["D_ens_single_minus_ensemble_ev"]) for r in rows])),
            "median_abs_D_coord_ensemble_ev": float(np.median(
                [abs(r["D_coord_ensemble_ev"]) for r in rows])),
            "median_abs_D_ens_over_D_coord": float(np.median(
                [abs(r["D_ens_single_minus_ensemble_ev"])
                 / abs(r["D_coord_ensemble_ev"]) for r in rows])),
        },
        "extension_11_note": (
            "Extension 11 has no ensemble labels: D_ens=0 there is by construction, "
            "NOT a measured zero; excluded from the three-term magnitude verdict."
        ),
        "rows": rows,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "orp6_decomposition_ratios.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")
    with (OUT / "orp6_decomposition_ratios.csv").open(
            "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print("verdict=%s  a=%s b=%s(%d/12) c=%s(rho=%.3f, top6_same=%s)  median|C_ens|/|D|=%.3f"
          % (verdict, a_passed, b_passed, count_both, c_passed, rho, top_same,
             out["summary"]["share_C_ens"]["median"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
