#!/usr/bin/env python3
"""WPB5-P2/P3 analysis: same-family four-state extensions.

Pre-registered in ``docs/WPB5_P2_P3_PREREGISTRATION_20261215.md``.  Usage:

    build_p2_p3_extension_analysis.py --batch P2 --molecules FEC VC EA TEGDME
    build_p2_p3_extension_analysis.py --batch P3 --molecules SN MA THTO DEE

For each batch it computes S_f, S_Li and D_coord for the new molecules, forms the
reference pool (main 12 + ES/PS/HMDSO + any earlier batch) and applies the same
per-axis rule with the same run-time-measured sweep width that P0/P1 used.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

import run_wp2_production as prod  # noqa: E402

REPO = _paths.REPO_ROOT
POOL = (REPO / "outputs" / "physics_completion" / "active_learning"
        / "wpb5_full12_20261211" / "target_pool" / "target_pool_AB.csv")
LABELS = (REPO / "outputs" / "physics_completion" / "ensembles"
          / "production_ensemble_labels.csv")
ENSEMBLE = (REPO / "outputs" / "physics_completion" / "ensembles"
            / "production_ensemble_structures.csv")
P0_JSON = (REPO / "outputs" / "physics_completion" / "wpb5_p0_extension_20261214"
           / "S_f_extension.json")
P1_JSON = (REPO / "outputs" / "physics_completion" / "wpb5_p1_li_20261215"
           / "S_Li_extension.json")
P2_JSON = (REPO / "outputs" / "physics_completion" / "wpb5_p2_extension_20261215"
           / "extension.json")

EH_TO_EV = 27.211386245988
H_HI_EV = 0.0422
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")
AXES = ("S_f", "S_Li", "D_coord")


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def parse_label(log: Path) -> dict:
    text = log.read_text(encoding="utf-8", errors="replace")
    freqs = prod.freq_block(text)

    def group(pattern):
        found = pattern.search(text)
        return found.group(1) if found else ""

    return {
        "terminated": "ORCA TERMINATED NORMALLY" in text,
        "g_single_eh": group(prod.RE_GIBBS),
        "qrrho": group(prod.RE_QRRHO),
        "cutoff_cm1": group(prod.RE_CUT),
        "n_imaginary": len([v for v in freqs if v < -1.0]),
        "lowest_freq_cm1": ("%.2f" % min(v for v in freqs if v > 1.0)
                            if any(v > 1.0 for v in freqs) else ""),
    }


def main_set() -> dict:
    s_f = {r["name"]: float(r["label_S_f_ev"]) for r in _read(POOL)
           if r["task"] == "A" and r.get("label_S_f_ev")}
    lab = {(r["name"], r["state"]): float(r["g_ensemble_eh"])
           for r in _read(LABELS)}
    names = sorted(s_f)
    s_li = {m: (lab[(m, "LiM_2plus")] - lab[(m, "LiM_plus")]) * EH_TO_EV
            for m in names}
    return {"S_f": s_f, "S_Li": s_li,
            "D_coord": {m: s_li[m] - s_f[m] for m in names}}


def delta_measured() -> dict:
    accepted = {(r["name"], r["slot"]): r["log_path"] for r in _read(ENSEMBLE)
                if r["status"] == "ready" and r["member_role"] == "primary"}
    lab = {(r["name"], r["state"]): float(r["g_ensemble_eh"])
           for r in _read(LABELS)}
    sf = sl = 0.0
    for name in sorted({k[0] for k in accepted}):
        g = {st: float(parse_label(REPO / accepted[(name, st)])["g_single_eh"])
             for st in STATES}
        sf = max(sf, abs((g["M_plus"] - g["M"]) * EH_TO_EV
                         - (lab[(name, "M_plus")] - lab[(name, "M")]) * EH_TO_EV))
        sl = max(sl, abs((g["LiM_2plus"] - g["LiM_plus"]) * EH_TO_EV
                         - (lab[(name, "LiM_2plus")] - lab[(name, "LiM_plus")]) * EH_TO_EV))
    return {"S_f": sf, "S_Li": sl, "D_coord": sf + sl}


def earlier_extension() -> dict:
    """ES/PS/HMDSO values from the published P0/P1 results."""
    out = {a: {} for a in AXES}
    if P0_JSON.is_file():
        d = json.loads(P0_JSON.read_text(encoding="utf-8"))
        for r in d.get("new_labels", []):
            if r.get("status") == "ok":
                out["S_f"][r["molecule"]] = r["S_f_ev"]
    if P1_JSON.is_file():
        d = json.loads(P1_JSON.read_text(encoding="utf-8"))
        for r in d.get("new_labels", []):
            if r.get("status") == "ok":
                out["S_Li"][r["molecule"]] = r["S_Li_ev"]
    for m in list(out["S_f"]):
        if m in out["S_Li"]:
            out["D_coord"][m] = out["S_Li"][m] - out["S_f"][m]
    return out


def pool_metrics(values: dict) -> dict:
    names = sorted(values)
    diffs = [abs(values[a] - values[b]) for a, b in itertools.combinations(names, 2)]
    sub = [d for d in diffs if d < H_HI_EV]
    return {"n_molecules": len(names), "n_pairs": len(diffs),
            "median_pairwise_abs_diff_ev": round(statistics.median(diffs), 6),
            "min_pairwise_abs_diff_ev": round(min(diffs), 6),
            "n_pairs_below_h_hi": len(sub),
            "frac_pairs_below_h_hi": round(len(sub) / len(diffs), 6)}


def decide_once(new: dict, ref: dict) -> dict:
    per_new = []
    for name, x in sorted(new.items()):
        closest = min(ref, key=lambda k: abs(x - ref[k]))
        per_new.append({"molecule": name, "value_ev": round(x, 6), "match": closest,
                        "minsep_vs_ref_ev": round(abs(x - ref[closest]), 6),
                        "above_h_hi": abs(x - ref[closest]) >= H_HI_EV})
    before, after = pool_metrics(ref), pool_metrics({**ref, **new})
    all_above = all(p["above_h_hi"] for p in per_new)
    any_below = any(not p["above_h_hi"] for p in per_new)
    frac_ok = after["frac_pairs_below_h_hi"] <= before["frac_pairs_below_h_hi"]
    frac_worse = after["frac_pairs_below_h_hi"] > before["frac_pairs_below_h_hi"]
    if all_above and frac_ok:
        verdict = "SUPPORTS_EXPANSION"
    elif any_below and frac_worse:
        verdict = "DOES_NOT_SUPPORT"
    else:
        verdict = "MIXED"
    return {"verdict": verdict, "per_new_molecule": per_new,
            "before": before, "after": after}


def decide(new: dict, ref: dict, delta: float) -> dict:
    nominal = decide_once(new, ref)
    lo = decide_once({k: v - delta for k, v in new.items()}, ref)
    hi = decide_once({k: v + delta for k, v in new.items()}, ref)
    verdicts = {nominal["verdict"], lo["verdict"], hi["verdict"]}
    return {"verdict": nominal["verdict"],
            "verdict_under_sweep": {"sweep_lo": lo["verdict"], "nominal": nominal["verdict"],
                                     "sweep_hi": hi["verdict"],
                                     "consistent": len(verdicts) == 1,
                                     "final": nominal["verdict"] if len(verdicts) == 1
                                     else "FRAGILE"},
            "nominal": nominal, "sweep_lo": lo, "sweep_hi": hi,
            "h_hi_ev": H_HI_EV, "delta_ev": delta}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", required=True, choices=["P2", "P3"])
    ap.add_argument("--molecules", nargs="+", required=True)
    args = ap.parse_args()

    results = REPO / "work" / ("_%s_results" % args.batch.lower())
    if not results.is_dir():
        raise SystemExit("no fetched results at %s" % results)
    base = main_set()
    delta = delta_measured()
    ext = earlier_extension()
    if args.batch == "P3" and P2_JSON.is_file():
        d = json.loads(P2_JSON.read_text(encoding="utf-8"))
        for r in d.get("new_labels", []):
            if r.get("status") == "ok":
                for a in ("S_f", "S_Li", "D_coord"):
                    ext[a][r["molecule"]] = r[a]

    records, ok = [], {}
    for name in args.molecules:
        per_state = {}
        for state in STATES:
            log = results / ("%s_%s" % (name, state)) / "job.log"
            per_state[state] = parse_label(log) if log.is_file() else None
        if any(per_state[s] is None for s in STATES):
            records.append({"molecule": name, "status": "incomplete",
                            "why": "missing log for some state"})
            continue
        bad = [s for s in STATES if not per_state[s]["terminated"]
               or not per_state[s]["g_single_eh"]]
        if bad:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "no normal termination / Gibbs: %s" % bad})
            continue
        saddle = [s for s in STATES if per_state[s]["n_imaginary"] > 0]
        if saddle:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "imaginary modes present for %s" % saddle,
                            "n_imaginary": {s: per_state[s]["n_imaginary"]
                                            for s in STATES}})
            continue
        g = {s: float(per_state[s]["g_single_eh"]) for s in STATES}
        s_f = (g["M_plus"] - g["M"]) * EH_TO_EV
        s_li = (g["LiM_2plus"] - g["LiM_plus"]) * EH_TO_EV
        rec = {"molecule": name, "status": "ok", "S_f": round(s_f, 6),
               "S_Li": round(s_li, 6), "D_coord": round(s_li - s_f, 6),
               "g_single_eh": g, "qrrho": per_state["M"]["qrrho"],
               "cutoff_cm1": per_state["M"]["cutoff_cm1"],
               "n_imaginary": max(per_state[s]["n_imaginary"] for s in STATES),
               "lowest_freq_cm1": min([v for v in (per_state[s]["lowest_freq_cm1"]
                                                   for s in STATES) if v],
                                      key=float, default="")}
        records.append(rec)
        ok[name] = rec

    doc = {"schema": "wpb5_%s_extension/v1" % args.batch.lower(),
           "batch": args.batch,
           "preregistration": "docs/WPB5_P2_P3_PREREGISTRATION_20261215.md",
           "molecules": args.molecules,
           "delta_measured": {a: round(delta[a], 6) for a in AXES},
           "new_labels": records, "axes": {}}
    for a in AXES:
        ref = dict(base[a])
        ref.update(ext[a])
        new = {r["molecule"]: r[a] for r in records if r["status"] == "ok"}
        d = decide(new, ref, delta[a])
        d["reference_pool_size"] = len(ref)
        d["new_values_ev"] = {k: round(v, 6) for k, v in new.items()}
        doc["axes"][a] = d

    out = (REPO / "outputs" / "physics_completion"
           / ("wpb5_%s_extension_20261215" % args.batch.lower()))
    out.mkdir(parents=True, exist_ok=True)
    (out / "extension.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    files = [p for p in sorted(out.iterdir()) if p.is_file()
             and p.name != "SHA256SUMS.txt"]
    (out / "SHA256SUMS.txt").write_text(
        "".join("%s *%s\n" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.name)
                for p in files), encoding="utf-8", newline="\n")
    for r in records:
        print("  %-7s %-10s S_f=%s S_Li=%s D=%s"
              % (r["molecule"], r["status"], r.get("S_f"), r.get("S_Li"),
                 r.get("D_coord")))
    for a in AXES:
        d = doc["axes"][a]
        print("axis %-8s verdict=%s final=%s" % (a, d["verdict"],
                                                 d["verdict_under_sweep"]["final"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
