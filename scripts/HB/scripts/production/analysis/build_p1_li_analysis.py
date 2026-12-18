#!/usr/bin/env python3
"""WPB5-P1 analysis: does the Li pair make S_Li / D_coord better identifiable?

Pre-registered in ``docs/WPB5_P1_PREREGISTRATION_20261215.md``.  The rule, the
threshold and the robustness sweep are copied from that document; nothing here is
chosen after seeing the numbers.

Two axes, each judged independently on the same structure P0 used for S_f:

    S_Li(mol)    = (G[LiM_2plus] - G[LiM_plus]) * EH_TO_EV
    D_coord(mol) = S_Li(mol) - S_f(mol)

Main-set values come from the frozen labels table (g_ensemble_eh); the new
molecules are single conformer, so the same measured single-vs-ensemble bias is
used as the sweep width, measured at run time on the main set for each axis.
"""
from __future__ import annotations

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
RESULTS = REPO / "work" / "_p1_results"
OUT = REPO / "outputs" / "physics_completion" / "wpb5_p1_li_20261215"
POOL = (REPO / "outputs" / "physics_completion" / "active_learning"
        / "wpb5_full12_20261211" / "target_pool" / "target_pool_AB.csv")
LABELS = (REPO / "outputs" / "physics_completion" / "ensembles"
          / "production_ensemble_labels.csv")
ENSEMBLE = (REPO / "outputs" / "physics_completion" / "ensembles"
            / "production_ensemble_structures.csv")

EH_TO_EV = 27.211386245988
H_HI_EV = 0.0422
MOLECULES = ["ES", "PS", "HMDSO"]
LI_STATES = ("LiM_plus", "LiM_2plus")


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
        "n_freq": len(freqs),
        "n_imaginary": len([v for v in freqs if v < -1.0]),
        "lowest_freq_cm1": ("%.2f" % min(v for v in freqs if v > 1.0)
                            if any(v > 1.0 for v in freqs) else ""),
    }


def main_set() -> dict:
    """S_f (frozen target pool), S_Li and D_coord (frozen labels)."""
    s_f = {r["name"]: float(r["label_S_f_ev"]) for r in _read(POOL)
           if r["task"] == "A" and r.get("label_S_f_ev")}
    lab = {(r["name"], r["state"]): float(r["g_ensemble_eh"])
           for r in _read(LABELS)}
    names = sorted(s_f)
    s_li = {m: (lab[(m, "LiM_2plus")] - lab[(m, "LiM_plus")]) * EH_TO_EV
            for m in names}
    d_coord = {m: s_li[m] - s_f[m] for m in names}
    return {"S_f": s_f, "S_Li": s_li, "D_coord": d_coord}


def single_vs_ensemble_delta() -> dict:
    """Per-axis |single-conformer - frozen ensemble| max over the main set."""
    accepted = {(r["name"], r["slot"]): r["log_path"] for r in _read(ENSEMBLE)
                if r["status"] == "ready" and r["member_role"] == "primary"}
    lab = {(r["name"], r["state"]): float(r["g_ensemble_eh"])
           for r in _read(LABELS)}
    out = {"S_f": 0.0, "S_Li": 0.0, "D_coord": 0.0, "rows": []}
    for name in sorted({k[0] for k in accepted}):
        g = {}
        for st in ("M", "M_plus", "LiM_plus", "LiM_2plus"):
            g[st] = float(parse_label(REPO / accepted[(name, st)])["g_single_eh"])
        sf_s = (g["M_plus"] - g["M"]) * EH_TO_EV
        sl_s = (g["LiM_2plus"] - g["LiM_plus"]) * EH_TO_EV
        sf_e = (lab[(name, "M_plus")] - lab[(name, "M")]) * EH_TO_EV
        sl_e = (lab[(name, "LiM_2plus")] - lab[(name, "LiM_plus")]) * EH_TO_EV
        out["rows"].append({"molecule": name,
                            "d_S_f": round(sf_s - sf_e, 8),
                            "d_S_Li": round(sl_s - sl_e, 8)})
        out["S_f"] = max(out["S_f"], abs(sf_s - sf_e))
        out["S_Li"] = max(out["S_Li"], abs(sl_s - sl_e))
    out["D_coord"] = out["S_f"] + out["S_Li"]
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


def decide_once(new: dict, main: dict) -> dict:
    per_new = []
    for name, x in sorted(new.items()):
        closest = min(main, key=lambda k: abs(x - main[k]))
        per_new.append({"molecule": name, "value_ev": round(x, 6),
                        "match": closest,
                        "minsep_vs_main_ev": round(abs(x - main[closest]), 6),
                        "above_h_hi": abs(x - main[closest]) >= H_HI_EV})
    before, after = pool_metrics(main), pool_metrics({**main, **new})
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


def decide(new: dict, main: dict, delta: float) -> dict:
    nominal = decide_once(new, main)
    lo = decide_once({k: v - delta for k, v in new.items()}, main)
    hi = decide_once({k: v + delta for k, v in new.items()}, main)
    verdicts = {nominal["verdict"], lo["verdict"], hi["verdict"]}
    return {
        "verdict": nominal["verdict"],
        "verdict_under_sweep": {"sweep_lo": lo["verdict"],
                                 "nominal": nominal["verdict"],
                                 "sweep_hi": hi["verdict"],
                                 "consistent": len(verdicts) == 1,
                                 "final": (nominal["verdict"]
                                           if len(verdicts) == 1 else "FRAGILE")},
        "nominal": nominal, "sweep_lo": lo, "sweep_hi": hi,
        "h_hi_ev": H_HI_EV, "delta_ev": delta,
    }


def main() -> int:
    if not RESULTS.is_dir():
        raise SystemExit("no fetched results at %s" % RESULTS)
    main_vals = main_set()
    delta = single_vs_ensemble_delta()

    records, ok = [], {}
    for name in MOLECULES:
        per_state = {}
        for state in LI_STATES:
            log = RESULTS / ("%s_%s" % (name, state)) / "job.log"
            per_state[state] = parse_label(log) if log.is_file() else None
        if any(per_state[s] is None for s in LI_STATES):
            records.append({"molecule": name, "status": "incomplete",
                            "why": "missing Li log"})
            continue
        bad = [s for s in LI_STATES if not per_state[s]["terminated"]
               or not per_state[s]["g_single_eh"]]
        if bad:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "no normal termination / Gibbs for %s" % bad})
            continue
        saddle = [s for s in LI_STATES if per_state[s]["n_imaginary"] > 0]
        if saddle:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "imaginary modes present for %s (saddle, not a "
                                   "minimum; the main set requires 0)" % saddle,
                            "n_imaginary": {s: per_state[s]["n_imaginary"]
                                            for s in LI_STATES}})
            continue
        s_li = (float(per_state["LiM_2plus"]["g_single_eh"])
                - float(per_state["LiM_plus"]["g_single_eh"])) * EH_TO_EV
        rec = {"molecule": name, "status": "ok", "S_Li_ev": round(s_li, 6),
               "g_single_LiM_plus_eh": per_state["LiM_plus"]["g_single_eh"],
               "g_single_LiM_2plus_eh": per_state["LiM_2plus"]["g_single_eh"],
               "qrrho": per_state["LiM_plus"]["qrrho"],
               "cutoff_cm1": per_state["LiM_plus"]["cutoff_cm1"],
               "n_imaginary": max(per_state[s]["n_imaginary"] for s in LI_STATES),
               "lowest_freq_cm1": min([v for v in (per_state[s]["lowest_freq_cm1"]
                                                   for s in LI_STATES) if v],
                                      key=float, default="")}
        records.append(rec)
        ok[name] = rec

    # S_f for the new molecules comes from the P0 result, not recomputed here
    p0 = (REPO / "outputs" / "physics_completion" / "wpb5_p0_extension_20261214"
          / "S_f_extension.json")
    s_f_new = {}
    if p0.is_file():
        for r in json.loads(p0.read_text(encoding="utf-8")).get("new_labels", []):
            if r.get("status") == "ok":
                s_f_new[r["molecule"]] = r["S_f_ev"]

    result = {
        "schema": "wpb5_p1_li/v1",
        "preregistration": "docs/WPB5_P1_PREREGISTRATION_20261215.md",
        "main_set": {k: {m: round(v, 6) for m, v in sorted(d.items())}
                     for k, d in main_vals.items()},
        "single_vs_ensemble": delta,
        "new_labels": records,
        "axes": {},
    }
    for axis in ("S_Li", "D_coord"):
        new_vals = {}
        for r in records:
            if r["status"] != "ok":
                continue
            if axis == "S_Li":
                new_vals[r["molecule"]] = r["S_Li_ev"]
            else:
                s_f = s_f_new.get(r["molecule"])
                if s_f is not None:
                    new_vals[r["molecule"]] = r["S_Li_ev"] - s_f
        d = decide(new_vals, main_vals[axis], delta[axis])
        d["new_values_ev"] = {k: round(v, 6) for k, v in new_vals.items()}
        if len(new_vals) < len(MOLECULES):
            d["verdict_scope"] = ("PARTIAL: %d of %d new molecules; missing %s"
                                  % (len(new_vals), len(MOLECULES),
                                     [x["molecule"] for x in records
                                      if x["status"] != "ok"]))
        else:
            d["verdict_scope"] = "FULL: all three new molecules"
        result["axes"][axis] = d

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "S_Li_extension.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    files = [p for p in sorted(OUT.iterdir()) if p.is_file()
             and p.name != "SHA256SUMS.txt"]
    (OUT / "SHA256SUMS.txt").write_text(
        "".join("%s *%s\n" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.name)
                for p in files), encoding="utf-8", newline="\n")

    for r in records:
        print("  %-6s %-10s S_Li=%s" % (r["molecule"], r["status"],
                                        r.get("S_Li_ev", "None")))
    for axis, d in result["axes"].items():
        print("axis %-8s verdict=%s final=%s scope=%s"
              % (axis, d["verdict"], d["verdict_under_sweep"]["final"],
                 d["verdict_scope"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
