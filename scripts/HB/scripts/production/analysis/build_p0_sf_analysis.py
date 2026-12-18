#!/usr/bin/env python3
"""WPB5-P0: does adding the three new families improve ``S_f`` identifiability?

Runs only AFTER the package the pre-registration fixes:
``docs/WPB5_P0_PREREGISTRATION_20261214.md``.  The decision rule, the threshold
and the robustness sweep are copied from that document, not chosen here.

Why the self-check is layered
-----------------------------
The frozen ``label_S_f_ev`` is built from ``g_ensemble_eh`` (Boltzmann ensemble
over the accepted members), not from a single conformer's Gibbs energy, and the
labels table carries a kcal->Eh round-trip of about 2.5e-4 eV.  So a naive
"recompute the twelve values from their logs and demand exact equality" check
would fail for a reason that is not an error.  The check is therefore split into
three tiers that each isolate one effect:

  A  the frozen definition itself  -- ensemble values must reproduce the frozen
     ``label_S_f_ev`` to 1e-6 eV (proves the definition is understood);
  B  the log->Gibbs pipeline      -- for molecules whose two states each have a
     single accepted member, the log-derived value must match to 1e-3 eV, which
     is the round-trip artefact bound;
  C  the ensemble effect          -- for multi-member molecules the log-vs-frozen
     gap must be explained by the recorded per-state ensemble lowering.

Then the P0 verdict is computed a second and third time with the new ``S_f``
shifted by the largest ensemble lowering observed in the main set (0.01765 eV),
because the new labels are single-conformer while the main set is not.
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
RESULTS = REPO / "work" / "_p0_results"
OUT = REPO / "outputs" / "physics_completion" / "wpb5_p0_extension_20261214"
POOL = (REPO / "outputs" / "physics_completion" / "active_learning"
        / "wpb5_full12_20261211" / "target_pool" / "target_pool_AB.csv")
ENSEMBLE = (REPO / "outputs" / "physics_completion" / "ensembles"
            / "production_ensemble_structures.csv")
LABELS = (REPO / "outputs" / "physics_completion" / "ensembles"
          / "production_ensemble_labels.csv")

EH_TO_EV = 27.211386245988
#: Upper end of the D7.3 H2 h_method range.  Not a new threshold.
H_HI_EV = 0.0422
#: The ensemble sweep width is MEASURED at run time (self_check), not fixed here.
TIER_A_TOL = 1e-6
TIER_B_TOL = 1e-3

MOLECULES = ["ES", "PS", "HMDSO"]
STATES = ("M", "M_plus")


def _read(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def parse_label(log: Path) -> dict:
    """Gibbs + QC from one AnFreq log, via the frozen production regexes."""
    text = log.read_text(encoding="utf-8", errors="replace")
    freqs = prod.freq_block(text)

    def group(pattern):
        found = pattern.search(text)
        return found.group(1) if found else ""

    return {
        "terminated": "ORCA TERMINATED NORMALLY" in text,
        "electronic_eh": group(prod.RE_ELEC),
        "e_to_g_thermal_eh": group(prod.RE_GMINUSE),
        "g_single_eh": group(prod.RE_GIBBS),
        "qrrho": group(prod.RE_QRRHO),
        "cutoff_cm1": group(prod.RE_CUT),
        "n_freq": len(freqs),
        "n_imaginary": len([v for v in freqs if v < -1.0]),
        "lowest_freq_cm1": ("%.2f" % min(v for v in freqs if v > 1.0)
                            if any(v > 1.0 for v in freqs) else ""),
    }


def accepted_rows() -> dict:
    return {(r["name"], r["slot"]): r for r in _read(ENSEMBLE)
            if r["status"] == "ready" and r["member_role"] == "primary"}


def main_set_sf() -> dict:
    return {r["name"]: float(r["label_S_f_ev"]) for r in _read(POOL)
            if r["task"] == "A" and r.get("label_S_f_ev")}


def self_check(main: dict, accepted: dict, labels: dict) -> dict:
    """Two hard tiers plus one measured bound (see module docstring).

    An earlier version tried to explain each multi-member gap exactly from the
    recorded per-state lowering.  That assumes the accepted *primary* row is the
    ensemble's minimum member, which DEC/EMC/TMP disprove, so per-molecule exact
    attribution is not available without the aggregator's member set.  Instead the
    observed gap becomes an empirical bound on the ensemble effect, which is what
    the verdict's robustness sweep actually needs.
    """
    tier_a, tier_b, multi = [], [], []
    for name in sorted(main):
        ens_m = float(labels[(name, "M")]["g_ensemble_eh"])
        ens_mp = float(labels[(name, "M_plus")]["g_ensemble_eh"])
        sf_ens = (ens_mp - ens_m) * EH_TO_EV
        tier_a.append({"molecule": name, "abs_diff_ev": abs(sf_ens - main[name])})

        log_m = parse_label(REPO / accepted[(name, "M")]["log_path"])
        log_mp = parse_label(REPO / accepted[(name, "M_plus")]["log_path"])
        sf_log = (float(log_mp["g_single_eh"]) - float(log_m["g_single_eh"])) * EH_TO_EV
        n_m = int(labels[(name, "M")]["n_members"])
        n_mp = int(labels[(name, "M_plus")]["n_members"])
        gap = sf_log - main[name]
        rec = {"molecule": name, "n_members_M": n_m, "n_members_M_plus": n_mp,
               "log_single_s_f_ev": round(sf_log, 8),
               "frozen_ensemble_s_f_ev": round(main[name], 8),
               "gap_ev": round(gap, 8)}
        if n_m == 1 and n_mp == 1:
            tier_b.append(rec)
        else:
            multi.append(rec)

    a_worst = max(r["abs_diff_ev"] for r in tier_a)
    b_worst = max((abs(r["gap_ev"]) for r in tier_b), default=0.0)
    ensemble_bound = max((abs(r["gap_ev"]) for r in multi), default=0.0)
    b_ok = b_worst <= TIER_B_TOL
    a_ok = a_worst <= TIER_A_TOL
    return {
        "tier_A_frozen_definition_from_ensemble": {
            "n": len(tier_a), "max_abs_diff_ev": a_worst, "passed": a_ok,
            "rows": tier_a},
        "tier_B_log_pipeline_single_member": {
            "n": len(tier_b), "max_abs_gap_ev": b_worst, "passed": b_ok,
            "tolerance_ev": TIER_B_TOL, "rows": tier_b},
        "ensemble_effect_on_s_f": {
            "n_multi_member_molecules": len(multi),
            "max_abs_gap_ev": ensemble_bound,
            "rows": multi,
            "meaning": ("the largest difference between a single-conformer S_f and "
                        "the frozen ensemble S_f, measured on the main set itself.  "
                        "This is the bias the new single-conformer labels could carry, "
                        "so it is used as the width of the robustness sweep")},
        "passed": a_ok and b_ok,
        "meaning": ("A: the frozen S_f is the ensemble definition (to 1e-6 eV).  "
                    "B: the log->Gibbs pipeline reproduces it for single-member "
                    "molecules within the kcal round-trip."),
    }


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
    for name, s_f in sorted(new.items()):
        closest = min(main, key=lambda k: abs(s_f - main[k]))
        sep_main = abs(s_f - main[closest])
        others = [abs(s_f - v) for k, v in new.items() if k != name]
        per_new.append({
            "molecule": name, "s_f_ev": round(s_f, 6),
            "minsep_vs_main_ev": round(sep_main, 6), "closest_main": closest,
            "minsep_vs_other_new_ev": (round(min(others), 6) if others else None),
            "above_h_hi": sep_main >= H_HI_EV,
        })
    before, after = pool_metrics(main), pool_metrics({**main, **new})
    all_above = all(p["above_h_hi"] for p in per_new)
    frac_ok = after["frac_pairs_below_h_hi"] <= before["frac_pairs_below_h_hi"]
    any_below = any(not p["above_h_hi"] for p in per_new)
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
        "verdict_under_ensemble_sweep": {
            "sweep_lo": lo["verdict"], "nominal": nominal["verdict"],
            "sweep_hi": hi["verdict"], "consistent": len(verdicts) == 1,
            "final": nominal["verdict"] if len(verdicts) == 1 else "FRAGILE",
        },
        "nominal": nominal, "sweep_lo": lo, "sweep_hi": hi,
        "h_hi_ev": H_HI_EV, "delta_max_ev": delta,
        "delta_source": ("largest measured single-vs-ensemble S_f gap in the main "
                         "set (self_check.ensemble_effect_on_s_f.max_abs_gap_ev)"),
        "rule": ("SUPPORTS_EXPANSION iff every new molecule sits >= h_hi from the "
                 "main set AND the sub-floor pair fraction does not increase; "
                 "DOES_NOT_SUPPORT iff some new molecule sits < h_hi AND the fraction "
                 "increases; otherwise MIXED; FRAGILE if the +/-delta_max sweep "
                 "disagrees with the nominal verdict"),
        "scope": ("S_f only.  P0 bought no Li labels, so it says nothing about "
                  "D_coord or cost effectiveness."),
    }


def main() -> int:
    if not RESULTS.is_dir():
        raise SystemExit("no fetched results at %s" % RESULTS)
    accepted, labels = accepted_rows(), {(r["name"], r["state"]): r for r in _read(LABELS)}
    main_vals = main_set_sf()
    check = self_check(main_vals, accepted, labels)
    if not check["passed"]:
        raise SystemExit("self-check failed: %s" % json.dumps(
            {"A": check["tier_A_frozen_definition_from_ensemble"]["max_abs_diff_ev"],
             "B": check["tier_B_log_pipeline_single_member"]["max_abs_gap_ev"]}))

    records, labels_new = [], []
    for name in MOLECULES:
        per_state = {}
        for state in STATES:
            log = RESULTS / ("%s_%s" % (name, state)) / "pass2" / "job.log"
            per_state[state] = parse_label(log) if log.is_file() else None
        if any(per_state[s] is None for s in STATES):
            records.append({"molecule": name, "status": "incomplete",
                            "why": "missing pass2 log"})
            continue
        bad = [s for s in STATES if not per_state[s]["terminated"]
               or not per_state[s]["g_single_eh"]]
        if bad:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "no normal termination / Gibbs for %s" % bad})
            continue
        # Same QC standard as the main set: every accepted state there has zero
        # imaginary modes (an imaginary mode means a saddle, whose "Gibbs energy"
        # is not a minimum's and cannot be compared with the pool).
        saddle = [s for s in STATES if per_state[s]["n_imaginary"] > 0]
        if saddle:
            records.append({"molecule": name, "status": "failed_qc",
                            "why": "imaginary modes present for %s (saddle point, not "
                                   "a minimum; the main set requires 0)" % saddle,
                            "n_imaginary": {s: per_state[s]["n_imaginary"]
                                            for s in STATES}})
            continue
        s_f = (float(per_state["M_plus"]["g_single_eh"])
               - float(per_state["M"]["g_single_eh"])) * EH_TO_EV
        rec = {"molecule": name, "status": "ok", "S_f_ev": round(s_f, 6),
               "g_single_M_eh": per_state["M"]["g_single_eh"],
               "g_single_M_plus_eh": per_state["M_plus"]["g_single_eh"],
               "qrrho": per_state["M"]["qrrho"],
               "cutoff_cm1": per_state["M"]["cutoff_cm1"],
               "n_members": 1,
               "n_imaginary": max(per_state["M"]["n_imaginary"],
                                  per_state["M_plus"]["n_imaginary"]),
               "lowest_freq_cm1": min([v for v in (per_state["M"]["lowest_freq_cm1"],
                                                  per_state["M_plus"]["lowest_freq_cm1"])
                                       if v], key=float, default="")}
        records.append(rec)
        labels_new.append(rec)

    doc = {
        "schema": "wpb5_p0_extension/v1",
        "preregistration": "docs/WPB5_P0_PREREGISTRATION_20261214.md",
        "question": ("does adding sulfite/sultone/siloxane anchors make the free-leg "
                     "separation S_f better identifiable inside the pool"),
        "self_check_against_main_set": check,
        "new_labels": records,
        "main_set_s_f_ev": {k: round(v, 6) for k, v in sorted(main_vals.items())},
        "conformer_caveat": {
            "new_labels_are": "single conformer (one ETKDGv3 embed, seed 0xC0FFEE)",
            "main_set_is": ("Boltzmann ensemble where a state has 2-3 accepted members "
                            "(25 of 48 states)"),
            "handled_by": "the +/-delta_max sweep in decision.verdict_under_ensemble_sweep",
        },
    }
    ok = [r for r in labels_new if r["status"] == "ok"]
    delta = check["ensemble_effect_on_s_f"]["max_abs_gap_ev"]
    if not ok:
        doc["decision"] = {"verdict": "INCONCLUSIVE",
                           "why": "no new molecule produced a QC-clean label",
                           "scope": "an honest None; no extrapolation"}
    else:
        d = decide({r["molecule"]: r["S_f_ev"] for r in ok}, main_vals, delta)
        if len(ok) < len(MOLECULES):
            d["verdict_scope"] = ("PARTIAL: computed on %d of %d new molecules; "
                                  "missing %s.  The pre-registration requires the "
                                  "rule to be re-run on the molecules that remain and "
                                  "the gap to be reported, not extrapolated."
                                  % (len(ok), len(MOLECULES),
                                     [r["molecule"] for r in records
                                      if r["status"] != "ok"]))
        else:
            d["verdict_scope"] = "FULL: all three new molecules produced a label"
        doc["decision"] = d

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "S_f_extension.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8",
        newline="\n")
    with (OUT / "S_f_extension.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["molecule", "status", "S_f_ev"],
                           lineterminator="\n")
        w.writeheader()
        for name, v in sorted(main_vals.items()):
            w.writerow({"molecule": name, "status": "main_set_frozen",
                        "S_f_ev": "%.6f" % v})
        for r in records:
            w.writerow({"molecule": r["molecule"], "status": r["status"],
                        "S_f_ev": r.get("S_f_ev", "")})

    files = [p for p in sorted(OUT.iterdir()) if p.is_file()
             and p.name != "SHA256SUMS.txt"]
    (OUT / "SHA256SUMS.txt").write_text(
        "".join("%s *%s\n" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.name)
                for p in files), encoding="utf-8", newline="\n")

    print("self-check A/B: %.1e / %.1e eV | ensemble effect on S_f <= %.4f eV"
          % (check["tier_A_frozen_definition_from_ensemble"]["max_abs_diff_ev"],
             check["tier_B_log_pipeline_single_member"]["max_abs_gap_ev"],
             check["ensemble_effect_on_s_f"]["max_abs_gap_ev"]))
    for r in records:
        print("  %-6s %-10s S_f=%s" % (r["molecule"], r["status"],
                                       r.get("S_f_ev", "None")))
    sw = doc["decision"].get("verdict_under_ensemble_sweep", {})
    print("verdict:", doc["decision"]["verdict"],
          "| sweep:", sw.get("sweep_lo"), sw.get("sweep_hi"), "->", sw.get("final"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
