"""WP4 motif enumeration inventory + the budget request for the next DFT batch.

Two separate jobs, because they must not be confused:

1. INVENTORY (zero new computation).  Tabulate the motif space that is already
   registered for the 12-molecule cohort: every candidate the xTB screen placed,
   its donor set, whether it survived the registered window, and whether a
   production DFT leg exists for it.  Also enumerate the geometric bidentate
   space directly from the free-molecule production geometry, so the *reachable*
   donor pairs are visible independently of what the screen happened to try.

2. BUDGET (a request, not an execution).  Convert the gaps found in (1) and in
   the state-identity layer into a priced job list using the MEASURED cost of
   the finished Li legs.  Nothing here submits or runs anything.

Registered thresholds reused (never re-invented):
  * motif screen donor contact : 2.4 A, window 25 kJ/mol, keep 3
    (``li_motif_sampling/li_motif_screen.json`` -> ``cutoffs``)
  * Li donor contact for state identity : 3.0 A
    (``state_identity/thresholds.json``)
The two are different layers and are labelled as such.

Newly registered here, before any use:
  * bidentate span window for the geometric enumeration:
    2.30 A <= D...D <= 3.40 A.  Rationale: a Li chelate with Li-D between 1.85
    and 2.10 A and a D-Li-D angle between 60 and 120 degrees spans 1.85 A to
    3.64 A; the cohort's own tightest observed chelate is DME O...O ~2.9 A.
    The window is a *reachability filter*, not a stability claim; pairs outside
    it are still listed with their distance so the filter can be re-read.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import orca_c1 as oc  # noqa: E402

REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
SCREEN_CSV = REPO / "outputs" / "physics_completion" / "li_motif_sampling" / "li_motif_screen.csv"
SCREEN_JSON = REPO / "outputs" / "physics_completion" / "li_motif_sampling" / "li_motif_screen.json"
COST = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"
SET = REPO / "data" / "metadata" / "physics_completion_set.csv"

BIDENTATE_MIN_A = 2.30
BIDENTATE_MAX_A = 3.40
DONOR_ELEMENTS = ("O", "N", "S", "P", "F")


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main_molecules():
    seen, out = set(), []
    for r in read_csv(SET):
        if r.get("in_main", "").strip().lower() in ("true", "1", "yes") and r["mol_id"] not in seen:
            seen.add(r["mol_id"])
            out.append((r["mol_id"], r["name"]))
    return sorted(out)


def free_geometry(name):
    """Production free-molecule geometry (def2-TZVPD leg)."""
    log = REPO / "work" / "wp2prod" / name / "M_tzvpd" / ("%s_M_tzvpd.log" % name)
    if not log.is_file():
        log = REPO / "work" / "wp2prod" / name / "M" / ("%s_M.log" % name)
    if not log.is_file():
        return None
    parsed = oc.parse_orca_log(log)
    if not parsed.get("final_symbols"):
        return None
    return parsed


def main():
    molecules = main_molecules()
    screen = {}
    with open(SCREEN_JSON, encoding="utf-8") as fh:
        js = json.load(fh)
    for leg in js["legs"]:
        screen[leg["record_id"]] = leg
    cutoffs = js.get("cutoffs", {})

    # --- 1a. every screened candidate --------------------------------------
    cand_rows = []
    for r in read_csv(SCREEN_CSV):
        rel_kj = None
        if r.get("energy_rel_kj") not in (None, ""):
            try:
                rel_kj = float(r["energy_rel_kj"])
            except ValueError:
                rel_kj = None
        dedup = r.get("dedup_reason", "")
        kept = r.get("kept", "").lower() == "true"
        if r.get("status") != "ok":
            decision = "screen_failed"
        elif dedup.startswith("duplicate"):
            decision = "screen_duplicate"
        elif dedup.startswith("outside_energy_window"):
            decision = "screen_outside_window"
        elif kept and r.get("placement") == "production_geometry":
            decision = "covered_by_production_DFT"
        elif kept:
            decision = "screened_in_no_DFT"
        else:
            decision = "screened_not_kept"
        cand_rows.append({
            "record_id": r["record_id"], "mol_id": r["mol_id"], "name": r["name"],
            "state": r["state"], "candidate_id": r["candidate_id"],
            "placement": r["placement"], "donor_indices": r["donor_indices"],
            "resolution_kj": ("" if rel_kj is None else "%.3f" % rel_kj),
            "li_min_distance_a": r.get("li_min_distance_a", ""),
            "n_donor_contacts": r.get("n_donor_contacts", ""),
            "kept": r.get("kept", ""), "motif_id": r.get("motif_id", ""),
            "decision": decision,
        })
    write_csv(OUT / "motif_candidates.csv", cand_rows,
              ["record_id", "mol_id", "name", "state", "candidate_id", "placement",
               "donor_indices", "resolution_kj", "li_min_distance_a",
               "n_donor_contacts", "kept", "motif_id", "decision"])

    # --- 1b. geometric bidentate space on the free molecule ----------------
    geo_rows = []
    for mol_id, name in molecules:
        parsed = free_geometry(name)
        if not parsed:
            geo_rows.append({"mol_id": mol_id, "name": name, "status": "free_geometry_missing"})
            continue
        syms, xyz = parsed["final_symbols"], parsed["final_coords"]
        donors = [(i, s) for i, s in enumerate(syms) if s in DONOR_ELEMENTS]
        for idx, (i, s) in enumerate(donors):
            rec = {"mol_id": mol_id, "name": name, "status": "computed",
                   "motif_kind": "monodentate", "donor_set": "%s%d" % (s, i),
                   "donor_elements": s, "donor_donor_ang": "",
                   "reachable": "yes",
                   "donor_charge_loewdin": "",
                   "distance_to_heavy_ang": "%.3f" % min(
                       (oc.dist(xyz[i], xyz[j]) for j, t in enumerate(syms)
                        if t != "H" and j != i), default=0.0)}
            loew = parsed.get("loewdin") or []
            for row in loew:
                if row[0] == i:
                    rec["donor_charge_loewdin"] = "%.4f" % row[2]
            geo_rows.append(rec)
            for j, t in donors[idx + 1:]:
                d = oc.dist(xyz[i], xyz[j])
                geo_rows.append({
                    "mol_id": mol_id, "name": name, "status": "computed",
                    "motif_kind": "bidentate", "donor_set": "%s%d+%s%d" % (s, i, t, j),
                    "donor_elements": "%s/%s" % (s, t),
                    "donor_donor_ang": "%.3f" % d,
                    "reachable": "yes" if BIDENTATE_MIN_A <= d <= BIDENTATE_MAX_A else "no",
                    "donor_charge_loewdin": "",
                    "distance_to_heavy_ang": "",
                })
    write_csv(OUT / "motif_geometric_enumeration.csv", geo_rows,
              ["mol_id", "name", "status", "motif_kind", "donor_set", "donor_elements",
               "donor_donor_ang", "reachable", "donor_charge_loewdin",
               "distance_to_heavy_ang"])

    # --- 1c. per-leg coverage: is the DFT leg the lowest motif? ------------
    # A kept motif whose screen offset is ~0 is the SAME basin as the production
    # geometry (the screen deduplicated the production-geometry candidate against
    # the newly placed twin and kept the twin).  Only a kept motif with a real
    # positive offset is a DISTINCT second minimum, and only those count as
    # "screened in but never run at DFT".
    leg_rows = []
    for record_id, leg in sorted(screen.items()):
        kept = [k for k in leg.get("kept", []) if k.get("kept", "true") == "true"]
        # identify the basin that the production DFT geometry belongs to: the
        # explicit production_geometry candidate when it survived dedup, else
        # the lowest-offset (0.000) kept motif, which is the twin it collapsed to
        prod = [k for k in kept if k.get("placement") == "production_geometry"]
        if not prod and kept:
            prod = [min(kept, key=lambda k: abs(float(k.get("energy_rel_kj") or 0)))]
        prod_ids = {id(k) for k in prod}
        extra_offsets = [float(k.get("energy_rel_kj") or 0) for k in kept
                         if id(k) not in prod_ids]
        leg_rows.append({
            "record_id": record_id, "mol_id": leg["mol_id"], "name": leg["name"],
            "state": leg["state"], "verdict": leg.get("verdict", ""),
            "n_sites": leg.get("n_sites", ""), "n_ok": leg.get("n_ok", ""),
            "n_kept": len(kept),
            "n_distinct_extra_motifs": len(extra_offsets),
            "nearest_distinct_extra_offset_kj": ("%.3f" % min(extra_offsets)) if extra_offsets else "",
            "dft_coverage": ("covered" if leg.get("verdict", "").startswith("production_motif")
                             else "not_covered"),
            "donor_sites": "|".join(str(d) for d in leg.get("donors", [])),
        })
    write_csv(OUT / "motif_leg_coverage.csv", leg_rows,
              ["record_id", "mol_id", "name", "state", "verdict", "n_sites", "n_ok",
               "n_kept", "n_distinct_extra_motifs", "nearest_distinct_extra_offset_kj",
               "dft_coverage", "donor_sites"])

    # --- 2. measured cost model -------------------------------------------
    costs = []
    for r in read_csv(COST):
        if r["state"] in ("LiM_plus", "LiM_2plus") and r.get("core_hours") not in (None, ""):
            costs.append(float(r["core_hours"]))
    costs.sort()
    n = len(costs)
    median = costs[n // 2] if n else 0.0
    p90 = costs[min(n - 1, int(round(0.9 * (n - 1))))] if n else 0.0
    total_li = sum(costs)

    # --- 3. the priced request --------------------------------------------
    # Which legs actually need a DFT motif check?  A leg qualifies when BOTH
    #   (a) its molecule takes part in at least one inverted pair, and
    #   (b) the screen kept a DISTINCT second motif within the measured
    #       sensitivity band, so the motif choice could move that inversion.
    # The band is the larger measured proxy: the geometry-source effect from
    # c1_method_band_summary.json (fallback: 1 kJ if that file is absent).
    band_kj = 1.0
    band_file = OUT / "c1_method_band_summary.json"
    if band_file.is_file():
        band = json.loads(band_file.read_text(encoding="utf-8"))
        geo = band.get("geometry_effect_abs_ev", {}).get("max")
        if geo:
            band_kj = float(geo) * 96.48533212
    flip_mols = set()
    tiers_file = OUT / "c1_flip_tiers.csv"
    if tiers_file.is_file():
        for r in read_csv(tiers_file):
            flip_mols.add(r["a"])
            flip_mols.add(r["b"])
    motif_need = []
    for leg in leg_rows:
        if leg["mol_id"] not in flip_mols:
            continue
        if not leg.get("nearest_distinct_extra_offset_kj"):
            continue
        if float(leg["nearest_distinct_extra_offset_kj"]) <= band_kj:
            motif_need.append(leg["record_id"])

    items = []

    def add(item, legs, basis, priority, blocked_by=""):
        items.append({
            "item": item, "n_legs": legs,
            "core_hours_at_median": "%.1f" % (legs * median),
            "core_hours_at_p90": "%.1f" % (legs * p90),
            "cost_basis": basis, "priority": priority, "blocked_by": blocked_by,
        })

    add("[LiM]0 reduction legs, 12 molecules x 1 leg (Opt + AnFreq, SMD, TZPD)",
        12, "measured median/p90 of the 23 finished Li legs", "P0",
        "none - this is the only missing redox state of the C1 design")
    add("DFT motif check for the %d legs whose distinct second motif is inside the measured "
        "sensitivity band and whose molecule takes part in an inverted pair (%s)"
        % (len(motif_need), "; ".join(motif_need)),
        len(motif_need), "measured median/p90 of the finished Li legs", "P1",
        "the xTB near-degeneracy is exactly the band that can move the inversion")
    add("Targeted re-screen + 1 new DFT leg for C16|AN|LiM_2plus (screen unresolved, 0 motifs kept)",
        1, "measured median/p90 of the finished Li legs", "P1",
        "pilot 2+ geometry dissociated while the production 2+ leg is bound")
    add("Optional xTB ESP_min scan on the free molecules (donor-site basicity ranking)",
        0, "xTB single points, ~30 s per molecule (measured screen cost)", "P2", "none")
    for it in items:
        it["total_core_hours_at_median"] = "%.1f" % (int(it["n_legs"]) * median)
        it["total_core_hours_at_p90"] = "%.1f" % (int(it["n_legs"]) * p90)

    request = {
        "schema_version": "wp4-motif-budget-1.0",
        "generator": "scripts/wp4_li_coordination/build_motif_enumeration.py",
        "status": "REQUEST_ONLY - nothing submitted, nothing run",
        "authorisation_required": True,
        "registered_cutoffs_reused": {
            "motif_screen_contact_a": cutoffs.get("contact_a"),
            "motif_screen_energy_window_kj": cutoffs.get("energy_window_kj"),
            "motif_screen_max_keep": cutoffs.get("max_keep"),
            "motif_screen_duplicate_rmsd_a": cutoffs.get("duplicate_rmsd_a"),
            "identity_li_contact_a": oc.LI_CONTACT_A,
        },
        "newly_registered_here": {
            "bidentate_span_window_a": [BIDENTATE_MIN_A, BIDENTATE_MAX_A],
            "note": "reachability filter only; no stability claim",
        },
        "measured_cost_model": {
            "n_finished_li_legs": n,
            "median_core_hours_per_leg": round(median, 3),
            "p90_core_hours_per_leg": round(p90, 3),
            "max_core_hours_per_leg": max(costs) if costs else None,
            "total_core_hours_of_finished_li_legs": round(total_li, 3),
            "source": "outputs/physics_completion/cost/production_cost_ledger.csv",
        },
        "items": items,
        "motif_check_leg_list": motif_need,
        "motif_check_band_kj": round(band_kj, 3),
        "requested_total_core_hours_at_median": "%.1f" % sum(int(i["n_legs"]) * median for i in items),
        "requested_total_core_hours_at_p90": "%.1f" % sum(int(i["n_legs"]) * p90 for i in items),
        "not_requested": [
            "C17|LiM_plus: value-structure mismatch (li_o_ang 1.769 vs the primary geometry's "
            "1.988/1.996).  A metadata correction closes it; no new computation.",
            "C04|LiM_2plus: the frozen label says rescue_budget_exhausted while the verdict file "
            "says the rejected candidates are geometry duplicates of the retained member.  Those "
            "are different scientific claims and no owner ruling exists; buying more compute "
            "before the ruling would settle neither.",
        ],
    }
    (OUT / "motif_budget_request.json").write_text(
        json.dumps(request, ensure_ascii=False, indent=2), encoding="utf-8")

    # --- console summary ---------------------------------------------------
    from collections import Counter
    print("candidates:", len(cand_rows), Counter(r["decision"] for r in cand_rows))
    print("geometric enumeration rows:", len(geo_rows),
          "reachable bidentate:",
          sum(1 for r in geo_rows if r.get("motif_kind") == "bidentate" and r.get("reachable") == "yes"),
          "of", sum(1 for r in geo_rows if r.get("motif_kind") == "bidentate"))
    print("measured Li legs: n=%d median=%.3f p90=%.3f max=%.3f core-h"
          % (n, median, p90, max(costs) if costs else 0))
    for it in items:
        print("  %-8s %2s legs  %6s core-h (median) %6s (p90)  %s"
              % (it["priority"], it["n_legs"], it["core_hours_at_median"],
                 it["core_hours_at_p90"], it["item"][:70]))
    print("requested total: %s core-h (median) / %s core-h (p90)"
          % (request["requested_total_core_hours_at_median"],
             request["requested_total_core_hours_at_p90"]))


if __name__ == "__main__":
    main()
