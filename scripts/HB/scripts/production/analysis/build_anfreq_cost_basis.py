#!/usr/bin/env python3
"""Build a COMPLETE AnFreq cost basis for the 48 accepted production states.

Why a new basis instead of the ledger
-------------------------------------
``production_cost_ledger.csv`` records ``phase=opt_numfreq`` for all 60 rows, but
the surviving local ``work/wp2prod/*/*/*.inp`` are **AnFreq**, and D3.1 proved the
ledger's DEC ``hpc_wall_sec`` equals the SUPERSEDED NumFreq run 3657089 while the
accepted Gibbs ``-422.18500001 Eh`` belongs to AnFreq ``3713652_12``.  A
cost-effectiveness claim about the accepted protocol must use what that protocol
actually costs, so this module assembles it from measured evidence only.

Which leg is the accepted state (this is the load-bearing mapping)
------------------------------------------------------------------
The cohort has FIVE legs per molecule -- ``M`` at def2-TZVP plus
``M_tzvpd``/``M_plus``/``LiM_plus``/``LiM_2plus`` at def2-TZVPD.  The accepted 48
label set is NOT the four cheapest legs: the accepted evidence
(``production_ensemble_structures.csv``, ``status=ready``, ``member_role=primary``)
points every neutral ``M`` slot at the **``M_tzvpd``** leg, i.e. all 48 accepted
labels are TZVPD.  An earlier revision of this module used the ``M`` (TZVP) leg for
the 12 neutrals and therefore priced a state that is not in the evidence set; the
mapping below is resolved from each accepted row's own ``log_path`` and is asserted
to cover exactly 48 states with slots ``M/M_plus/LiM_plus/LiM_2plus``.

Cost measures are not all the same, and the basis says which is which
---------------------------------------------------------------------
The 48 accepted logs are not all cluster runs: 32 are ``hpc_runs``, 15 are
``local_runs`` and 1 is a ``wp2prod`` rescue run.  Only cluster runs have an
accounting record, so:

  * ``hpc_runs`` legs  -> sacct ``TotalCPU`` (primary measure, core-hours direct)
  * local/rescue legs  -> ORCA ``TOTAL RUN TIME`` x ``%pal nprocs`` (wall-derived;
    a measured quantity, but a *different* measure and is labelled as such)

The two are reconciled, not silently mixed: for the 11 local-evidence legs the
cost-refill campaign re-ran the identical leg on the cluster, so the HPC
``TotalCPU`` and the local wall-derived value for the SAME leg are both available
and their ratio is reported as a calibration of the wall-derived numbers.  Nothing
is estimated, averaged or borrowed from another state: a state with neither
measurement is MISSING.
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
COSTDIR = REPO / "outputs" / "physics_completion" / "cost"
OUT = COSTDIR / "anfreq_cost_basis.csv"
NOTES = COSTDIR / "anfreq_cost_basis.json"
SACCTDIR = COSTDIR / "sacct_exports"
SACCT = SACCTDIR / "_anfreq_sacct.csv"                # original cohort export
REFILL = SACCTDIR / "_refill_sacct.csv"               # cost-refill export
MTZVPD = SACCTDIR / "_mtzvpd_sacct.csv"               # corrective M_tzvpd export
COHORT = REPO / "work" / "hpc_anfreq_cohort_20261016"
ENSEMBLE = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_structures.csv"

MOLS = ["DMC", "EMC", "DEC", "EC", "PC", "DME", "DOL", "GBL", "SL", "DMSO", "AN", "TMP"]
STATES = ["M", "M_tzvpd", "M_plus", "LiM_plus", "LiM_2plus"]
SLOTS = ["M", "M_plus", "LiM_plus", "LiM_2plus"]

# Where the pre-optimization pass that produced each accepted leg's start geometry
# ran.  The cohort's own manifest names ``work/wp2prod/<mol>/<state>/<mol>_<state>_opt.xyz``
# as every leg's geometry_source, so each accepted label is the product of TWO AnFreq
# passes on the same protocol: a prep pass here (local, no slurm accounting) and the
# evidence pass in the cohort (priced from accounting).  Both are measured; the prep
# pass is wall-derived and is kept in its own columns instead of being blended in.
PREP_ROOT = REPO / "work" / "wp2prod"

# The refill array is a FLAT 15-task array, so its element index is NOT the cohort
# 5-state ordinal.  This tuple is the authoritative order: it is read verbatim from
# ``wpb5_anfreq_cost_refill_20261213/manifest.json -> tasks`` (array index == list
# position).
REFILL_ORDER = [
    ("EC", "LiM_plus"), ("EC", "LiM_2plus"),
    ("PC", "M"), ("PC", "M_plus"), ("PC", "LiM_plus"), ("PC", "LiM_2plus"),
    ("DME", "M"), ("DME", "M_plus"), ("DME", "LiM_plus"), ("DME", "LiM_2plus"),
    ("DOL", "M"), ("DOL", "M_plus"), ("DOL", "LiM_plus"), ("DOL", "LiM_2plus"),
    ("GBL", "M"),
]

# Batch 2 (corrective).  Batch 1 assumed the accepted neutral ``M`` slot was the
# cohort ``M`` leg, so four of its re-measured legs are states outside the accepted
# label set.  This second flat 4-task array covers the legs the accepted evidence
# actually points at, keeping every accepted label on one measure.
MTZVPD_ORDER = [("PC", "M_tzvpd"), ("DME", "M_tzvpd"),
                ("DOL", "M_tzvpd"), ("GBL", "M_tzvpd")]


def parse_hms(s: str):
    """sacct TotalCPU: 'MM:SS.mmm' or 'H:MM:SS' or 'DD-HH:MM:SS'."""
    s = (s or "").strip()
    if not s or s == "00:00:00":
        return None
    days = 0
    if "-" in s:
        d, s = s.split("-", 1)
        days = int(d)
    parts = s.split(":")
    if len(parts) == 2:
        mm, ss = parts
        sec = int(mm) * 60 + float(ss)
    elif len(parts) == 3:
        hh, mm, ss = parts
        sec = int(hh) * 3600 + int(mm) * 60 + float(ss)
    else:
        return None
    return days * 86400 + sec


_TRT = re.compile(
    r"TOTAL RUN TIME:\s*(\d+)\s+days\s+(\d+)\s+hours\s+(\d+)\s+minutes\s+"
    r"(\d+)\s+seconds\s+(\d+)\s+msec")
_NPROCS = re.compile(r"%pal\s+nprocs\s+(\d+)")


def parse_log(path: Path) -> dict:
    """Wall clock and thread count as printed by ORCA itself."""
    out = {"wall_seconds": None, "nprocs": None, "terminated": False}
    if not path.is_file():
        return out
    txt = path.read_text(encoding="utf-8", errors="replace")
    out["terminated"] = "ORCA TERMINATED NORMALLY" in txt
    m = None
    for m in _TRT.finditer(txt):
        pass
    if m:
        d, h, mi, s, ms = (int(x) for x in m.groups())
        out["wall_seconds"] = d * 86400 + h * 3600 + mi * 60 + s + ms / 1000.0
    n = _NPROCS.search(txt)
    if n:
        out["nprocs"] = int(n.group(1))
    return out


def read_sacct(path: Path) -> dict:
    """{element_index -> {state, total_cpu_seconds}}"""
    if not path.is_file():
        return {}
    out = {}
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="|"):
            m = re.fullmatch(r"(\d+)_(\d+)", (r.get("JobID") or ""))
            if not m:
                continue
            out[int(m.group(2))] = {"state": r.get("State", ""),
                                    "seconds": parse_hms(r.get("TotalCPU"))}
    return out


_LEGDIR = re.compile(r"cohort_20261016/(hpc_runs|local_runs)/([A-Z]+)_"
                     r"(M_tzvpd|M_plus|LiM_2plus|LiM_plus|M)/job\.log$")

def accepted_legs() -> list:
    """The 48 accepted (molecule, slot) -> leg mapping, taken from the evidence."""
    rows = list(csv.DictReader(ENSEMBLE.open(encoding="utf-8")))
    ready = [r for r in rows
             if r.get("status") == "ready" and r.get("member_role") == "primary"]
    legs = []
    for r in ready:
        path = r.get("log_path") or ""
        m = _LEGDIR.search(path)
        if m:
            prov, mol, state = m.group(1), m.group(2), m.group(3)
        elif path.endswith("/anfreq_rescue/job.log"):
            prov, mol, state = "wp2prod_rescue", r["name"], r["slot"]
        else:
            raise SystemExit("accepted row has an unrecognised log_path: %s (slot %s/%s)"
                             % (path, r["name"], r["slot"]))
        legs.append({"molecule": mol, "slot": r["slot"], "leg_state": state,
                     "provenance": prov, "log_path": path})
    if len(legs) != 48:
        raise SystemExit("expected 48 accepted primary rows, found %d" % len(legs))
    keys = {(l["molecule"], l["slot"]) for l in legs}
    expect = {(m, s) for m in MOLS for s in SLOTS}
    if keys != expect:
        raise SystemExit("accepted slots differ from the 12x4 grid: extra=%s missing=%s"
                         % (sorted(keys - expect), sorted(expect - keys)))
    return legs


def _prep_record(mol: str, leg_state: str, cohort_geometry_source: str) -> dict:
    """The pre-optimization run that produced this leg's start geometry.

    Verified, not assumed: the cohort manifest records the geometry_source, and this
    returns a record only when that file is the ``_opt.xyz`` inside the prep directory
    being measured.
    """
    d = PREP_ROOT / mol / leg_state
    opt_name = "%s_%s_opt.xyz" % (mol, leg_state)
    opt = d / opt_name
    rel_opt = "work/wp2prod/%s/%s/%s" % (mol, leg_state, opt_name)
    rec = {"prep_dir": "work/wp2prod/%s/%s" % (mol, leg_state),
           "prep_opt_xyz": rel_opt, "prep_wall_seconds": "",
           "prep_nprocs": "", "prep_core_hours": "", "prep_status": "MISSING",
           "prep_note": ""}
    if not opt.is_file():
        rec["prep_note"] = "no %s in %s" % (opt_name, d)
        return rec
    if (cohort_geometry_source or "").replace("\\", "/").lstrip("./") != rel_opt:
        rec["prep_note"] = ("cohort geometry_source %r is not this prep output %r"
                            % (cohort_geometry_source, rel_opt))
        rec["prep_status"] = "MISMATCH"
        return rec
    logs = sorted(d.glob("*.log"))
    if not logs:
        rec["prep_note"] = "prep output exists but no log to measure"
        return rec
    info = parse_log(_named_log(logs, mol, leg_state))
    if not (info["wall_seconds"] and info["nprocs"]):
        rec["prep_note"] = "prep log has no usable TOTAL RUN TIME / nprocs"
        return rec
    rec.update(prep_wall_seconds="%.3f" % info["wall_seconds"],
               prep_nprocs=info["nprocs"],
               prep_core_hours="%.6f" % (info["wall_seconds"] * info["nprocs"] / 3600.0),
               prep_status="complete",
               prep_note=("wall-derived: this pass ran locally, so it has no slurm "
                          "accounting record"))
    return rec


def _named_log(logs, mol: str, leg_state: str) -> Path:
    want = ("%s_%s.log" % (mol, leg_state)).lower()
    for p in logs:
        if p.name.lower() == want:
            return p
    return logs[0]


def _cohort_sources() -> dict:
    """{(molecule, state) -> geometry_source} from the cohort manifest."""
    p = COHORT / "manifest.json"
    if not p.is_file():
        return {}
    man = json.loads(p.read_text(encoding="utf-8"))
    return {(l["name"], l["state"]): l.get("geometry_source")
            for l in man.get("legs", [])}


def build() -> dict:
    idx_of = {(m, s): i for i, (m, s) in
              enumerate((m, s) for m in MOLS for s in STATES)}
    original = read_sacct(SACCT)
    refill_all = read_sacct(REFILL)
    refill = {REFILL_ORDER[i]: rec for i, rec in refill_all.items()
              if 0 <= i < len(REFILL_ORDER)}
    stray = sorted(i for i in refill_all if not 0 <= i < len(REFILL_ORDER))
    if stray:
        raise SystemExit("refill sacct has element indices outside the 15-task "
                         "manifest: %s" % stray)
    mtzvpd_all = read_sacct(MTZVPD)
    mtzvpd = {MTZVPD_ORDER[i]: rec for i, rec in mtzvpd_all.items()
              if 0 <= i < len(MTZVPD_ORDER)}
    stray2 = sorted(i for i in mtzvpd_all if not 0 <= i < len(MTZVPD_ORDER))
    if stray2:
        raise SystemExit("corrective sacct has element indices outside the 4-task "
                         "manifest: %s" % stray2)

    legs = accepted_legs()
    sources = _cohort_sources()

    # Fail-closed on the thing that actually matters: every accepted LEG that the
    # cohort sacct cannot price must have a re-measurement.  The comparison is made
    # on leg identity (molecule, leg_state), not on the accepted slot name -- the
    # slot ``M`` is the ``M_tzvpd`` leg, which is the distinction an earlier revision
    # of this module got wrong.
    needed = {}
    for lg in legs:
        key = (lg["molecule"], lg["leg_state"])
        i = idx_of[key]
        if not (original.get(i) and original[i]["seconds"]):
            needed[key] = i
    measured = set(refill) | set(mtzvpd)
    uncovered = set(needed) - measured
    if uncovered:
        raise SystemExit("accepted legs with neither accounting nor re-measurement: %s"
                         % sorted(uncovered))
    extra_measured = sorted(measured - set(needed))
    rows = []
    for lg in legs:
        mol, slot, state = lg["molecule"], lg["slot"], lg["leg_state"]
        element = idx_of[(mol, state)]
        log = REPO / lg["log_path"]
        info = parse_log(log)
        rec = {
            "molecule": mol, "state": slot, "cohort_leg": "%s/%s" % (mol, state),
            "cohort_element": element,
            "accepted_run_provenance": lg["provenance"],
            "measure": "", "total_cpu_seconds": "", "wall_seconds": "",
            "nprocs": "" if info["nprocs"] is None else info["nprocs"],
            "local_wall_core_hours": "", "core_hours": "",
            "cost_status": "MISSING", "note": "",
        }
        wall_ch = None
        if info["wall_seconds"] is not None:
            rec["wall_seconds"] = "%.3f" % info["wall_seconds"]
            if info["nprocs"]:
                wall_ch = info["wall_seconds"] * info["nprocs"] / 3600.0
                rec["local_wall_core_hours"] = "%.6f" % wall_ch

        # Priced by the cluster accounting record whenever one exists for this exact
        # leg.  A local-evidence leg with a protocol-identical cluster re-measurement
        # is likewise priced on the cluster, so 47 of 48 rows share ONE measure; the
        # local wall clock is kept as a separate column instead of being mixed in.
        sacct_rec = original.get(element) if lg["provenance"] == "hpc_runs" else None
        remark = mtzvpd.get((mol, state)) or refill.get((mol, state))
        if sacct_rec and sacct_rec["seconds"]:
            rec.update(measure="sacct_TotalCPU",
                       total_cpu_seconds="%.3f" % sacct_rec["seconds"],
                       core_hours="%.6f" % (sacct_rec["seconds"] / 3600.0),
                       cost_status="complete",
                       note="cluster accounting record of the run that produced the "
                            "accepted evidence")
        elif remark and remark["seconds"]:
            rec.update(measure="refill_sacct_TotalCPU",
                       total_cpu_seconds="%.3f" % remark["seconds"],
                       core_hours="%.6f" % (remark["seconds"] / 3600.0),
                       cost_status="complete",
                       note="accepted evidence came from a %s run with no accounting "
                            "record; priced by a protocol-identical cluster "
                            "re-measurement of the same leg"
                            % lg["provenance"])
        elif wall_ch is not None:
            rec.update(measure="log_wallclock_x_nprocs",
                       core_hours="%.6f" % wall_ch, cost_status="complete",
                       note="no cluster accounting record for this leg; ORCA TOTAL RUN "
                            "TIME x %%pal nprocs (wall-derived, not TotalCPU)")
        if rec["cost_status"] != "complete":
            rec["note"] = "no accounting record, no cluster re-measurement, no usable log wall clock"

        # The prep pass that produced this leg's start geometry (verified against the
        # cohort manifest's own geometry_source).
        prep = _prep_record(mol, state, sources.get((mol, state), ""))
        rec.update(prep)
        if rec["core_hours"] and rec["prep_core_hours"]:
            rec["label_total_core_hours"] = "%.6f" % (float(rec["core_hours"]) +
                                                      float(rec["prep_core_hours"]))
        else:
            rec["label_total_core_hours"] = ""
        rows.append(rec)

    complete = [r for r in rows if r["cost_status"] == "complete"]
    by_measure = {}
    for r in complete:
        by_measure[r["measure"]] = by_measure.get(r["measure"], 0) + 1

    # --- cross-check 1: thread utilisation of the TotalCPU legs ------------------
    util = []
    for r in rows:
        if r["measure"] == "sacct_TotalCPU" and r["wall_seconds"] and r["nprocs"]:
            util.append(float(r["total_cpu_seconds"]) /
                        (float(r["wall_seconds"]) * int(r["nprocs"])))
    utilisation = {
        "n": len(util),
        "mean": round(statistics.mean(util), 4) if util else None,
        "min": round(min(util), 4) if util else None,
        "max": round(max(util), 4) if util else None,
        "meaning": "TotalCPU / (wall x nprocs); near 1 means the leg actually used "
                   "all threads it was given",
    }

    # --- cross-check 2: local wall-derived cost vs cluster re-measurement -------
    # These are the legs where the accepted evidence came from a local run AND the
    # refill campaign re-ran the identical leg on the cluster, so both a local wall
    # clock and a cluster TotalCPU exist for the SAME state.  Nothing else in the
    # basis mixes hardware, so this is the only place the two measures meet.
    calib = []
    for r in rows:
        if not r["local_wall_core_hours"]:
            continue
        key = (r["molecule"], r["cohort_leg"].split("/")[1])
        rr = refill.get(key)
        if rr and rr["seconds"]:
            hpc_ch = rr["seconds"] / 3600.0
            local_ch = float(r["local_wall_core_hours"])
            calib.append({
                "molecule": r["molecule"], "leg_state": key[1],
                "local_wall_core_hours": round(local_ch, 6),
                "hpc_totalcpu_core_hours": round(hpc_ch, 6),
                "ratio_hpc_over_local": round(hpc_ch / local_ch, 4) if local_ch else None,
            })
    ratios = [c["ratio_hpc_over_local"] for c in calib if c["ratio_hpc_over_local"]]
    calibration = {
        "n_legs": len(calib),
        "ratio_mean": round(statistics.mean(ratios), 4) if ratios else None,
        "ratio_median": round(statistics.median(ratios), 4) if ratios else None,
        "ratio_min": round(min(ratios), 4) if ratios else None,
        "ratio_max": round(max(ratios), 4) if ratios else None,
        "meaning": "for the same leg, cluster TotalCPU core-hours divided by the "
                   "local wall-derived core-hours.  It is NOT 1.0 and is not treated "
                   "as 1.0: the spread is why the basis prices legs on the cluster "
                   "record wherever one exists and keeps wall-derived values in "
                   "their own column rather than blending the two",
        "legs": calib,
    }

    # --- re-measured legs that are NOT accepted evidence ------------------------
    # These come from batch 1 having aimed at the accepted ``M`` slot as if it were
    # the TZVP ``M`` leg.  The measurement is real, it just prices a state outside the
    # accepted label set, so it is kept visible instead of being silently dropped --
    # and it is NOT added to any per-molecule total above.
    accepted_rate = {(r["molecule"], r["cohort_leg"].split("/")[1]) for r in rows}
    extras = []
    for key in extra_measured:
        sr = mtzvpd.get(key) or refill.get(key)
        if not (sr and sr["seconds"]):
            continue
        extras.append({"molecule": key[0], "leg_state": key[1],
                       "core_hours": round(sr["seconds"] / 3600.0, 6),
                       "in_accepted_label_set": key in accepted_rate,
                       "why_not_in_basis":
                           "the %s leg of %s is not one of the 48 accepted labels: "
                           "the accepted M slot is the TZVPD M_tzvpd leg, so this TZVP "
                           "M measurement prices a state outside the label set"
                           % (key[1], key[0])})

    # --- per-molecule four-state totals ----------------------------------------
    per_mol = {}
    for m in MOLS:
        rr = [r for r in rows if r["molecule"] == m]
        vals = [float(r["core_hours"]) for r in rr if r["core_hours"]]
        prep = [float(r["prep_core_hours"]) for r in rr if r["prep_core_hours"]]
        tot = [float(r["label_total_core_hours"]) for r in rr
               if r["label_total_core_hours"]]
        measures = sorted({r["measure"] for r in rr if r["measure"]})
        per_mol[m] = {
            "legs_complete": len(vals), "legs_total": len(rr),
            "four_state_leg_core_hours": round(sum(vals), 6) if len(vals) == 4 else None,
            "four_state_prep_core_hours": round(sum(prep), 6) if len(prep) == 4 else None,
            "four_state_label_core_hours": round(sum(tot), 6) if len(tot) == 4 else None,
            "measures": measures,
        }
    legs_tot = [v["four_state_leg_core_hours"] for v in per_mol.values()
                if v["four_state_leg_core_hours"]]
    prep_tot = [v["four_state_prep_core_hours"] for v in per_mol.values()
                if v["four_state_prep_core_hours"]]
    label_tot = [v["four_state_label_core_hours"] for v in per_mol.values()
                 if v["four_state_label_core_hours"]]
    prep_pass = {
        "n_legs": sum(1 for r in rows if r["prep_status"] == "complete"),
        "statuses": _count_statuses(rows),
        "measure": "log_wallclock_x_nprocs (this run ran locally; no accounting)",
        "sum_core_hours": round(sum(float(r["prep_core_hours"]) for r in rows
                                    if r["prep_core_hours"]), 6),
        "what_this_run_actually_is": (
            "a SECOND frequency-only AnFreq at the same frozen geometry, not an "
            "optimisation.  ORCA's AnFreq does a single point plus an analytical "
            "Hessian and does not move the nuclei (the accepted records say so: "
            "'frequency Hessian from AnFreq ... no Opt'), so the cohort leg and this "
            "wp2prod run are the same calculation performed twice.  The spend is real "
            "and belongs in the production total; it is not a geometry-generation "
            "stage"),
        "unmeasured_opt_stage": (
            "the geometry both runs sit on came from an Opt run (work/wp2prod/DMC/M/"
            "DMC_M_trj.xyz has 6 frames, first = geom.xyz, last = _opt.xyz), and that "
            "Opt run's log is NOT preserved, so its cost is unmeasured -- not zero.  "
            "The chain is therefore: Opt (unmeasured) -> AnFreq (measured here) -> "
            "AnFreq again (measured here) -> accepted Gibbs"),
        "upstream_pipeline": {
            "documented_chain": ("RDKit ETKDG+MMFF embed -> xTB GFN2 Opt (gas) -> "
                                 "prep AnFreq (priced above) -> evidence AnFreq"),
            "source": ("scripts/build_physics_completion_batch.py: PILOT_GEOM_NOTE "
                       "and the PILOT_COST_JOBS record"),
            "recorded_xTB_core_hours_for_48_states": 0.0033,
            "attributed_here": False,
            "why": ("it is two orders of magnitude below one label and is not part of "
                    "the AnFreq label chain; it is recorded rather than ignored so the "
                    "basis never implies the chain starts at the prep pass"),
            "not_attributed_stage": (
                "a separate orca_sp stage exists in the same pilot record (60 jobs, "
                "5.2882 core-h).  It belongs to the single-point / IP pilot, not to the "
                "Gibbs label chain, so it is not summed into label cost"),
            "still_unmeasured": (
                "anything before the RDKit embed (SMILES preparation, protonation "
                "states) is not recorded and is neither counted nor claimed to be zero"),
        },
    }
    costs = dict(
        n_molecules=len(legs_tot),
        # evidence pass only -- what the accepted log_paths came from
        leg_sum_core_hours=round(sum(legs_tot), 6) if legs_tot else None,
        leg_median_core_hours=round(statistics.median(legs_tot), 6) if legs_tot else None,
        leg_mean_core_hours=round(statistics.mean(legs_tot), 6) if legs_tot else None,
        # prep pass only -- what produced the start geometries
        prep_sum_core_hours=round(sum(prep_tot), 6) if prep_tot else None,
        prep_median_core_hours=round(statistics.median(prep_tot), 6) if prep_tot else None,
        # what the 48 labels actually cost to produce
        label_sum_core_hours=round(sum(label_tot), 6) if label_tot else None,
        label_median_core_hours=(round(statistics.median(label_tot), 6)
                                 if label_tot else None),
        label_mean_core_hours=(round(statistics.mean(label_tot), 6)
                               if label_tot else None),
        label_min_core_hours=round(min(label_tot), 6) if label_tot else None,
        label_max_core_hours=round(max(label_tot), 6) if label_tot else None,
    )

    return {
        "schema": "wpb5_anfreq_cost_basis/v2",
        "purpose": ("complete measured AnFreq cost for the 48 accepted production "
                    "states, on the leg each accepted row's own evidence came from"),
        "replaces_basis": ("production_cost_ledger.csv (phase=opt_numfreq, a legacy "
                           "tier; DEC's two rows there are the superseded NumFreq run)"),
        "why_not_the_ledger": {
            "ledger_phase": "opt_numfreq on all 60 rows",
            "actual_local_inputs": ("the surviving work/wp2prod/*/*/*.inp are AnFreq, "
                                    "not NumFreq"),
            "accepted_evidence_source": ("production_ensemble_structures primary "
                                         "log_path, all under hpc_anfreq_cohort_20261016 "
                                         "or the wp2prod rescue"),
            "dec_case": ("the ledger's DEC hpc_wall_sec equals the SUPERSEDED NumFreq "
                         "run 3657089, while the accepted Gibbs -422.18500001 Eh "
                         "belongs to AnFreq 3713652"),
        },
        "sacct_export": _sacct_audit(),
        "ledger_untouched": True,
        "accepted_states": len(rows),
        "complete": len(complete),
        "missing": len(rows) - len(complete),
        "by_measure": by_measure,
        "utilization": utilisation,
        "local_vs_hpc_calibration": calibration,
        "refill_legs_not_in_basis": extras,
        "prep_pass": prep_pass,
        "per_molecule": per_mol,
        "costs": costs,
        "rows": rows,
        "policy": ("every cost is a measured ORCA/slurm quantity; the measure is "
                   "recorded per row and never treated as interchangeable without "
                   "the calibration above; a state with no measurement is MISSING and "
                   "is never estimated, averaged, or substituted from another state"),
    }


def _sacct_audit() -> dict:
    """Provenance of the original-cohort sacct export and what slurm retention lost."""
    import hashlib
    present = set()
    rows = 0
    if SACCT.is_file():
        body = SACCT.read_bytes()
        with SACCT.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="|"):
                rows += 1
                m = re.fullmatch(r"(\d+)_(\d+)", (r.get("JobID") or ""))
                if m:
                    present.add(int(m.group(2)))
        digest = hashlib.sha256(body).hexdigest()
    else:
        digest = None
    n_cohort = len(MOLS) * len(STATES)
    purged = sorted(set(range(n_cohort)) - present)
    return {
        "file": "outputs/physics_completion/cost/sacct_exports/_anfreq_sacct.csv",
        "sha256": digest,
        "rows": rows,
        "delimiter": "|",
        "cohort_elements_total": n_cohort,
        "elements_present": len(present),
        "elements_purged": len(purged),
        "purged_indices": ("%d-%d" % (purged[0], purged[-1])
                           if purged and purged == list(range(purged[0], purged[-1] + 1))
                           else purged),
        "meaning": ("slurm purged a contiguous block of the original cohort's array "
                    "elements, which is why a complete basis needs both the surviving "
                    "records and a re-measurement"),
    }


def _count_statuses(rows: list) -> dict:
    out = {}
    for r in rows:
        k = r.get("prep_status") or "UNKNOWN"
        out[k] = out.get(k, 0) + 1
    return out


def write(doc: dict) -> None:
    COSTDIR.mkdir(parents=True, exist_ok=True)
    cols = ["molecule", "state", "cohort_leg", "cohort_element",
            "accepted_run_provenance", "measure", "total_cpu_seconds", "wall_seconds",
            "nprocs", "local_wall_core_hours", "core_hours",
            "prep_dir", "prep_opt_xyz", "prep_wall_seconds", "prep_nprocs",
            "prep_core_hours", "prep_status", "prep_note",
            "label_total_core_hours", "cost_status", "note"]
    with OUT.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows([{k: r.get(k, "") for k in cols} for r in doc["rows"]])
    NOTES.write_text(json.dumps(doc, ensure_ascii=False, indent=2) + "\n",
                     encoding="utf-8", newline="\n")
    print("wrote %s : complete=%d/%d by_measure=%s missing=%d"
          % (OUT.name, doc["complete"], doc["accepted_states"],
             doc["by_measure"], doc["missing"]))
    print("per-molecule: %s" % json.dumps(doc["costs"]))
    c = doc["local_vs_hpc_calibration"]
    print("local-vs-hpc calibration: n=%d ratio mean=%s range=[%s,%s]"
          % (c["n_legs"], c["ratio_mean"], c["ratio_min"], c["ratio_max"]))


def main(argv=None) -> int:
    doc = build()
    write(doc)
    return 0 if doc["missing"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
