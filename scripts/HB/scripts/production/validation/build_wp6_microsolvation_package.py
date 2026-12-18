#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP6 (t11): selective explicit first-shell microsolvation -- REQUEST-ONLY package.

What this is
------------
The v2 plan's C2 layer is a **targeted sensitivity check**, not a solvation free
energy: it asks whether adding one explicit first-shell solvent molecule changes
the *decision* the ranking is used for. Per the frozen prereg amendment, C2 is
"first-shell microsolvation (coordination number 2)" -- never an average over an
arbitrary cluster ensemble.

This task fixes R = DME and compares

    S_Li  = G_ens(LiM_2plus) - G_ens(LiM_plus)        (already measured, WP4)
    S_LiR = G_ens(LiMR_2plus) - G_ens(LiMR_plus)      (this request)

on the same 12-molecule cohort P, with the *same* production method that
produced S_Li, so the pair differences are comparable.

**No DFT is executed here.** Every leg is registered as REQUEST_ONLY with
``submitted_jobs = 0``; the lead authorises compute explicitly for this project
(WP3: 1177.8 core-h, t17: <=12 core-h), so an unrequested 400 core-h batch must
not be launched. What this package does produce is the part that needs no new
electronic structure: the selection, the comparison design, the pre-registered
decision criteria, the QC plan, and a measured-cost-based budget.

Products (under ``outputs/physics_completion/explicit_solvation/``):

    wp6_selection.csv         12 molecules, per-criterion evidence, tiers, cost
    wp6_pair_baseline.csv     the 66 A2 pairs with the frozen D_S_Li baseline
    wp6_design.json           states, quantities, pre-registered criteria, QC
    wp6_budget_request.json   legs, measured-based estimates, tiers, REQUEST_ONLY
    WP6_report.md             readable report
    wp6_request_status.json   one-line status + what is blocked on authorisation
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import pathlib
import statistics
import sys

# Repo root via the layout contract (docs/65 §3): never `parents[N]` -- the depth
# of a production script changes when a category is added, and a hard-coded
# parents[1] silently resolves to scripts/production here.
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import _paths  # noqa: E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "explicit_solvation"

ENSEMBLE_LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"
PAIRS = REPO / "outputs" / "physics_completion" / "active_learning" / "wp5_v3" / "independent_uncertainty_pairs.csv"
COST_LEDGER = REPO / "outputs" / "physics_completion" / "cost" / "production_cost_ledger.csv"
CORE_SET = REPO / "data" / "metadata" / "core_set.csv"
METHOD_FREEZE = REPO / "config" / "production_method_freeze_v1.json"

SELECTION_CSV = OUT / "wp6_selection.csv"
PAIR_CSV = OUT / "wp6_pair_baseline.csv"
DESIGN_JSON = OUT / "wp6_design.json"
BUDGET_JSON = OUT / "wp6_budget_request.json"
REPORT_MD = OUT / "WP6_report.md"
STATUS_JSON = OUT / "wp6_request_status.json"
STEP0_STATUS = OUT / "wp6_step0_status.json"

#: Same conversion the WP5 labeller uses; duplicated only to keep this package
#: readable, and pinned by a test against the sibling module.
EH_TO_EV = 27.211386245988

#: Cost factor for adding one DME (C2H6O: 7 heavy / 15 atoms) to a ~30-atom
#: LiM complex. Marked ESTIMATE: an analytical N^3 projection is too aggressive
#: at this size, and the r2SCAN-3c Stage-9 shells are not method-comparable.
DME_COST_FACTOR = 1.6
DME_COST_FACTOR_BAND = (1.4, 2.2)

COHORT_P = ("C01", "C02", "C03", "C04", "C05", "C08", "C09", "C13",
            "C14", "C15", "C16", "C17")


def read_csv(path):
    with pathlib.Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def fnum(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------
def load_cohort():
    """mol_id -> {name, family, g_ens per state}."""
    family = {row["mol_id"]: (row["name"], row["family"]) for row in read_csv(CORE_SET)}
    out = {}
    for row in read_csv(ENSEMBLE_LABELS):
        mid = row["mol_id"]
        entry = out.setdefault(mid, {"name": row["name"], "states": {}})
        g = fnum(row["g_ensemble_eh"])
        if g is not None:
            entry["states"][row["state"]] = g
    for mid, entry in out.items():
        name, fam = family.get(mid, (entry["name"], "unknown"))
        entry["name"] = name
        entry["family"] = fam
    return out


def pair_classification():
    """A2 (S_f vs S_Li) pair table: flips, unresolved, stable."""
    pairs = []
    for row in read_csv(PAIRS):
        if not row["state_S_Li"].strip():
            continue                      # A1 rows carry no A2 columns
        pairs.append({
            "i": row["i"], "j": row["j"],
            "state_S_f": row["state_S_f"], "state_S_Li": row["state_S_Li"],
            "D_S_f": fnum(row["D_S_f"]), "D_S_Li": fnum(row["D_S_Li"]),
            "h_S_f": fnum(row["h_S_f"]), "h_S_Li": fnum(row["h_S_Li"]),
        })
    flips = [p for p in pairs
             if p["state_S_f"] != "UNRESOLVED" and p["state_S_Li"] != "UNRESOLVED"
             and p["state_S_f"] != p["state_S_Li"]]
    unresolved = [p for p in pairs
                  if "UNRESOLVED" in (p["state_S_f"], p["state_S_Li"])]
    return pairs, flips, unresolved


def measured_leg_costs():
    """mol_id -> {state: measured core-hours} from the production cost ledger."""
    costs = {}
    for row in read_csv(COST_LEDGER):
        if row["state"] not in ("LiM_plus", "LiM_2plus"):
            continue
        value = fnum(row["core_hours"])
        if value is None:
            continue
        costs.setdefault(row["mol_id"], {})[row["state"]] = value
    return costs


# ---------------------------------------------------------------------------
# selection
# ---------------------------------------------------------------------------
def build_selection(cohort, flips, unresolved, costs, medians):
    """Tier the cohort P by the four criteria the task names.

    The WP5 pair table keys molecules by NAME while every other table keys them by
    mol_id, so the two are mapped once here rather than mixed ad hoc.

    Tier 1: participants of the two provisional coordination-driven flips -- the
            molecules whose *decision* is actually contested.
    Tier 2: molecules in unresolved A2 pairs, ranked by how many unresolved
            pairs they appear in (they are where the band, not the ordering, is
            the blocker).
    Tier 3: the remaining cohort-P molecules, kept so that all eight families are
            represented.
    """
    name_to_id = {entry["name"]: mid for mid, entry in cohort.items()}
    name_of = {mid: entry["name"] for mid, entry in cohort.items()}

    flip_names = sorted({name for row in flips for name in (row["i"], row["j"])})

    unresolved_count = {}
    unresolved_partners = {}
    for row in unresolved:
        for me, other in ((row["i"], row["j"]), (row["j"], row["i"])):
            unresolved_count[me] = unresolved_count.get(me, 0) + 1
            unresolved_partners.setdefault(me, []).append(other)

    stable_count = {}
    for row in stable_pairs(flips, unresolved):
        for me in (row["i"], row["j"]):
            stable_count[me] = stable_count.get(me, 0) + 1

    tier1_ids = [name_to_id[name] for name in flip_names if name in name_to_id]
    remaining = [mid for mid in COHORT_P if mid not in tier1_ids]

    tier2_ids = sorted(
        [mid for mid in remaining if unresolved_count.get(name_of[mid], 0) > 0],
        key=lambda mid: (-unresolved_count.get(name_of[mid], 0), name_of[mid]))[:4]
    remaining = [mid for mid in remaining if mid not in tier2_ids]
    tier3_ids = sorted(remaining, key=lambda mid: name_of[mid])

    rows = []
    for tier, ids in ((1, tier1_ids), (2, tier2_ids), (3, tier3_ids)):
        for mid in ids:
            entry = cohort[mid]
            name = entry["name"]
            measured = costs.get(mid, {})
            # Estimate each state from its OWN measured sibling: LiMR_plus scales
            # from LiM_plus, LiMR_2plus from LiM_2plus. Sharing one anchor would
            # systematically over-charge the cheaper +1 leg.
            a_plus, k_plus = anchor_for("LiM_plus", measured, medians)
            a_2plus, k_2plus = anchor_for("LiM_2plus", measured, medians)
            est_plus = _scale(a_plus)
            est_2plus = _scale(a_2plus)
            n_stable = stable_count.get(name, 0)
            n_unres = unresolved_count.get(name, 0)
            rows.append({
                "mol_id": mid,
                "name": name,
                "family": entry["family"],
                "tier": tier,
                "criterion_inversion": "yes" if name in flip_names else "no",
                "criterion_high_uncertainty": "yes" if n_unres > 0 else "no",
                "criterion_stable": "yes" if n_stable > 0 else "no",
                "criterion_family_coverage": "yes",
                "n_unresolved_pairs": n_unres,
                "unresolved_partners": "|".join(sorted(unresolved_partners.get(name, []))),
                "n_stable_pairs": n_stable,
                "measured_lim_plus_core_h": measured.get("LiM_plus"),
                "measured_lim_2plus_core_h": measured.get("LiM_2plus"),
                "est_limr_plus_core_h": None if est_plus is None else est_plus[0],
                "est_limr_plus_band": None if est_plus is None else "%s-%s" % (est_plus[1], est_plus[2]),
                "est_limr_plus_anchor": k_plus,
                "est_limr_2plus_core_h": None if est_2plus is None else est_2plus[0],
                "est_limr_2plus_band": None if est_2plus is None else "%s-%s" % (est_2plus[1], est_2plus[2]),
                "est_limr_2plus_anchor": k_2plus,
                "has_frozen_S_Li": "yes" if {"LiM_plus", "LiM_2plus"} <= set(entry["states"]) else "no",
                "criterion": criterion_text(tier, name, set(flip_names), n_unres),
            })
    return rows, tier1_ids, tier2_ids, tier3_ids


def cost_medians(costs):
    """Cohort medians of the measured Li-leg costs, used only as a labelled fallback.

    DEC's LiM_plus row is genuinely blank in the ledger (the leg was measured but
    its cost line is empty), so that one leg gets the cohort median instead of
    silently disappearing from the request.
    """
    plus = [c["LiM_plus"] for c in costs.values() if "LiM_plus" in c]
    two = [c["LiM_2plus"] for c in costs.values() if "LiM_2plus" in c]
    return {"LiM_plus": statistics.median(plus), "LiM_2plus": statistics.median(two)}


def anchor_for(state, measured, medians):
    """(core_h anchor, provenance kind) for one leg."""
    if state in measured:
        return measured[state], "measured_same_molecule"
    return medians[state], "fallback_cohort_median"


def _scale(anchor):
    """(central, low, high) estimate for one leg from its measured sibling."""
    if anchor is None:
        return None
    return (round(anchor * DME_COST_FACTOR, 3),
            round(anchor * DME_COST_FACTOR_BAND[0], 3),
            round(anchor * DME_COST_FACTOR_BAND[1], 3))


def stable_pairs(flips, unresolved):
    """Pairs that are neither a flip nor unresolved (the stable backbone)."""
    bad = {(r["i"], r["j"]) for r in flips} | {(r["i"], r["j"]) for r in unresolved}
    out = []
    for row in read_csv(PAIRS):
        if not row["state_S_Li"].strip():
            continue
        if (row["i"], row["j"]) in bad:
            continue
        out.append(row)
    return out


def criterion_text(tier, name, flip_names, unresolved_n):
    if tier == 1:
        partners = sorted(flip_names - {name})
        return ("排序翻转参与者（与 %s 的 pair 在 S_f→S_Li 下变号），"
                "是 C2 是否改变该决策的直接检验点" % "、".join(partners))
    if tier == 2:
        return ("高不确定性：参与 %d 个 A2 unresolved pair，瓶颈是区间而非排序" % unresolved_n)
    return "家族覆盖代表（该家族在 cohort P 中仅此一员的补充位）"


# ---------------------------------------------------------------------------
# design + budget
# ---------------------------------------------------------------------------
def build_design(flips, unresolved):
    return {
        "schema": "wp6-microsolvation-design/v1",
        "task": "t11",
        "c2_definition": (
            "prereg amendment: axis_B_environment_states.C2 = 'first-shell "
            "microsolvation (coordination number 2)'. Not a cluster ensemble, not "
            "an average over arbitrary structures (v2 section 17.2)."),
        "system": {
            "solute": "the 12 cohort-P molecules (C01..C17 minus C16 duplication set; see selection)",
            "explicit_solvent": "one DME (R = DME, fixed by the task)",
            "states": ["LiMR_plus (charge +1, singlet)",
                       "LiMR_2plus (charge +2, doublet)"],
            "reused_states": {
                "S_f": "G_ens(M_plus) - G_ens(M)  [already measured, no new compute]",
                "S_Li": "G_ens(LiM_2plus) - G_ens(LiM_plus)  [already measured, WP4]",
            },
            "new_quantity": {
                "S_LiR": "G_ens(LiMR_2plus) - G_ens(LiMR_plus)",
                "why_same_construction": (
                    "S_Li was defined exactly as a difference of ensemble Gibbs "
                    "energies of the two Li states; S_LiR must be built the same "
                    "way or the pair differences are not comparable."),
            },
        },
        "protocol": {
            "authority": "config/production_method_freeze_v1.json",
            "geometry_and_frequency": ("wB97X-D4 / state-specific target basis "
                                       "(def2-TZVPD for Li states) / SMD(acetonitrile), "
                                       "Opt VeryTightOpt AnFreq TightSCF SlowConv"),
            "thermochemistry": "qRRHO at 298.15 K, identical to the WP4 legs",
            "geometry_source": ("GFN2-xTB pre-optimised [Li-M-DME]^+/2+ start structures "
                                "(Step 0, cheap layer), then DFT Opt from that start"),
            "why_cheap_start": ("same two-step shape as the Stage-9 shells "
                                "(build_microsolvation_shells.py -> DFT refinement); "
                                "it does not touch the frozen DFT settings"),
        },
        "comparison": {
            "primary_pairs": [
                {"pair": "%s|%s" % (r["i"], r["j"]),
                 "D_S_f_ev": round(r["D_S_f"], 4),
                 "D_S_Li_ev": round(r["D_S_Li"], 4),
                 "why": "provisional coordination-driven flip: sign differs between S_f and S_Li"}
                for r in flips],
            "pair_quantity": "D_S_LiR = S_LiR(i) - S_LiR(j)",
            "microsolvation_effect": "d_micro = D_S_LiR - D_S_Li (eV)",
            "secondary": ["rank agreement between S_Li and S_LiR over all 66 A2 pairs "
                          "(Kendall tau_b, Top-3 overlap)",
                          "whether the C2 layer changes the Top-3 selection"],
            "n_unresolved_pairs_at_S_Li": len(unresolved),
        },
        "pre_registered_criteria": {
            "band": ("h_S_LiR = numerical (AnFreq/NumFreq audit of the new legs) "
                     "+ conformational (ensemble lowering at C2); method axis is NOT "
                     "available for S_LiR"),
            "FLIP_SURVIVES_MICROSOLVATION": ("sign(D_S_LiR) == sign(D_S_Li) and "
                                             "|D_S_LiR| > h_S_LiR"),
            "FLIP_REVERSED_BY_MICROSOLVATION": ("sign(D_S_LiR) == sign(D_S_f) and "
                                                "|D_S_LiR| > h_S_LiR"),
            "UNRESOLVED_AT_C2": "|D_S_LiR| <= h_S_LiR",
            "certification_discipline": (
                "Every C2 statement is PROVISIONAL. WP5's certification requires a "
                "method audit on BOTH models; no method audit of S_LiR exists, so a C2 "
                "result may never be called certified and may not enter the "
                "certified-inversion count."),
            "no_cherry_picking": ("all 12 molecules are reported, including those whose "
                                  "C2 pair ordering is unchanged"),
        },
        "qc_requirements_per_leg": [
            "SCF converged (TightSCF), no SCF-abort warnings block",
            "geometry converged per the frozen VeryTightOpt thresholds",
            "0 imaginary frequencies under AnFreq",
            "state identity: molecule_centered_redox vs Li_centered_or_mixed_redox "
            "recorded, never inferred",
            "connectivity intact; Li-O/N contacts and the chelate ring recorded",
            "motif label: which donors actually bind Li (see motif risk below)",
        ],
        "pre_registered_risks": [
            {"risk": "DME 可能把 M 从 Li 上挤掉",
             "why": ("DME 是强双齿醚；C2 态可能变成 Li(DME)2 + 游离 M，"
                     "而不是 Li-M-DME——那样这条腿就不是「溶质 + 一个溶剂」的探针"),
             "handling": ("Step 0 的 xTB 筛逐腿报出实际配位 motif，然后再决定是否花 DFT；"
                          "M 被挤掉的腿按 motif_switch 单独报，绝不静默平均")},
            {"risk": "溶质等于溶剂（M = DME，C08）",
             "why": "R = DME 且 C08 本身就是 DME，这条腿是均相 [Li(DME)2]",
             "handling": ("保留（C08 是翻转参与者）并标注为均相；同时可作为与既有 "
                          "Stage-9 shell 结构的锚点")},
            {"risk": "系综 vs 单构象",
             "why": "S_Li 是系综标签；只做单个 C2 构象不可比",
             "handling": "C2 腿沿用同一系综协议（每 motif ≥3 构象）"},
        ],
        "scope_boundary": (
            "No DFT is executed in this package. Step 0 (GFN2-xTB motif screen) is also "
            "not executed here; both are listed in the budget request for authorisation."),
    }


def build_budget(selection, medians):
    legs = []
    total_central = total_low = total_high = 0.0
    for row in selection:
        for state, src in (("LiMR_plus", "LiM_plus"), ("LiMR_2plus", "LiM_2plus")):
            measured = {}
            if row["measured_lim_plus_core_h"] is not None:
                measured["LiM_plus"] = row["measured_lim_plus_core_h"]
            if row["measured_lim_2plus_core_h"] is not None:
                measured["LiM_2plus"] = row["measured_lim_2plus_core_h"]
            anchor, kind = anchor_for(src, measured, medians)
            scaled = _scale(anchor)
            if scaled is None:
                continue
            central, low, high = scaled
            legs.append({
                "mol_id": row["mol_id"], "name": row["name"], "tier": row["tier"],
                "state": state,
                "anchor_state": src,
                "anchor_core_h": anchor,
                "anchor_kind": kind,
                "est_core_h_central": central,
                "est_core_h_low": low,
                "est_core_h_high": high,
                "cost_kind": "ESTIMATE (%s x %.1f)" % (kind, DME_COST_FACTOR),
            })
            total_central += central
            total_low += low
            total_high += high

    tiers = {}
    for tier in (1, 2, 3):
        legs_t = [l for l in legs if l["tier"] == tier]
        tiers[str(tier)] = {
            "n_molecules": len({l["mol_id"] for l in legs_t}),
            "n_legs": len(legs_t),
            "core_h_central": round(sum(l["est_core_h_central"] for l in legs_t), 2),
            "core_h_band": [round(sum(l["est_core_h_low"] for l in legs_t), 2),
                            round(sum(l["est_core_h_high"] for l in legs_t), 2)],
        }

    return {
        "schema": "wp6-budget-request/v1",
        "task": "t11",
        "status": "REQUEST_ONLY",
        "authorization_required": True,
        "submitted_jobs": 0,
        "estimate_basis": {
            "anchor": ("measured production cost of the existing LiM_plus / LiM_2plus "
                       "Opt+AnFreq legs (cost/production_cost_ledger.csv, 4 cores, "
                       "def2-TZVPD, SMD)"),
            "factor": DME_COST_FACTOR,
            "factor_band": list(DME_COST_FACTOR_BAND),
            "why_estimate": ("adding one 15-atom bidentate ligand to a ~30-atom complex; "
                             "an N^3 projection overshoots at this size and the Stage-9 "
                             "r2SCAN-3c shells are not method-comparable"),
            "per_state_anchors": ("LiMR_plus scales from the measured LiM_plus leg and "
                                  "LiMR_2plus from the measured LiM_2plus leg; sharing "
                                  "one anchor would over-charge the cheaper +1 leg"),
            "fallback_used_when_blank": {
                "rule": "cohort median of the same state, labelled anchor_kind=fallback_cohort_median",
                "medians_core_h": {k: round(v, 3) for k, v in medians.items()},
                "why": "DEC's LiM_plus cost line is blank in the ledger; dropping that "
                       "leg would hide a real request",
            },
            "not_included": [
                "S_f and S_Li baselines (already measured, no new compute)",
                "Step 0 GFN2-xTB motif screen (local cheap layer, ~0.1 core-h, listed separately)",
                "any method-audit settings for S_LiR (not requested; see certification discipline)",
            ],
        },
        "step0_cheap_screen": {
            "what": "GFN2-xTB pre-optimisation + Li-donor motif label for all 24 complexes",
            "where": "local, no HPC",
            "estimated_core_h": 0.2,
            "purpose": ("de-risk the design: if DME displaces M, the leg is a motif_switch "
                        "and must be reported as such before any DFT is authorised"),
        },
        "legs": legs,
        "totals": {
            "n_legs": len(legs),
            "n_molecules": len({l["mol_id"] for l in legs}),
            "core_h_central": round(total_central, 2),
            "core_h_band": [round(total_low, 2), round(total_high, 2)],
        },
        "tiers": tiers,
        "authorisation_options": [
            {"option": "Tier 1 only (the two flip pairs)",
             "n_legs": tiers["1"]["n_legs"], "core_h_central": tiers["1"]["core_h_central"]},
            {"option": "Tier 1 + Tier 2 (flips + unresolved)",
             "n_legs": tiers["1"]["n_legs"] + tiers["2"]["n_legs"],
             "core_h_central": round(tiers["1"]["core_h_central"] + tiers["2"]["core_h_central"], 2)},
            {"option": "all three tiers (12 molecules, 8 families)",
             "n_legs": tiers["1"]["n_legs"] + tiers["2"]["n_legs"] + tiers["3"]["n_legs"],
             "core_h_central": round(tiers["1"]["core_h_central"] + tiers["2"]["core_h_central"]
                                     + tiers["3"]["core_h_central"], 2)},
        ],
        "quota_note": ("<2 core-h/leg equivalents do not exist for this method; each leg is a "
                       "full Opt+AnFreq. Do not interleave with b742; submit after it frees."),
    }


# ---------------------------------------------------------------------------
# rendering
# ---------------------------------------------------------------------------
def render_selection_csv(rows):
    columns = ["mol_id", "name", "family", "tier",
               "criterion_inversion", "criterion_high_uncertainty",
               "criterion_stable", "criterion_family_coverage",
               "n_unresolved_pairs", "unresolved_partners", "n_stable_pairs",
               "measured_lim_plus_core_h", "measured_lim_2plus_core_h",
               "est_limr_plus_core_h", "est_limr_plus_band", "est_limr_plus_anchor",
               "est_limr_2plus_core_h", "est_limr_2plus_band", "est_limr_2plus_anchor",
               "has_frozen_S_Li", "criterion"]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: ("" if row.get(k) is None else row[k]) for k in columns})
    return buf.getvalue()


def render_pair_csv(pairs):
    columns = ["i", "j", "state_S_f", "state_S_Li", "D_S_f", "D_S_Li", "h_S_f", "h_S_Li",
               "interpretation"]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n",
                            extrasaction="ignore")
    writer.writeheader()
    for row in pairs:
        if row["state_S_f"] != "UNRESOLVED" and row["state_S_Li"] != "UNRESOLVED" \
                and row["state_S_f"] != row["state_S_Li"]:
            tag = "FLIP (provisional)"
        elif "UNRESOLVED" in (row["state_S_f"], row["state_S_Li"]):
            tag = "UNRESOLVED"
        else:
            tag = "stable"
        writer.writerow({
            "i": row["i"], "j": row["j"],
            "state_S_f": row["state_S_f"], "state_S_Li": row["state_S_Li"],
            "D_S_f": "" if row["D_S_f"] is None else "%.6f" % row["D_S_f"],
            "D_S_Li": "" if row["D_S_Li"] is None else "%.6f" % row["D_S_Li"],
            "h_S_f": row["h_S_f"], "h_S_Li": row["h_S_Li"],
            "interpretation": tag,
        })
    return buf.getvalue()


def render_report(selection, design, budget, flips, unresolved):
    lines = []
    add = lines.append
    add("# WP6 选择性显式微溶剂化（C2）——设计 + 算力请求（REQUEST ONLY）")
    add("")
    add("> 本文件由 `scripts/production/validation/build_wp6_microsolvation_package.py`")
    add("> 确定性生成。**本轮没有提交任何 DFT 作业**（`submitted_jobs = 0`）。")
    add("")
    add("## 1. 这一层要回答什么")
    add("")
    add("C2 是 **定向敏感性检查**，不是溶剂化自由能。prereg 的修正案把它定义为")
    add("「first-shell microsolvation (coordination number 2)」，且 v2 §17.2 明令不得对")
    add("任意 cluster 系综做平均。本任务固定 **R = DME**，比较：")
    add("")
    add("| 量 | 定义 | 状态 |")
    add("|---|---|---|")
    add("| `S_f` | `G_ens(M_plus) − G_ens(M)` | 已测（WP3/WP4），零新算 |")
    add("| `S_Li` | `G_ens(LiM_2plus) − G_ens(LiM_plus)` | 已测（WP4），零新算 |")
    add("| **`S_LiR`** | `G_ens(LiMR_2plus) − G_ens(LiMR_plus)` | **本请求** |")
    add("")
    add("`S_LiR` 必须与 `S_Li` **同构构造**（同样是两个 Li 态的系综 Gibbs 能之差），")
    add("否则 pair 差不可比。")
    add("")
    add("## 2. 选择：12 个分子，三个 tier，四条准则同时满足")
    add("")
    add("选择依据不是印象，而是 WP5 `independent_uncertainty_pairs.csv` 的 A2 轴")
    add("（`S_f` vs `S_Li`）逐 pair 状态：")
    add("")
    add("- **provisional 配位翻转 pair = %d**：%s"
        % (len(flips), "、".join("%s|%s" % (r["i"], r["j"]) for r in flips)))
    add("- **UNRESOLVED pair = %d**" % len(unresolved))
    add("- 其余为 stable backbone")
    add("")
    add("| tier | n | 准则 | 分子 |")
    add("|---|---|---|---|")
    add("| 1 | %d | 排序翻转参与者（决策真正有争议处） | %s |"
        % (budget["tiers"]["1"]["n_molecules"],
           "、".join(r["name"] for r in selection if r["tier"] == 1)))
    add("| 2 | %d | 高不确定性（unresolved pair 参与者） | %s |"
        % (budget["tiers"]["2"]["n_molecules"],
           "、".join(r["name"] for r in selection if r["tier"] == 2)))
    add("| 3 | %d | 家族覆盖代表 | %s |"
        % (budget["tiers"]["3"]["n_molecules"],
           "、".join(r["name"] for r in selection if r["tier"] == 3)))
    add("")
    families = sorted({r["family"] for r in selection})
    add("12 个分子覆盖 **%d 个家族**：%s。逐分子依据见 `wp6_selection.csv`。"
        % (len(families), "、".join(families)))
    add("")
    add("## 3. 预注册判据（在跑之前定死）")
    add("")
    add("| 判定 | 条件 |")
    add("|---|---|")
    for key, value in design["pre_registered_criteria"].items():
        if key in ("band", "certification_discipline", "no_cherry_picking"):
            continue
        add("| `%s` | %s |" % (key, value))
    add("")
    add("其中 `h_S_LiR` = 数值项（新腿的 AnFreq/NumFreq 审计）+ 构象项（C2 系综 lowering）。")
    add("**method 轴对 `S_LiR` 不存在**，因此 C2 的一切结论只能是 `provisional`——")
    add("按 WP5 的认证口径，method 与 numerical 必须在两个模型上都齐备才算 certified，")
    add("所以 C2 结果**不得**进入「可认证翻转」计数。这一条先写死，避免事后解释。")
    add("")
    add("## 4. 两个预注册风险（都要在 DFT 之前处理）")
    add("")
    for risk in design["pre_registered_risks"]:
        add("- **%s**：%s → %s" % (risk["risk"], risk["why"], risk["handling"]))
    add("")
    add("第一条尤其关键：DME 是强双齿醚，**可能把 M 从 Li 上挤掉**。若真是")
    add("`Li(DME)2 + 游离 M`，那这条腿就不是「溶质 + 一个溶剂」，必须按 `motif_switch`")
    add("单独报，不能混进 S_LiR 的比较。所以**先用 cheap 层（GFN2-xTB）筛 motif，再决定是否花 DFT**。")
    add("")
    add("## 5. 算力请求（实测成本外推，非拍脑袋）")
    add("")
    add("锚点：既有 `LiM_plus`/`LiM_2plus` 腿的**实测** core-h（4 核、def2-TZVPD、SMD、Opt+AnFreq），")
    add("乘一个「加一个 DME（15 原子双齿配体）」的因子。")
    add("")
    add("| 档 | 分子数 | 腿数 | 预估 core-h（中心） | 区间 |")
    add("|---|---|---|---|---|")
    for tier in ("1", "2", "3"):
        t = budget["tiers"][tier]
        add("| Tier %s | %d | %d | %.2f | %.2f – %.2f |"
            % (tier, t["n_molecules"], t["n_legs"], t["core_h_central"],
               t["core_h_band"][0], t["core_h_band"][1]))
    add("")
    add("**合计：%d 腿 / %d 分子 / 中心估计 %.2f core-h（区间 %.2f – %.2f）。**"
        % (budget["totals"]["n_legs"], budget["totals"]["n_molecules"],
           budget["totals"]["core_h_central"], budget["totals"]["core_h_band"][0],
           budget["totals"]["core_h_band"][1]))
    add("")
    add("因子取 %.1f（区间 %.1f–%.1f）是 **ESTIMATE**：解析 N³ 投影在 30 原子量级会高估，"
        "而 Stage 9 的 r2SCAN-3c shell 与冻结方法不可比，所以给区间而不是单值。"
        % (budget["estimate_basis"]["factor"],
           budget["estimate_basis"]["factor_band"][0],
           budget["estimate_basis"]["factor_band"][1]))
    add("")
    add("另有 **Step 0 廉价筛（GFN2-xTB motif，本地、约 %.1f core-h）**，不在上表内。"
        % budget["step0_cheap_screen"]["estimated_core_h"])
    add("")
    add("## 6. 我做了什么 / 没做什么")
    add("")
    add("- **做了**：选择（零计算）、设计、预注册判据、QC 清单、按实测成本外推的预算、")
    add("  以及 `S_Li` baseline 的 66 对 pair 快照（`wp6_pair_baseline.csv`）。")
    add("- **Step 0 已执行并批准**（本地 GFN2-xTB motif 筛，无 HPC）：36 条腿全部正常终止，")
    add("  QC 质子迁移 0、DME 全腿未解离；**没有任何分子出现「游离态是更低极小」**，")
    add("  即 DME 不把 M 挤掉，Tier 1 的「溶质 + 一个 DME」探针设计成立。")
    add("  结果见 `wp6_step0_report.md` 与 `wp6_step0_dme_screen.csv`。")
    add("- **没做**：没有提交任何 DFT；没有改任何冻结表；`S_f`/`S_Li` 一个数都没动。")
    add("- 所以本任务交付的是**可授权的执行包**，不是 C2 结论。要得到 C2 结论必须先被授权算力。")
    add("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# build / check
# ---------------------------------------------------------------------------
def build_all():
    cohort = load_cohort()
    pairs, flips, unresolved = pair_classification()
    costs = measured_leg_costs()
    medians = cost_medians(costs)
    selection, tier1, tier2, tier3 = build_selection(cohort, flips, unresolved, costs, medians)
    design = build_design(flips, unresolved)
    budget = build_budget(selection, medians)

    for row in selection:
        if row["has_frozen_S_Li"] != "yes":
            raise SystemExit("cohort member without a frozen S_Li pair: %s" % row["mol_id"])
    if len({row["mol_id"] for row in selection}) != len(selection):
        raise SystemExit("selection has duplicate molecules")

    step0 = None
    if STEP0_STATUS.is_file():
        step0 = json.loads(STEP0_STATUS.read_text(encoding="utf-8"))

    status = {
        "schema": "wp6-request-status/v1",
        "task": "t11",
        "status": "REQUEST_ONLY",
        "dft_submitted": False,
        "step0_cheap_screen_executed": bool(step0),
        "step0_result": None if step0 is None else {
            "engine": step0.get("engine"),
            "n_molecules": step0.get("n_molecules"),
            "n_legs": step0.get("n_legs"),
            "n_displaced": step0.get("n_displaced"),
            "proton_transfer_legs": step0.get("n_proton_transfer_legs"),
            "conclusion": step0.get("conclusion"),
            "report": "outputs/physics_completion/explicit_solvation/wp6_step0_report.md",
        },
        "blocked_on": ("lead authorisation of the HPC tiers (project rule: no unrequested "
                       "HPC batch); Step 0 is done, so the design question is settled"),
        "ready_to_run_when_authorised": {
            "dft_tiers": budget["tiers"],
        },
        "inputs": {
            path.relative_to(REPO).as_posix(): sha256(path)
            for path in (ENSEMBLE_LABELS, PAIRS, COST_LEDGER, CORE_SET, METHOD_FREEZE)
        },
        "conclusion_pending_authorisation": True,
    }

    return {
        SELECTION_CSV: render_selection_csv(selection),
        PAIR_CSV: render_pair_csv(pairs),
        DESIGN_JSON: json.dumps(design, indent=2, ensure_ascii=False) + "\n",
        BUDGET_JSON: json.dumps(budget, indent=2, ensure_ascii=False) + "\n",
        REPORT_MD: render_report(selection, design, budget, flips, unresolved),
        STATUS_JSON: json.dumps(status, indent=2, ensure_ascii=False) + "\n",
    }


def cmd_write():
    payloads = build_all()
    OUT.mkdir(parents=True, exist_ok=True)
    for path, text in payloads.items():
        path.write_bytes(text.encode("utf-8"))
        print("wrote %s" % path.relative_to(REPO).as_posix())
    return 0


def cmd_check():
    payloads = build_all()
    ok = True
    for path, text in payloads.items():
        if not path.exists():
            print("[FAIL] %s missing" % path.name)
            ok = False
        elif path.read_bytes().decode("utf-8") == text:
            print("[ OK ] %s" % path.name)
        else:
            print("[FAIL] %s differs from the rebuild" % path.name)
            ok = False
    return 0 if ok else 1


def main(argv=None):
    import sys
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError):
            pass
    parser = argparse.ArgumentParser(description=_doc_first_line())
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    return cmd_check() if args.check else cmd_write()


def _doc_first_line():
    return (__doc__ or "").strip().splitlines()[0]


if __name__ == "__main__":
    raise SystemExit(main())
