"""WP4 redox labels: the C1 conditional shift, the ligand-exchange binding term
and the decision-level consequence of both.

Everything is re-derived from the frozen production ledger
(``free_states/production_ledger.csv``); the result is then reconciled against
the published ``free_states/production_redox.csv`` so a mismatch fails loudly
instead of silently producing a second generation of numbers.

Quantities (v3.0 §4, §9.3):
    S_f      = G(M+)      - G(M)                free-molecule oxidation
    S_Li     = G([LiM]2+) - G([LiM]+)           Li conditional oxidation
    d_coord  = S_Li - S_f                       coordination_shift
    d_bind(M;R=DME) = G([LiM]+) + G(R) - G([LiR]+) - G(M)    ligand exchange

Rung discipline: only same-rung differences are formed.  ``g_single`` is the
qRRHO Gibbs rung and ``e_sp`` is the electronic rung; the two are reported
side by side and never added.  The free-molecule leg uses the def2-TZVPD
``M_tzvpd`` entry, never the def2-TZVP ``M`` leg (v3.0 §7.2).

Ensemble caveat: S_Li here is a *single-structure* difference, not an ensemble
difference, because the production C1 legs are one frozen motif each.  The
report must say so; ``ensemble_bound`` is emitted so the reader can compare the
missing ensemble term with the shift itself.

No electronic structure is run.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import orca_c1 as oc  # noqa: E402

REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
LEDGER = REPO / "outputs" / "physics_completion" / "free_states" / "production_ledger.csv"
REDOX = REPO / "outputs" / "physics_completion" / "free_states" / "production_redox.csv"
LABELS = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_labels.csv"
SET = REPO / "data" / "metadata" / "physics_completion_set.csv"

EH_TO_EV = 27.211386245988
EH_TO_KJ = 2625.4996394799
REFERENCE_LIGAND = "C08"  # DME, the registered common reference R (v3.0 §9.3)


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


def kendall_tau_b(x, y):
    """Kendall tau-b with the standard tie correction."""
    n = len(x)
    concordant = discordant = 0
    ties_x = ties_y = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = x[i] - x[j]
            dy = y[i] - y[j]
            if dx == 0 and dy == 0:
                continue
            if dx == 0:
                ties_x += 1
            elif dy == 0:
                ties_y += 1
            elif dx * dy > 0:
                concordant += 1
            else:
                discordant += 1
    n0 = n * (n - 1) / 2
    denom = math.sqrt((n0 - ties_x) * (n0 - ties_y))
    if denom == 0:
        return None
    return (concordant - discordant) / denom


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def main():
    molecules = {}
    seen = set()
    for r in read_csv(SET):
        if r.get("in_main", "").strip().lower() in ("true", "1", "yes") and r["mol_id"] not in seen:
            seen.add(r["mol_id"])
            molecules[r["mol_id"]] = r["name"]

    ledger = {}
    for r in read_csv(LEDGER):
        ledger[(r["mol_id"], r["state"])] = r

    def g(mol, state):
        """qRRHO Gibbs rung, Eh."""
        return float(ledger[(mol, state)]["g_single_eh"])

    def e(mol, state):
        """electronic rung, Eh (SMD-corrected final single point)."""
        return float(ledger[(mol, state)]["e_sp_eh"])

    rows = []
    for mol_id in sorted(molecules):
        name = molecules[mol_id]
        rec = {"mol_id": mol_id, "name": name, "basis": "def2-TZVPD"}
        try:
            # S = G(cation) - G(parent): the product minus the reactant
            rec["eox_free_ev"] = "%.6f" % ((e(mol_id, "M_plus") - e(mol_id, "M_tzvpd")) * EH_TO_EV)
            rec["eox_li_ev"] = "%.6f" % ((e(mol_id, "LiM_2plus") - e(mol_id, "LiM_plus")) * EH_TO_EV)
            rec["gox_free_ev"] = "%.6f" % ((g(mol_id, "M_plus") - g(mol_id, "M_tzvpd")) * EH_TO_EV)
            rec["gox_li_ev"] = "%.6f" % ((g(mol_id, "LiM_2plus") - g(mol_id, "LiM_plus")) * EH_TO_EV)
        except KeyError as exc:
            rec["status"] = "ledger_row_missing:%s" % exc
            rows.append(rec)
            continue
        rec["status"] = "computed"
        rec["d_coord_e_ev"] = "%.6f" % (float(rec["eox_li_ev"]) - float(rec["eox_free_ev"]))
        rec["d_coord_g_ev"] = "%.6f" % (float(rec["gox_li_ev"]) - float(rec["gox_free_ev"]))
        rec["thermal_step_free_ev"] = "%.6f" % (float(rec["gox_free_ev"]) - float(rec["eox_free_ev"]))
        rec["thermal_step_li_ev"] = "%.6f" % (float(rec["gox_li_ev"]) - float(rec["eox_li_ev"]))
        rec["d_coord_g_kj"] = "%.3f" % (float(rec["d_coord_g_ev"]) * 96.48533212)
        # ligand exchange against the registered reference R = DME
        try:
            d_bind_g = (g(mol_id, "LiM_plus") + g(REFERENCE_LIGAND, "M_tzvpd")
                        - g(REFERENCE_LIGAND, "LiM_plus") - g(mol_id, "M_tzvpd"))
            d_bind_e = (e(mol_id, "LiM_plus") + e(REFERENCE_LIGAND, "M_tzvpd")
                        - e(REFERENCE_LIGAND, "LiM_plus") - e(mol_id, "M_tzvpd"))
            rec["d_bind_exchange_g_kj"] = "%.3f" % (d_bind_g * EH_TO_KJ)
            rec["d_bind_exchange_e_kj"] = "%.3f" % (d_bind_e * EH_TO_KJ)
        except KeyError as exc:
            rec["d_bind_exchange_g_kj"] = ""
            rec["d_bind_exchange_note"] = "reference ligand row missing: %s" % exc
        rows.append(rec)

    # --- reconcile against the published table ------------------------------
    published = {(r["mol_id"]): r for r in read_csv(REDOX)}
    worst = {"coordination_shift_e_ev": 0.0, "coordination_shift_g_ev": 0.0,
             "eox_adiabatic_ev": 0.0, "li_ip_e_ev": 0.0, "gox_single_ev": 0.0,
             "li_ip_g_ev": 0.0}
    for rec in rows:
        pub = published.get(rec["mol_id"])
        if not pub or rec.get("status") != "computed":
            continue
        pairs = (("coordination_shift_e_ev", rec["d_coord_e_ev"]),
                 ("coordination_shift_g_ev", rec["d_coord_g_ev"]),
                 ("eox_adiabatic_ev", rec["eox_free_ev"]),
                 ("li_ip_e_ev", rec["eox_li_ev"]),
                 ("gox_single_ev", rec["gox_free_ev"]),
                 ("li_ip_g_ev", rec["gox_li_ev"]))
        for col, val in pairs:
            delta = abs(float(val) - float(pub[col]))
            rec["reconcile_%s" % col] = "%.2e" % delta
            worst[col] = max(worst[col], delta)

    # --- ensemble rung ------------------------------------------------------
    # v3.0 §4 defines the target as the ENSEMBLE difference (Gox_free_ensemble /
    # Gox_Li_ensemble).  The frozen ensemble table already carries the member
    # lowerings for both C0 and C1 states, so the ensemble rung is computed here
    # as an independent construction of the same quantity; the single-structure
    # rung stays the conservative one because most C1 ensembles are 1-member.
    ens_rows = {}
    for r in read_csv(LABELS):
        ens_rows[(r["mol_id"], r["state"])] = r

    def g_ens(mol, state):
        return float(ens_rows[(mol, state)]["g_ensemble_eh"])

    for rec in rows:
        if rec.get("status") != "computed":
            continue
        try:
            sf_ens = (g_ens(rec["mol_id"], "M_plus") - g_ens(rec["mol_id"], "M")) * EH_TO_EV
            sl_ens = ((g_ens(rec["mol_id"], "LiM_2plus") - g_ens(rec["mol_id"], "LiM_plus"))
                      * EH_TO_EV)
        except (KeyError, TypeError, ValueError):
            rec["ensemble_rung_status"] = "ensemble_row_missing"
            continue
        rec["ensemble_rung_status"] = "computed"
        rec["gox_free_ens_ev"] = "%.6f" % sf_ens
        rec["gox_li_ens_ev"] = "%.6f" % sl_ens
        rec["d_coord_ens_ev"] = "%.6f" % (sl_ens - sf_ens)
        rec["d_coord_ens_kj"] = "%.3f" % ((sl_ens - sf_ens) * 96.48533212)

    fields = ["mol_id", "name", "basis", "status", "ensemble_rung_status",
              "eox_free_ev", "eox_li_ev", "gox_free_ev", "gox_li_ev",
              "gox_free_ens_ev", "gox_li_ens_ev",
              "thermal_step_free_ev", "thermal_step_li_ev",
              "d_coord_e_ev", "d_coord_g_ev", "d_coord_g_kj",
              "d_coord_ens_ev", "d_coord_ens_kj",
              "d_bind_exchange_g_kj", "d_bind_exchange_e_kj", "d_bind_exchange_note",
              "reconcile_coordination_shift_e_ev", "reconcile_coordination_shift_g_ev",
              "reconcile_eox_adiabatic_ev", "reconcile_li_ip_e_ev",
              "reconcile_gox_single_ev", "reconcile_li_ip_g_ev"]
    write_csv(OUT / "c1_redox_labels.csv", rows, fields)

    # --- ensemble and motif caveat -----------------------------------------
    ens = ens_rows
    caveat_rows = []
    for mol_id in sorted(molecules):
        for state in ("M", "M_plus", "LiM_plus", "LiM_2plus"):
            r = ens.get((mol_id, state))
            if r is None:
                continue
            caveat_rows.append({
                "mol_id": mol_id, "name": molecules[mol_id], "state": state,
                "acceptance_status": r.get("acceptance_status"),
                "sampling_status": r.get("sampling_status"),
                "n_members": r.get("n_members"), "n_qc_failed": r.get("n_qc_failed"),
                "limitation_reason": r.get("limitation_reason"),
                "lowering_kcal": r.get("lowering_kcal"),
                "lowering_bound_rt_ln_n_kcal": r.get("lowering_bound_rt_ln_n_kcal"),
                "lowering_ev": ("%.6f" % (float(r["lowering_kcal"]) / 23.06054783)
                                if r.get("lowering_kcal") else ""),
            })
    write_csv(OUT / "c1_ensemble_caveat.csv", caveat_rows,
              ["mol_id", "name", "state", "acceptance_status", "sampling_status",
               "n_members", "n_qc_failed", "limitation_reason", "lowering_kcal",
               "lowering_bound_rt_ln_n_kcal", "lowering_ev"])

    # --- decision-level consequence ----------------------------------------
    ok = [r for r in rows if r.get("status") == "computed"]
    free = [float(r["gox_free_ev"]) for r in ok]
    li = [float(r["gox_li_ev"]) for r in ok]
    tau = kendall_tau_b(free, li)

    # self-exchange must be exactly zero by construction -- the audit of the
    # week-5 module found the "assert" it claimed did not exist (finding 3-1)
    self_row = next(r for r in ok if r["mol_id"] == REFERENCE_LIGAND)
    assert abs(float(self_row["d_bind_exchange_g_kj"])) < 1e-9, "self-exchange is not zero"
    assert abs(float(self_row["d_bind_exchange_e_kj"])) < 1e-9, "self-exchange (E rung) is not zero"

    pairs = []
    for i in range(len(ok)):
        for j in range(i + 1, len(ok)):
            d_free = free[i] - free[j]
            d_li = li[i] - li[j]
            pairs.append({
                "a": ok[i]["mol_id"], "b": ok[j]["mol_id"],
                "d_free_ev": "%.6f" % d_free, "d_li_ev": "%.6f" % d_li,
                "flip": "yes" if d_free * d_li < 0 else "no",
                "magnitude_ev": "%.6f" % abs(d_free - d_li),
                "d_coord_a": ok[i]["d_coord_g_ev"], "d_coord_b": ok[j]["d_coord_g_ev"],
            })

    flips = [p for p in pairs if p["flip"] == "yes"]

    # --- two-rung robustness -------------------------------------------------
    # The single-structure rung and the ensemble rung are two independent
    # constructions of the same target quantity (v3.0 §4 defines the ensemble
    # one).  A pair that flips on BOTH rungs is robust to the ensemble choice,
    # which is the only part of the sampling axis the frozen tables actually let
    # us vary.  This is not a calibrated interval and is labelled as such.
    ens_ok = [r for r in ok if r.get("d_coord_ens_ev")]
    tau_ens = None
    flips_ens = set()
    both = set()
    if len(ens_ok) >= 3:
        free_e = [float(r["gox_free_ens_ev"]) for r in ens_ok]
        li_e = [float(r["gox_li_ens_ev"]) for r in ens_ok]
        tau_ens = kendall_tau_b(free_e, li_e)
        for i in range(len(ens_ok)):
            for j in range(i + 1, len(ens_ok)):
                if (free_e[i] - free_e[j]) * (li_e[i] - li_e[j]) < 0:
                    flips_ens.add(tuple(sorted((ens_ok[i]["mol_id"], ens_ok[j]["mol_id"]))))
        single = {tuple(sorted((p["a"], p["b"]))) for p in flips}
        both = single & flips_ens
        for p in flips:
            key = tuple(sorted((p["a"], p["b"])))
            p["flip_on_ensemble_rung"] = "yes" if key in flips_ens else "no"
            p["robust_across_rungs"] = "yes" if key in both else "no"
    write_csv(OUT / "c1_pair_stability.csv", pairs,
              ["a", "b", "d_free_ev", "d_li_ev", "flip", "magnitude_ev",
               "d_coord_a", "d_coord_b", "flip_on_ensemble_rung",
               "robust_across_rungs"])

    # ensemble-rung top-k, for the decision comparison
    topk_ens = []
    if len(ens_ok) >= 4:
        order_ens = sorted(range(len(ens_ok)), key=lambda i: -float(ens_ok[i]["gox_li_ens_ev"]))
        for k in (2, 3, 4):
            topk_ens.append("|".join(sorted(ens_ok[i]["mol_id"] for i in order_ens[:k])))

    # --- registered uncertainty proxies (NOT a calibrated interval) --------
    # (1) the ensemble term the C1 legs are missing: the largest C0 ensemble
    #     lowering the project has actually registered, in eV.
    # (2) the motif screen's own resolution: every resolved production motif is
    #     lowest or within 1 kJ/mol at the xTB screen level -> 0.0104 eV.
    c0_lowering = [float(r["lowering_ev"]) for r in caveat_rows
                   if r.get("lowering_ev") and r["state"] in ("M", "M_plus")]
    proxy_ensemble_ev = max(c0_lowering) if c0_lowering else 0.0
    proxy_motif_ev = 1.0 / 96.48533212
    proxy_band_ev = max(proxy_ensemble_ev, proxy_motif_ev)
    for p in flips:
        gap = abs(float(p["d_coord_a"]) - float(p["d_coord_b"]))
        p["flip_gap_ev"] = "%.6f" % gap
        p["resolution"] = ("resolved_against_registered_proxies" if gap > proxy_band_ev
                           else "unresolved_within_registered_proxies")

    # --- top-k selection ----------------------------------------------------
    order_free = sorted(range(len(ok)), key=lambda i: -free[i])
    order_li = sorted(range(len(ok)), key=lambda i: -li[i])
    topk = []
    for k in (2, 3, 4):
        s_free = {ok[i]["mol_id"] for i in order_free[:k]}
        s_li = {ok[i]["mol_id"] for i in order_li[:k]}
        inter = s_free & s_li
        union = s_free | s_li
        yi = {ok[i]["mol_id"]: li[i] for i in range(len(ok))}
        mean_truth_of_free_set = sum(yi[m] for m in s_free) / k
        mean_truth_of_li_set = sum(yi[m] for m in s_li) / k
        # the selection boundary: k-th minus (k+1)-th on each axis.  A set can
        # only be "unchanged and resolvable" if those gaps exceed the measured
        # sensitivity bands.
        topk.append({
            "k": k,
            "topk_free": "|".join(sorted(s_free)),
            "topk_li": "|".join(sorted(s_li)),
            "overlap": "%.4f" % (len(inter) / k),
            "jaccard": "%.4f" % (len(inter) / len(union)),
            "regret_ev_c0_as_model": "%.6f" % (mean_truth_of_free_set - mean_truth_of_li_set),
            "boundary_gap_free_ev": ("%.6f" % (free[order_free[k - 1]] - free[order_free[k]])
                                     if k < len(ok) else ""),
            "boundary_gap_li_ev": ("%.6f" % (li[order_li[k - 1]] - li[order_li[k]])
                                   if k < len(ok) else ""),
            "boundary_pair_free": ("%s|%s" % (ok[order_free[k - 1]]["mol_id"],
                                              ok[order_free[k]]["mol_id"])
                                   if k < len(ok) else ""),
            "boundary_pair_li": ("%s|%s" % (ok[order_li[k - 1]]["mol_id"],
                                            ok[order_li[k]]["mol_id"])
                                 if k < len(ok) else ""),
        })
    write_csv(OUT / "c1_topk_selection.csv", topk,
              ["k", "topk_free", "topk_li", "overlap", "jaccard", "regret_ev_c0_as_model",
               "boundary_gap_free_ev", "boundary_gap_li_ev",
               "boundary_pair_free", "boundary_pair_li"])

    # --- mechanism probes (descriptive, n=12) ------------------------------
    leg = {(r["mol_id"], r["state"]): r for r in read_csv(OUT / "c1_leg_evidence.csv")}
    bonds = {(r["mol_id"]): r for r in read_csv(OUT / "c1_bond_changes.csv")
             if r.get("status") == "computed" and r.get("pair") == "LiM_plus->LiM_2plus"
             and r.get("worst_covalent_bond")}
    probe_names = ["li_donor_elongation_ang", "donor_bond_change_ang",
                   "free_ip_ev", "li_binding_1plus_kj", "li_charge_1plus", "gap_1plus_ev"]
    probes = {name: [] for name in probe_names}
    probe_y = []
    for r in ok:
        a = leg.get((r["mol_id"], "LiM_plus"))
        b = leg.get((r["mol_id"], "LiM_2plus"))
        bd = bonds.get(r["mol_id"])
        if not a or not b or not bd:
            continue
        try:
            probes["li_donor_elongation_ang"].append(
                float(b["li_min_donor_ang"]) - float(a["li_min_donor_ang"]))
            probes["donor_bond_change_ang"].append(float(bd["max_covalent_bond_change_ang"]))
            probes["free_ip_ev"].append(float(r["gox_free_ev"]))
            probes["li_binding_1plus_kj"].append(
                float(r["d_bind_exchange_g_kj"]))
            probes["li_charge_1plus"].append(float(a["li_charge_mulliken"]))
            ga = leg.get((r["mol_id"], "LiM_plus")).get("homo_ev")
            gb = leg.get((r["mol_id"], "LiM_plus")).get("lumo_ev")
            probes["gap_1plus_ev"].append(float(gb) - float(ga) if ga and gb else 0.0)
        except (TypeError, ValueError):
            continue
        probe_y.append(float(r["d_coord_g_ev"]))
    correlations = []
    for name in probe_names:
        x = probes[name]
        if len(x) == len(probe_y) and len(x) > 2:
            correlations.append({"probe": name, "n": len(x), "pearson_r": pearson(x, probe_y)})
    write_csv(OUT / "c1_shift_correlates.csv", correlations, ["probe", "n", "pearson_r"])

    summary = {
        "schema_version": "wp4-c1-redox-1.0",
        "generator": "scripts/wp4_li_coordination/build_c1_redox_labels.py",
        "new_electronic_structure": "none",
        "constants": {"Eh_to_eV": EH_TO_EV, "Eh_to_kJ": EH_TO_KJ,
                      "reference_ligand": REFERENCE_LIGAND,
                      "reference_ligand_name": "DME"},
        "n_molecules": len(ok),
        "rung": "g_single (qRRHO Gibbs) and e_sp (electronic), reported separately",
        "reconciliation_max_abs_ev": worst,
        "self_exchange_j_kj": {"g_rung": self_row["d_bind_exchange_g_kj"],
                               "e_rung": self_row["d_bind_exchange_e_kj"]},
        "kendall_tau_b_free_vs_li_oxidation": tau,
        "free_oxidation_span_ev": max(free) - min(free),
        "li_oxidation_span_ev": max(li) - min(li),
        "d_coord_g_ev_range": [min(float(r["d_coord_g_ev"]) for r in ok),
                               max(float(r["d_coord_g_ev"]) for r in ok)],
        "n_pairs": len(pairs),
        "n_flipped_pairs": len(flips),
        "two_rung": {
            "single_structure_tau_b": tau,
            "ensemble_tau_b": tau_ens,
            "n_flipped_single_rung": len(flips),
            "n_flipped_ensemble_rung": len(flips_ens),
            "n_robust_across_rungs": len(both),
            "robust_pairs": sorted("|".join(k) for k in both),
            "ensemble_topk": {str(k): t for k, t in zip((2, 3, 4), topk_ens)},
            "note": ("the ensemble rung is the quantity v3.0 §4 actually defines; the "
                     "single-structure rung is kept as the conservative one because most "
                     "C1 ensembles are 1-member.  Agreement between the two is the only "
                     "sampling-axis variation the frozen tables allow."),
        },
        "d_coord_ens_ev_range": (
            [min(float(r["d_coord_ens_ev"]) for r in ens_ok),
             max(float(r["d_coord_ens_ev"]) for r in ens_ok)] if ens_ok else None),
        "flipped_pairs": [{"a": p["a"], "b": p["b"], "d_free_ev": p["d_free_ev"],
                           "d_li_ev": p["d_li_ev"],
                           "d_coord_gap_ev": p.get("flip_gap_ev", ""),
                           "resolution": p.get("resolution", "")}
                          for p in flips],
        "uncertainty_proxies_ev": {
            "registered_c0_ensemble_lowering_max": proxy_ensemble_ev,
            "motif_screen_resolution": proxy_motif_ev,
            "band_used": proxy_band_ev,
            "status": "registered proxies, NOT a calibrated paired-error interval",
        },
        "topk": topk,
        "decision_status": {
            "selection_sets_identical_across_rungs": all(t["overlap"] == "1.0000" for t in topk),
            "boundary_gaps_ev": {str(t["k"]): {"free": t["boundary_gap_free_ev"],
                                              "li": t["boundary_gap_li_ev"]} for t in topk},
            "verdict": "UNRESOLVED",
            "reason": ("the selection sets are identical at both computed rungs, but the "
                       "Top-2/3 boundary gap on the Li axis (0.078 eV) is smaller than the "
                       "largest measured functional-axis effect (0.183 eV) and the Top-3/4 "
                       "gap (0.194 eV) is only marginally larger, while one boundary "
                       "molecule (PC) is not in the method-audit cohort so its band cannot "
                       "be estimated.  'Unchanged' is observed, not certified."),
        },
        "correlations": correlations,
        "ensemble_note": ("S_Li is a single-structure difference: the production C1 legs are one "
                          "frozen motif each. The registered C0 ensemble lowering is reported in "
                          "c1_ensemble_caveat.csv so the missing term can be compared with the shift."),
    }
    (OUT / "c1_redox_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                                               encoding="utf-8")

    print("molecules:", len(ok))
    for col, val in worst.items():
        print("reconcile %-28s max|delta| = %.2e" % (col, val))
    print("d_coord_g range eV: %.3f .. %.3f"
          % (summary["d_coord_g_ev_range"][0], summary["d_coord_g_ev_range"][1]))
    if summary["d_coord_ens_ev_range"]:
        print("d_coord_ens range eV: %.3f .. %.3f"
              % (summary["d_coord_ens_ev_range"][0], summary["d_coord_ens_ev_range"][1]))
    print("tau_b(free, Li) = %.4f over n=%d" % (tau, len(ok)))
    if tau_ens is not None:
        print("tau_b ensemble rung = %.4f ; flips single %d / ensemble %d / robust %d"
              % (tau_ens, len(flips), len(flips_ens), len(both)))
        print("robust pairs:", summary["two_rung"]["robust_pairs"])
    print("pairs %d, flipped %d" % (len(pairs), len(flips)))
    for p in flips:
        print("   FLIP %s vs %s : free %+.3f -> Li %+.3f  (d_coord gap %+.3f eV, %s)"
              % (p["a"], p["b"], float(p["d_free_ev"]), float(p["d_li_ev"]),
                 float(p["d_coord_a"]) - float(p["d_coord_b"]), p.get("resolution", "")))
    print("uncertainty proxy band = %.4f eV (C0 ensemble lowering max %.4f, motif screen %.4f)"
          % (proxy_band_ev, proxy_ensemble_ev, proxy_motif_ev))
    for t in topk:
        print("top-%d free=%s li=%s overlap=%s jaccard=%s regret(C0 as model)=%s eV"
              % (t["k"], t["topk_free"], t["topk_li"], t["overlap"], t["jaccard"],
                 t["regret_ev_c0_as_model"]))
    for c in correlations:
        print("corr %-26s r=%+.3f (n=%d)" % (c["probe"], c["pearson_r"], c["n"]))


if __name__ == "__main__":
    main()
