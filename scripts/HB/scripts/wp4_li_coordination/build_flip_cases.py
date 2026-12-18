"""WP4 addendum: the two coordination-induced inversions as mandatory cases.

Lead scope addition to t9 (2026-11-26): WP5's A2 axis found exactly two
coordination-induced rank inversions among its 66 pairs -- DEC|SL and DME|DOL --
and both must be carried as WP4 cases with (a) the production labels and the
state-identity classification of both Li states of their four molecules,
(b) an explicit attribution of each inversion to an electronic-identity change
or to a coordination-structure change, and (c) a priced, pre-registered
certification manifest that is NOT submitted without approval.

Cohort discipline (Lead instruction): the 12 molecules and 66 pairs used here are
**cohort P** (contains DEC, not SN) -- the same cohort as WP5's A2 axis.  They are
NOT cohort R (contains SN, not DEC).  Every count that says "66 pair" in this
deliverable means cohort P.

Nothing here runs electronic structure.  The manifest is a REQUEST.

Outputs (outputs/physics_completion/li_coordination/):
  flip_case_four_molecules.csv
  flip_case_pair_decomposition.csv
  flip_case_attribution.csv
  flip_certification_manifest.csv
  flip_certification_manifest.json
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
METHOD = REPO / "outputs" / "physics_completion" / "method_audit"
RECHECK = REPO / "outputs" / "physics_completion" / "pair_evidence" / "targeted_recheck"
COHORT_P = ("C03", "C14", "C08", "C09")  # DEC, SL, DME, DOL
CASE_PAIRS = (("C03", "C14", "DEC|SL"), ("C08", "C09", "DME|DOL"))
SECOND_SETTING = "S4"          # PBE0-D4/def2-TZVPD: the only second setting with diffuse functions
CONCURRENCY_LIMIT = 4          # legs at a time (2 cores each), per the project's HPC practice
WORKDIR = "work/hpc_wp4_flip_cert_v1"
EH_TO_EV = 27.211386245988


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


def by_mol_state(rows):
    return {(r["mol_id"], r["state"]): r for r in rows}


def main():
    legs = by_mol_state(read_csv(OUT / "c1_leg_evidence.csv"))
    ident = {(r["mol_id"], r["direction"]): r
             for r in read_csv(OUT / "c1_state_identity_v3.csv")}
    labels = {r["mol_id"]: r for r in read_csv(OUT / "c1_redox_labels.csv")}
    bonds = {}
    for r in read_csv(OUT / "c1_bond_changes.csv"):
        if r.get("status") == "computed" and r.get("worst_covalent_bond"):
            bonds[(r["mol_id"], r["pair"])] = r
    ensemble = by_mol_state(read_csv(OUT / "c1_ensemble_caveat.csv"))
    geo_sens = {}
    gp = OUT / "c1_geometry_sensitivity.csv"
    if gp.is_file():
        for r in read_csv(gp):
            geo_sens[r["mol_id"]] = r

    # ---------------------------------------------------------------- case A
    # per state, production label + identity
    mol_rows = []
    for mol_id in COHORT_P:
        name = legs[(mol_id, "LiM_plus")]["name"]
        for state in ("M", "M_plus", "LiM_plus", "LiM_2plus"):
            leg = legs[(mol_id, state)]
            lab = labels[mol_id]
            ens = ensemble.get((mol_id, state), {})
            row = {
                "mol_id": mol_id, "name": name, "state": state,
                "charge": leg.get("charge"), "multiplicity": leg.get("multiplicity"),
                "e_sp_eh": leg.get("parsed_final_sp_eh"),
                "g_single_eh": leg.get("ledger_g_single_eh"),
                "homo_ev": leg.get("homo_ev"), "lumo_ev": leg.get("lumo_ev"),
                "li_charge_mulliken": leg.get("li_charge_mulliken"),
                "li_charge_loewdin": leg.get("li_charge_loewdin"),
                "li_spin_mulliken": leg.get("li_spin_mulliken"),
                "spin_share_li_mulliken": leg.get("spin_share_li_mulliken"),
                "spin_share_li_loewdin": leg.get("spin_share_li_loewdin"),
                "denticity_3a": leg.get("denticity_3a"),
                "n_li_donor_strong": leg.get("n_li_donor_strong"),
                "li_donor_contacts": leg.get("li_donor_contacts"),
                "li_min_donor_ang": leg.get("li_min_donor_ang"),
                "structural_class": leg.get("structural_class"),
                "molecule_fragmented": leg.get("molecule_fragmented"),
                "imaginary_modes": leg.get("ledger_imaginary_modes"),
                "acceptance_status": ens.get("acceptance_status"),
                "sampling_status": ens.get("sampling_status"),
                "n_members": ens.get("n_members"),
                "limitation_reason": ens.get("limitation_reason"),
                "log": leg.get("log"), "log_sha256": leg.get("log_sha256"),
            }
            if state == "LiM_plus":
                row["S_free_e_ev"] = lab.get("eox_free_ev")
                row["S_free_g_ev"] = lab.get("gox_free_ev")
            if state == "LiM_2plus":
                row["S_Li_e_ev"] = lab.get("eox_li_ev")
                row["S_Li_g_ev"] = lab.get("gox_li_ev")
            mol_rows.append(row)
    write_csv(OUT / "flip_case_four_molecules.csv", mol_rows,
              ["mol_id", "name", "state", "charge", "multiplicity", "e_sp_eh",
               "g_single_eh", "homo_ev", "lumo_ev", "li_charge_mulliken",
               "li_charge_loewdin", "li_spin_mulliken", "spin_share_li_mulliken",
               "spin_share_li_loewdin", "denticity_3a", "n_li_donor_strong",
               "li_donor_contacts", "li_min_donor_ang", "structural_class",
               "molecule_fragmented", "imaginary_modes", "acceptance_status",
               "sampling_status", "n_members", "limitation_reason",
               "S_free_e_ev", "S_free_g_ev", "S_Li_e_ev", "S_Li_g_ev",
               "log", "log_sha256"])

    # identity per molecule, both states, plus the pair verdict
    ident_rows = []
    for mol_id in COHORT_P:
        i = ident[(mol_id, "oxidation")]
        lab = labels[mol_id]
        ident_rows.append({
            "mol_id": mol_id, "name": i["name"],
            "parent_state": "LiM_plus", "child_state": "LiM_2plus",
            "parent_multiplicity": legs[(mol_id, "LiM_plus")].get("multiplicity"),
            "child_multiplicity": legs[(mol_id, "LiM_2plus")].get("multiplicity"),
            "parent_li_charge_mulliken": i.get("parent_li_charge_mulliken"),
            "child_li_charge_mulliken": i.get("child_li_charge_mulliken"),
            "child_spin_share_li_mulliken": i.get("child_spin_share_li_mulliken"),
            "child_spin_share_li_loewdin": i.get("child_spin_share_li_loewdin"),
            "redox_localization_class": i.get("redox_localization_class"),
            "structural_parent": i.get("structural_parent"),
            "structural_child": i.get("structural_child"),
            "parent_denticity": i.get("parent_denticity"),
            "child_denticity": i.get("child_denticity"),
            "motif_change_flag": i.get("motif_change_flag"),
            "boundary_distance_flag": i.get("boundary_distance_flag"),
            "pair_class": i.get("pair_class"),
            "continuous_regression_applicable": i.get("continuous_regression_applicable"),
            "pilot_round0_two_plus_state": i.get("pilot_round0_two_plus_state"),
            "pilot_vs_production": i.get("pilot_vs_production"),
            "max_covalent_bond_change_ang": i.get("max_covalent_bond_change_ang"),
            "worst_covalent_bond": i.get("worst_covalent_bond"),
            "covalent_elongation_flag": i.get("covalent_elongation_flag"),
            "d_coord_g_ev": lab.get("d_coord_g_ev"),
            "d_coord_e_ev": lab.get("d_coord_e_ev"),
            "d_coord_ens_ev": lab.get("d_coord_ens_ev"),
        })
    write_csv(OUT / "flip_case_identity.csv", ident_rows,
              ["mol_id", "name", "parent_state", "child_state",
               "parent_multiplicity", "child_multiplicity",
               "parent_li_charge_mulliken", "child_li_charge_mulliken",
               "child_spin_share_li_mulliken", "child_spin_share_li_loewdin",
               "redox_localization_class", "structural_parent", "structural_child",
               "parent_denticity", "child_denticity", "motif_change_flag",
               "boundary_distance_flag", "pair_class",
               "continuous_regression_applicable", "pilot_round0_two_plus_state",
               "pilot_vs_production", "max_covalent_bond_change_ang",
               "worst_covalent_bond", "covalent_elongation_flag",
               "d_coord_g_ev", "d_coord_e_ev", "d_coord_ens_ev"])

    # ---------------------------------------------------------------- case B
    # pair decomposition: where does the sign change come from?
    pair_rows = []
    for a, b, label in CASE_PAIRS:
        la, lb = labels[a], labels[b]
        rec = {"pair": label, "a": a, "a_name": la["name"], "b": b, "b_name": lb["name"],
               "cohort": "P (contains DEC, not SN)"}
        for rung, sf, sl in (("single_structure_G", "gox_free_ev", "gox_li_ev"),
                             ("ensemble_G", "gox_free_ens_ev", "gox_li_ens_ev"),
                             ("electronic", "eox_free_ev", "eox_li_ev")):
            d_sf = float(la[sf]) - float(lb[sf])
            d_sl = float(la[sl]) - float(lb[sl])
            rec["D_Sf_%s_ev" % rung] = "%.4f" % d_sf
            rec["D_SLi_%s_ev" % rung] = "%.4f" % d_sl
            rec["flip_%s" % rung] = "yes" if d_sf * d_sl < 0 else "no"
            rec["gap_%s_ev" % rung] = "%.4f" % (d_sl - d_sf)
        # decomposition of the single-structure-G gap WITHOUT mixing rungs:
        #   d_coord_G = d_coord_E + (thermal_li - thermal_free)
        # so  gap(G) = gap(E) + gap(thermal), and the two parts are reported as
        # signed contributions that add to the gap (they may cancel, so a
        # "share" would be meaningless and is not reported).
        gap = float(rec["gap_single_structure_G_ev"])
        gap_e = float(rec["gap_electronic_ev"])
        rec["gap_electronic_part_ev"] = "%.4f" % gap_e
        rec["gap_thermal_part_ev"] = "%.4f" % (gap - gap_e)
        rec["parts_sum_ev"] = "%.4f" % (gap_e + (gap - gap_e))
        # does the electronic identity (redox localisation class of the 2+ state)
        # differ between the two members?  This is the only axis that would make
        # the pair "not comparable"; the combined pair_class is NOT an identity.
        ia, ib = ident[(a, "oxidation")], ident[(b, "oxidation")]
        rec["a_identity"] = ia["pair_class"]
        rec["b_identity"] = ib["pair_class"]
        rec["a_redox_localization"] = ia["redox_localization_class"]
        rec["b_redox_localization"] = ib["redox_localization_class"]
        rec["a_motif_change"] = ia["motif_change_flag"]
        rec["b_motif_change"] = ib["motif_change_flag"]
        rec["a_boundary"] = ia["boundary_distance_flag"]
        rec["b_boundary"] = ib["boundary_distance_flag"]
        rec["electronic_identity_changed"] = (
            "yes" if ia["redox_localization_class"] != ib["redox_localization_class"]
            else "no")
        rec["coordination_structure_changed"] = (
            "both" if ia["motif_change_flag"] == "changed" and ib["motif_change_flag"] == "changed"
            else ("one_member" if "changed" in (ia["motif_change_flag"], ib["motif_change_flag"])
                  else "none"))
        pair_rows.append(rec)
    write_csv(OUT / "flip_case_pair_decomposition.csv", pair_rows,
              ["pair", "cohort", "a", "a_name", "b", "b_name",
               "D_Sf_single_structure_G_ev", "D_SLi_single_structure_G_ev",
               "flip_single_structure_G", "gap_single_structure_G_ev",
               "D_Sf_ensemble_G_ev", "D_SLi_ensemble_G_ev", "flip_ensemble_G",
               "gap_ensemble_G_ev",
               "D_Sf_electronic_ev", "D_SLi_electronic_ev", "flip_electronic",
               "gap_electronic_ev", "gap_electronic_part_ev", "gap_thermal_part_ev",
               "parts_sum_ev",
               "a_identity", "b_identity", "a_redox_localization", "b_redox_localization",
               "a_motif_change", "b_motif_change",
               "a_boundary", "b_boundary", "electronic_identity_changed",
               "coordination_structure_changed"])

    # ---------------------------------------------------------------- case C
    # attribution: five candidate causes, per molecule, with the number behind each
    attr_rows = []
    for mol_id in COHORT_P:
        i = ident[(mol_id, "oxidation")]
        lab = labels[mol_id]
        name = i["name"]
        share = max(abs(float(i["child_spin_share_li_mulliken"] or 0)),
                    abs(float(i["child_spin_share_li_loewdin"] or 0)))
        gs = geo_sens.get(mol_id)
        causes = [
            ("electronic_identity_change",
             "Li spin share in the 2+ state = %.5f; class = %s"
             % (share, i["redox_localization_class"]),
             "no" if share < 0.20 else "yes"),
            ("coordination_motif_change",
             "1+ %s donor(s) %s -> 2+ %s donor(s) %s"
             % (i["parent_denticity"], i["parent_contacts"],
                i["child_denticity"], i["child_contacts"]),
             "yes" if i["motif_change_flag"] == "changed" else "no"),
            ("long_contact_boundary",
             "shortest Li-donor 1+ %.3f A / 2+ %.3f A (tight bond cutoff 1.20*(rLi+rX))"
             % (float(legs[(mol_id, "LiM_plus")]["li_min_donor_ang"]),
                float(legs[(mol_id, "LiM_2plus")]["li_min_donor_ang"])),
             "yes" if i["boundary_distance_flag"] == "yes" else "no"),
            ("covalent_reorganisation",
             "max covalent bond change %s A on %s"
             % (i.get("max_covalent_bond_change_ang"), i.get("worst_covalent_bond")),
             "incipient_cleavage" if i.get("covalent_elongation_flag") == "yes" else "modest"),
            ("level_dependence_pilot_vs_production",
             "pilot 2+ state = %s ; production 2+ structural class = %s"
             % (i.get("pilot_round0_two_plus_state"), i.get("structural_child")),
             "yes" if i.get("pilot_vs_production") == "pilot_dissociated_production_bound"
             else "no"),
            ("geometry_source_sensitivity",
             ("audit S2 at pilot geometry %.4f eV vs production %.4f eV -> %.4f eV"
              % (float(gs["d_coord_s2_ev"]), float(gs["production_d_coord_e_ev"]),
                 float(gs["geometry_effect_ev"])) if gs else
              "not measured: molecule is outside the 8-molecule method-audit cohort"),
             ("%.4f" % abs(float(gs["geometry_effect_ev"]))) if gs else "not_estimable"),
        ]
        for cause, evidence, verdict in causes:
            attr_rows.append({
                "mol_id": mol_id, "name": name, "cause": cause,
                "evidence": evidence, "verdict": verdict,
                "d_coord_g_ev": lab["d_coord_g_ev"],
                "d_coord_e_ev": lab["d_coord_e_ev"],
            })
    write_csv(OUT / "flip_case_attribution.csv", attr_rows,
              ["mol_id", "name", "cause", "evidence", "verdict",
               "d_coord_g_ev", "d_coord_e_ev"])

    # ---------------------------------------------------------------- case D
    # certification manifest (REQUEST ONLY)
    settings = {r["setting_id"]: r for r in read_csv(METHOD / "method_settings.csv")}
    s2 = settings["S2"]
    s4 = settings[SECOND_SETTING]
    recheck = read_csv(RECHECK / "recheck_results.csv")
    s4_costs = [float(r["core_hours"]) for r in recheck
                if r["setting_id"] == SECOND_SETTING and r.get("core_hours")]
    s4_costs.sort()
    per_sp_median = s4_costs[len(s4_costs) // 2] if s4_costs else None

    jobs = []
    for mol_id in COHORT_P:
        name = labels[mol_id]["name"]
        for state, geom_dir in (("M", "M_tzvpd"), ("M_plus", "M_plus"),
                                ("LiM_plus", "LiM_plus"), ("LiM_2plus", "LiM_2plus")):
            geom = REPO / "work" / "wp2prod" / name / geom_dir / ("%s_%s_opt.xyz" % (name, geom_dir))
            if not geom.is_file():
                geom = REPO / "work" / "wp2prod" / name / geom_dir / ("%s_%s.xyz" % (name, geom_dir))
            n_atoms = 0
            comment = ""
            if geom.is_file():
                comment, syms, _ = oc.read_xyz(geom)
                n_atoms = len(syms)
            jobs.append({
                "job_key": "%s|%s|%s" % (mol_id, state, SECOND_SETTING),
                "mol_id": mol_id, "name": name, "state": state,
                "charge": legs[(mol_id, state)]["charge"],
                "multiplicity": legs[(mol_id, state)]["multiplicity"],
                "setting_id": SECOND_SETTING,
                "functional": s4["functional"], "basis": s4["basis"],
                "geometry_source": str(geom.relative_to(REPO)).replace("\\", "/"),
                "geometry_sha256": oc.sha256_of(geom) if geom.is_file() else "",
                "geometry_present": "yes" if geom.is_file() else "NO",
                "n_atoms": n_atoms,
                "production_S2_reference": ("existing production leg ("
                                            + str(legs[(mol_id, state)]["log"]) + ")"),
                "cores": 2,
                "estimated_core_hours": "%.3f" % per_sp_median if per_sp_median else "",
                "status": "planned_awaiting_authorisation",
            })
    write_csv(OUT / "flip_certification_manifest.csv", jobs,
              ["job_key", "mol_id", "name", "state", "charge", "multiplicity",
               "setting_id", "functional", "basis", "geometry_source",
               "geometry_sha256", "geometry_present", "n_atoms",
               "production_S2_reference", "cores", "estimated_core_hours", "status"])

    n_jobs = len(jobs)
    total_med = n_jobs * per_sp_median if per_sp_median else None
    manifest = {
        "schema_version": "wp4-flip-certification-1.0",
        "generator": "scripts/wp4_li_coordination/build_flip_cases.py",
        "status": "REQUEST_ONLY",
        "authorisation_required": True,
        "submitted_jobs": 0,
        "purpose": ("certify or reject the two coordination-induced inversions DEC|SL and "
                    "DME|DOL on the method axis (A2 projection) so that they may move from "
                    "provisional/NOT_CERTIFIABLE to CERTIFIED or be withdrawn"),
        "cohort": {"name": "P", "definition": "12 in_main molecules, contains DEC, not SN",
                   "pairs_in_scope": ["DEC|SL", "DME|DOL"],
                   "cohort_note": ("DEC|SL exists only in cohort P (cohort R replaces DEC with "
                                   "SN); DME|DOL exists in both cohorts.")},
        "settings": {
            "S2_existing": {"functional": s2["functional"], "basis": s2["basis"],
                            "source": "the frozen production legs (already paid for)"},
            "S4_new": {"functional": s4["functional"], "basis": s4["basis"],
                       "why": ("the only pre-accepted second setting with diffuse functions; "
                               "S1/S3 are valid_for_decision=false for Li states")},
        },
        "design": {
            "states": ["M (M_tzvpd geometry)", "M_plus", "LiM_plus", "LiM_2plus"],
            "molecules": [labels[m]["name"] for m in COHORT_P],
            "n_single_points": n_jobs,
            "geometry": "each leg's own production Opt geometry; no re-optimisation, no frequency",
            "why_all_four_states": ("the inversion is the sign change between D_Sf and D_SLi, so "
                                    "the method axis is needed on BOTH models, not only on the Li leg"),
            "minimal_alternative": {"states": ["LiM_plus", "LiM_2plus"], "n_single_points": 8,
                                    "covers": "D_SLi only; D_Sf method axis stays missing"},
        },
        "cost": {
            "per_sp_estimator": "median measured core-hours of the 12 existing S4 single points",
            "n_measured_s4_points": len(s4_costs),
            "median_core_hours_per_sp": round(per_sp_median, 4) if per_sp_median else None,
            "min_core_hours_per_sp": min(s4_costs) if s4_costs else None,
            "max_core_hours_per_sp": max(s4_costs) if s4_costs else None,
            "estimated_total_core_hours_median": round(total_med, 3) if total_med else None,
            "estimated_total_core_hours_worst": (round(n_jobs * max(s4_costs), 3)
                                                 if s4_costs else None),
            "wp5_estimate_reference": "0.9-1.8 core-h (ESTIMATE, not measured)",
            "cost_source": "outputs/physics_completion/pair_evidence/targeted_recheck/recheck_results.csv",
        },
        "quota_and_protocol": {
            "cores_per_job": 2,
            "max_concurrent_jobs": CONCURRENCY_LIMIT,
            "cpu_ceiling": 2 * CONCURRENCY_LIMIT,
            "do_not_preempt": "b742 (holds 16 CPU in GrpTRES); this package waits or shares only",
            "before_submit": ["check squeue/sacctmgr actual occupancy",
                              "record the manifest content hash in the submission record",
                              "one immutable run directory per job, keep input+log+sha256"],
            "workdir": WORKDIR,
            "no_optimisation": True,
            "no_frequency": True,
        },
        "pre_registered_decision_rule": {
            "registered_before_any_result": True,
            "definitions": {
                "D_Sf(s)": "E_s(M_plus) - E_s(M) for molecule a minus the same for molecule b",
                "D_SLi(s)": "E_s(LiM_2plus) - E_s(LiM_plus) for a minus the same for b",
                "h_method": "|D(s=S4) - D(s=S2)| / 2 (half the spread over the two accepted settings)",
            },
            "certified_flip": ("sign(D_Sf) and sign(D_SLi) are opposite at BOTH settings, AND the "
                               "intervals D_SLi(S2) +- (h_method + h_numerical) and "
                               "D_Sf(S2) +- (...) do not touch zero"),
            "rejected_flip": ("the sign change disappears at S4, or either interval crosses zero"),
            "still_unresolved": ("the numerical leg is missing for these legs at the time of the "
                                 "decision; in that case report NOT_CERTIFIABLE again rather than "
                                 "upgrading"),
            "consequences": {
                "certified": "may be reported as a coordination-induced ROBUST_INVERSION with the "
                             "method axis basis recorded",
                "rejected": "must be withdrawn from the inversion list in the WP4 report and the "
                            "WP5 A2 pair table",
                "unresolved": "stays provisional / NOT_CERTIFIABLE; no wording change",
            },
        },
        "if_approved": {
            "report_back": ["the 16 S4 single points + logs + sha256",
                            "D_Sf/D_SLi at both settings for both pairs",
                            "h_method and the interval verdict per pair",
                            "whether the numerical leg can be closed for these legs"],
        },
    }
    (OUT / "flip_certification_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

    # ------------------------------------------------------------- console
    print("case molecules:", [labels[m]["name"] for m in COHORT_P])
    for p in pair_rows:
        print("\n%s  (%s)" % (p["pair"], p["cohort"]))
        for rung in ("single_structure_G", "ensemble_G", "electronic"):
            print("  %-18s D_Sf %+.4f  D_SLi %+.4f  flip=%s  gap %.4f eV"
                  % (rung, float(p["D_Sf_%s_ev" % rung]), float(p["D_SLi_%s_ev" % rung]),
                     p["flip_%s" % rung], float(p["gap_%s_ev" % rung])))
        print("  identity changed: %s (redox localisation %s / %s) ; coordination changed: %s"
              % (p["electronic_identity_changed"], p["a_redox_localization"],
                 p["b_redox_localization"], p["coordination_structure_changed"]))
        print("  gap parts (same rung, add to gap): electronic %s + thermal %s = %s eV"
              % (p["gap_electronic_part_ev"], p["gap_thermal_part_ev"], p["parts_sum_ev"]))
    print("\nmanifest: %d single points x %.4f core-h = %.3f core-h (worst %.3f)"
          % (n_jobs, per_sp_median, total_med, n_jobs * max(s4_costs)))


if __name__ == "__main__":
    main()
