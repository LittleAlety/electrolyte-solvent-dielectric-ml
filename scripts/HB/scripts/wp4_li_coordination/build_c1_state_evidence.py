"""WP4 evidence builder: Li-coordination leg evidence and state identity.

Scope
-----
Reads only finished legs.  No electronic-structure job is launched.

Inputs (all repository-relative)
  work/wp2prod/<NAME>/<STATE>/<NAME>_<STATE>.log        production ORCA logs
  outputs/physics_completion/free_states/production_ledger.csv   frozen ledger
  outputs/physics_completion/state_identity/state_identity_qc.csv cross-check
  outputs/week5/c1/<NAME>/<NAME>_m1_reduced_sp_smd.out   pilot [LiM]0 single point
  outputs/week5/c1/<NAME>/<NAME>_m1_reduced_opt.xyz      pilot [LiM]0 optimum
  outputs/physics_completion/li_motif_sampling/li_motif_screen.json  xTB motifs

Outputs
  outputs/physics_completion/li_coordination/c1_leg_evidence.csv
  outputs/physics_completion/li_coordination/c1_state_identity_v3.csv
  outputs/physics_completion/li_coordination/c1_bond_changes.csv
  outputs/physics_completion/li_coordination/pilot_reduction_evidence.csv
  outputs/physics_completion/li_coordination/evidence_index.json

Classification contract (registered here, NOT tuned to any label)
------------------------------------------------------------------
WP4 asks two orthogonal questions; the v2.1 five-class vocabulary mixes
them, so both axes are written out and the primary label is derived by an
explicit precedence:

  axis 1 (electronic) redox_localization_class of a redox PAIR:
      spin share on Li in the open-shell product
          >= 0.50  -> Li_centered
          0.20-0.50-> mixed
          <  0.20  -> molecule_centered
      agreement of the Mulliken and Loewdin partitions is recorded; a pair
      whose two partitions fall on opposite sides of 0.20 is `ambiguous`
      rather than forced into a class.

  axis 2 (structural) per state:
      Li bonded to the molecule component (d(Li,X) <= 1.2 (r_Li + r_X))
          yes -> intact
          no  -> dissociated
      plus the imaginary-mode count from the frozen ledger; a state with
      imaginary modes is not a minimum at all.

  pair_class precedence:
      dissociated (either state)            -> dissociated_optimized_product
      no intact minimum (imag modes > 0)     -> no_intact_minimum_found
      electronic class is Li_centered/mixed  -> Li_centered_or_mixed_redox
      donor set / denticity changed          -> motif_switch
      otherwise                              -> molecule_centered_redox

  motif_change_flag is reported independently of pair_class, because a
  motif switch on an otherwise molecule-centred pair is a legitimate
  conditional structural response (v3.0 §8.3), not an identity failure.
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
LEDGER = REPO / "outputs" / "physics_completion" / "free_states" / "production_ledger.csv"
IDENTITY = REPO / "outputs" / "physics_completion" / "state_identity" / "state_identity_qc.csv"
SCREEN = REPO / "outputs" / "physics_completion" / "li_motif_sampling" / "li_motif_screen.json"
PILOT = REPO / "outputs" / "week5" / "c1"
SET = REPO / "data" / "metadata" / "physics_completion_set.csv"

SPIN_LI_CENTERED = 0.50
SPIN_MIXED = 0.20
SPIN_BOUNDARY = 0.05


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
    """The 12 ``in_main`` molecules, de-duplicated.

    ``physics_completion_set.csv`` repeats the same molecule in several cohort
    blocks (main / method_audit / sampling_audit), so ``in_main`` is true more
    than once per molecule; the cohort roster is the unique set.
    """
    rows = read_csv(SET)
    seen, out = set(), []
    for r in rows:
        if r.get("in_main", "").strip().lower() not in ("true", "1", "yes"):
            continue
        if r["mol_id"] in seen:
            continue
        seen.add(r["mol_id"])
        out.append((r["mol_id"], r["name"]))
    return sorted(out)


def spin_share(rows, li_index):
    """Li spin divided by the total molecular spin the partition reports."""
    total = sum(abs(r[3]) for r in rows if r[3] is not None)
    li = next((r[3] for r in rows if r[0] == li_index), None)
    if li is None or total <= 0:
        return None, None
    return li / total, li


def classify_spin(share):
    if share is None:
        return "unknown"
    if share >= SPIN_LI_CENTERED:
        return "Li_centered"
    if share >= SPIN_MIXED:
        return "mixed"
    return "molecule_centered"


def build_leg(rec, mol_id, name, state, ledger_row, identity_row):
    log = REPO / "work" / "wp2prod" / name / state / ("%s_%s.log" % (name, state))
    row = {
        "mol_id": mol_id, "name": name, "state": state,
        "charge": ledger_row.get("charge"), "multiplicity": ledger_row.get("multiplicity"),
        "ledger_e_sp_eh": ledger_row.get("e_sp_eh"),
        "ledger_g_single_eh": ledger_row.get("g_single_eh"),
        "ledger_n_freq": ledger_row.get("n_freq"),
        "ledger_imaginary_modes": ledger_row.get("imaginary_modes"),
        "ledger_li_o_ang": ledger_row.get("li_o_ang"),
        "level": ledger_row.get("level"),
    }
    if not log.is_file():
        row["status"] = "log_missing"
        row["log"] = str(log.relative_to(REPO))
        return row
    parsed = oc.parse_orca_log(log)
    row["status"] = "parsed"
    row["log"] = str(log.relative_to(REPO)).replace("\\", "/")
    row["log_sha256"] = parsed["sha256"]
    row["log_bytes"] = log.stat().st_size
    row["parsed_charge"] = parsed.get("charge")
    row["parsed_multiplicity"] = parsed.get("multiplicity")
    row["parsed_final_sp_eh"] = ("%.10f" % parsed["final_sp_eh"]) if parsed.get("final_sp_eh") is not None else ""
    if parsed.get("final_sp_eh") is not None and row["ledger_e_sp_eh"]:
        row["energy_reconcile_eh"] = "%.3e" % (parsed["final_sp_eh"] - float(row["ledger_e_sp_eh"]))
    row["homo_ev"] = parsed.get("homo_ev")
    row["lumo_ev"] = parsed.get("lumo_ev")

    syms, xyz = parsed.get("final_symbols"), parsed.get("final_coords")
    if not syms:
        row["status"] = "no_final_geometry"
        return row
    row["n_atoms"] = len(syms)
    li_index = syms.index("Li") if "Li" in syms else None
    row["li_index"] = li_index
    row["symbols"] = "".join(syms)
    for basis in ("mulliken", "loewdin"):
        rows = parsed.get(basis)
        if not rows:
            continue
        li = next((r for r in rows if r[0] == li_index), None) if li_index is not None else None
        if li is not None:
            row["li_charge_%s" % basis] = "%.6f" % li[2]
        if li is not None and li[3] is not None:
            share, raw = spin_share(rows, li_index)
            row["li_spin_%s" % basis] = "%.6f" % raw
            row["spin_share_li_%s" % basis] = "%.6f" % share
        if li is not None:
            frag_ch = sum(r[2] for r in rows if r[0] != li_index)
            row["fragment_charge_%s" % basis] = "%.6f" % frag_ch
            if li[3] is not None:
                frag_sp = sum(r[3] for r in rows if r[0] != li_index and r[3] is not None)
                row["fragment_spin_%s" % basis] = "%.6f" % frag_sp
    if row.get("spin_share_li_mulliken") and row.get("spin_share_li_loewdin"):
        cls_m = classify_spin(float(row["spin_share_li_mulliken"]))
        cls_l = classify_spin(float(row["spin_share_li_loewdin"]))
        row["redox_localization_mulliken"] = cls_m
        row["redox_localization_loewdin"] = cls_l
        row["redox_localization_agreement"] = "agree" if cls_m == cls_l else "disagree"
    if li_index is not None:
        contacts = oc.donor_contacts(syms, xyz, li_index)
        row["n_li_donor_contacts_3a"] = len(contacts)
        row["denticity_3a"] = len(contacts)
        row["li_donor_contacts"] = ";".join("%s%d:%.3f" % (c["symbol"], c["index"], c["dist_ang"])
                                            for c in contacts)
        row["li_donor_bonded"] = ";".join("%s%d" % (c["symbol"], c["index"])
                                          for c in contacts if c["covalent_bond"])
        row["li_min_donor_ang"] = "%.3f" % contacts[0]["dist_ang"] if contacts else ""
        summary = oc.structure_summary(syms, xyz, li_index, contacts)
        row["n_heavy_components"] = summary["n_heavy_components"]
        row["molecule_fragmented"] = summary["molecule_fragmented"]
        row["n_li_donor_strong"] = summary["n_donor_strong"]
        row["li_attached_to_molecule"] = summary["li_attachment"]
        row["structural_class"] = summary["li_attachment"]
    if identity_row:
        row["frozen_identity_class"] = identity_row.get("identity_class")
        row["frozen_redox_localization_class"] = identity_row.get("redox_localization_class")
        row["frozen_share_used"] = identity_row.get("share_used")
        row["frozen_basis"] = identity_row.get("localization_basis")
    return row


def bond_change_rows(mol_id, name, parent_state, child_state):
    """Bond lengths and connectivity difference between two states."""
    base = {"mol_id": mol_id, "name": name,
            "pair": "%s->%s" % (parent_state, child_state)}
    logs = {}
    for st in (parent_state, child_state):
        log = REPO / "work" / "wp2prod" / name / st / ("%s_%s.log" % (name, st))
        if not log.is_file():
            return [dict(base, status="log_missing")]
        logs[st] = oc.parse_orca_log(log)
    a, b = logs[parent_state], logs[child_state]
    sa, xa = a["final_symbols"], a["final_coords"]
    sb, xb = b["final_symbols"], b["final_coords"]
    if sa != sb:
        return [dict(base, status="atom_order_mismatch",
                     symbols_parent="".join(sa), symbols_child="".join(sb))]
    table = oc.bond_change_table(sa, xa, sb, xb)
    per_bond = table["per_bond"]
    covalent = [b for b in per_bond if b["bond_kind"] == "covalent"]
    coordination = [b for b in per_bond if b["bond_kind"] == "coordination"]
    covalent_broken = [b for b in table["broken"] if b["bond_kind"] == "covalent"]
    coord_broken = [b for b in table["broken"] if b["bond_kind"] == "coordination"]
    coord_formed = [b for b in table["formed"] if b["bond_kind"] == "coordination"]
    out = dict(base, status="computed", n_matched_bonds=len(per_bond),
               n_covalent_bonds_matched=len(covalent),
               n_coordination_bonds_matched=len(coordination),
               n_covalent_broken=len(covalent_broken),
               n_coordination_broken=len(coord_broken),
               n_coordination_formed=len(coord_formed))
    if table["broken"]:
        out["bonds_broken"] = ";".join("%s%d-%s%d" % (x["sym_i"], x["i"], x["sym_j"], x["j"])
                                       for x in table["broken"])
    if table["formed"]:
        out["bonds_formed"] = ";".join("%s%d-%s%d" % (x["sym_i"], x["i"], x["sym_j"], x["j"])
                                       for x in table["formed"])
    if covalent:
        worst = max(covalent, key=lambda x: abs(x["delta"]))
        out["max_covalent_bond_change_ang"] = "%.4f" % abs(worst["delta"])
        out["worst_covalent_bond"] = "%s%d-%s%d" % (worst["sym_i"], worst["i"],
                                                    worst["sym_j"], worst["j"])
    if coordination:
        worst = max(coordination, key=lambda x: abs(x["delta"]))
        out["max_coordination_bond_change_ang"] = "%.4f" % abs(worst["delta"])
        out["worst_coordination_bond"] = "%s%d-%s%d" % (worst["sym_i"], worst["i"],
                                                        worst["sym_j"], worst["j"])
    rows = [out]
    for bd in sorted(per_bond, key=lambda x: -abs(x["delta"]))[:4]:
        r = dict(base, status="computed",
                 bond="%s%d-%s%d" % (bd["sym_i"], bd["i"], bd["sym_j"], bd["j"]),
                 bond_kind=bd["bond_kind"],
                 d_parent_ang="%.4f" % bd["d_a"],
                 d_child_ang="%.4f" % bd["d_b"],
                 delta_ang="%.4f" % bd["delta"])
        rows.append(r)
    return rows


def build_pilot_reduction(molecules):
    """Pilot [LiM]0 evidence: the only existing C1 reduction-direction data."""
    rows = []
    for mol_id, name in molecules:
        sp = PILOT / name / ("%s_m1_reduced_sp_smd.out" % name)
        opt = PILOT / name / ("%s_m1_reduced_opt.xyz" % name)
        rec = {"mol_id": mol_id, "name": name, "state": "LiM_0",
               "level": "r2SCAN-3c SMD single point on the gas-phase reduced optimum (pilot)",
               "production_status": "not_computed"}
        if not sp.is_file():
            rec["status"] = "pilot_absent"
            rows.append(rec)
            continue
        parsed = oc.parse_orca_log(sp)
        rec["status"] = "parsed"
        rec["source"] = str(sp.relative_to(REPO)).replace("\\", "/")
        rec["source_sha256"] = parsed["sha256"]
        rec["charge"] = parsed.get("charge")
        rec["multiplicity"] = parsed.get("multiplicity")
        rec["final_sp_eh"] = "%.10f" % parsed["final_sp_eh"] if parsed.get("final_sp_eh") else ""
        syms = parsed.get("final_symbols") or []
        li_index = syms.index("Li") if "Li" in syms else None
        rec["n_atoms"] = len(syms)
        for basis in ("mulliken", "loewdin"):
            block = parsed.get(basis)
            if not block or li_index is None:
                continue
            li = next((r for r in block if r[0] == li_index), None)
            if li is not None:
                rec["li_charge_%s" % basis] = "%.6f" % li[2]
                if li[3] is not None:
                    share, raw = spin_share(block, li_index)
                    rec["li_spin_%s" % basis] = "%.6f" % raw
                    rec["spin_share_li_%s" % basis] = "%.6f" % share
        if rec.get("spin_share_li_mulliken"):
            rec["redox_localization_mulliken"] = classify_spin(float(rec["spin_share_li_mulliken"]))
        if rec.get("spin_share_li_loewdin"):
            rec["redox_localization_loewdin"] = classify_spin(float(rec["spin_share_li_loewdin"]))
        if opt.is_file():
            comment, osyms, oxyz = oc.read_xyz(opt)
            rec["opt_geometry"] = str(opt.relative_to(REPO)).replace("\\", "/")
            rec["opt_geometry_sha256"] = oc.sha256_of(opt)
            if "Li" in osyms:
                oli = osyms.index("Li")
                contacts = oc.donor_contacts(osyms, oxyz, oli)
                rec["opt_li_donor_contacts"] = ";".join(
                    "%s%d:%.3f" % (c["symbol"], c["index"], c["dist_ang"]) for c in contacts)
                rec["opt_denticity_3a"] = len(contacts)
                summary = oc.structure_summary(osyms, oxyz, oli, contacts)
                rec["opt_structural_class"] = summary["li_attachment"]
                rec["opt_molecule_fragmented"] = summary["molecule_fragmented"]
            else:
                rec["opt_structural_class"] = "no_li_atom"
        rows.append(rec)
    return rows


def main():
    molecules = main_molecules()
    ledger = {(r["mol_id"], r["state"]): r for r in read_csv(LEDGER)}
    identity = {r["record_id"]: r for r in read_csv(IDENTITY)}

    leg_rows = []
    for mol_id, name in molecules:
        # all five production states: M/M_tzvpd are the two free-molecule legs
        # (the def2-TZVPD one is the reference every redox label uses)
        for state in ("M", "M_tzvpd", "M_plus", "LiM_plus", "LiM_2plus"):
            led = ledger.get((mol_id, state))
            if led is None:
                leg_rows.append({"mol_id": mol_id, "name": name, "state": state,
                                 "status": "ledger_missing"})
                continue
            leg_rows.append(build_leg(None, mol_id, name, state, led, identity.get("%s|%s" % (mol_id, state))))

    fields = ["mol_id", "name", "state", "charge", "multiplicity", "level", "status",
              "log", "log_sha256", "log_bytes", "parsed_charge", "parsed_multiplicity",
              "parsed_final_sp_eh", "ledger_e_sp_eh", "energy_reconcile_eh",
              "ledger_g_single_eh", "n_atoms", "symbols", "li_index",
              "homo_ev", "lumo_ev",
              "li_charge_mulliken", "li_charge_loewdin", "fragment_charge_mulliken",
              "fragment_charge_loewdin", "li_spin_mulliken", "li_spin_loewdin",
              "spin_share_li_mulliken", "spin_share_li_loewdin",
              "redox_localization_mulliken", "redox_localization_loewdin",
              "redox_localization_agreement",
              "n_li_donor_contacts_3a", "denticity_3a", "li_donor_contacts",
              "li_donor_bonded", "li_min_donor_ang", "n_heavy_components",
              "molecule_fragmented", "n_li_donor_strong",
              "li_attached_to_molecule", "structural_class",
              "ledger_n_freq", "ledger_imaginary_modes", "ledger_li_o_ang",
              "frozen_identity_class", "frozen_redox_localization_class",
              "frozen_share_used", "frozen_basis"]
    write_csv(OUT / "c1_leg_evidence.csv", leg_rows, fields)

    # --- state identity per redox pair -------------------------------------
    by = {(r["mol_id"], r["state"]): r for r in leg_rows if r.get("status") == "parsed"}
    pilot_rows = build_pilot_reduction(molecules)
    pilot_by = {r["mol_id"]: r for r in pilot_rows}
    bond_rows = []
    for mol_id, name in molecules:
        bond_rows += bond_change_rows(mol_id, name, "LiM_plus", "LiM_2plus")
        bond_rows += bond_change_rows(mol_id, name, "M", "M_plus")
    bond_summary = {(r["mol_id"], r["pair"]): r for r in bond_rows
                    if r.get("status") == "computed" and r.get("worst_covalent_bond")}
    ident_rows = []
    for mol_id, name in molecules:
        for direction, parent, child in (
                ("oxidation", "LiM_plus", "LiM_2plus"),
                ("reduction", "LiM_plus", "LiM_0")):
            p, c = by.get((mol_id, parent)), by.get((mol_id, child))
            rec = {"mol_id": mol_id, "name": name, "direction": direction,
                   "parent_state": parent, "child_state": child}
            if c is None:
                rec["status"] = "child_leg_not_computed"
                rec["pair_class"] = "not_classifiable"
                ident_rows.append(rec)
                continue
            if p is None:
                rec["status"] = "parent_leg_missing"
                rec["pair_class"] = "not_classifiable"
                ident_rows.append(rec)
                continue
            rec["status"] = "classified"
            for basis in ("mulliken", "loewdin"):
                share = c.get("spin_share_li_%s" % basis)
                rec["child_spin_share_li_%s" % basis] = share
                rec["child_li_charge_%s" % basis] = c.get("li_charge_%s" % basis)
                rec["parent_li_charge_%s" % basis] = p.get("li_charge_%s" % basis)
            share_m = c.get("spin_share_li_mulliken")
            share_l = c.get("spin_share_li_loewdin")
            elec = "unknown"
            if share_m and share_l:
                cm = classify_spin(float(share_m))
                cl = classify_spin(float(share_l))
                if cm == cl:
                    elec = cm
                elif {cm, cl} == {"mixed", "molecule_centered"} or {cm, cl} == {"mixed", "Li_centered"}:
                    elec = "ambiguous"
                else:
                    elec = "ambiguous"
            rec["redox_localization_class"] = elec
            rec["structural_parent"] = p.get("structural_class")
            rec["structural_child"] = c.get("structural_class")
            rec["parent_denticity"] = p.get("denticity_3a")
            rec["child_denticity"] = c.get("denticity_3a")
            rec["parent_contacts"] = p.get("li_donor_contacts")
            rec["child_contacts"] = c.get("li_donor_contacts")
            # motif comparison uses the project's 3.0 A contact set (donor
            # identity = element + atom index), so a coordination mode that
            # only survives as a long contact is still a real mode change;
            # the boundary_distance_flag carries the tight-rule caveat.
            p_contacts = {s.rsplit(":", 1)[0] for s in (p.get("li_donor_contacts") or "").split(";") if s}
            c_contacts = {s.rsplit(":", 1)[0] for s in (c.get("li_donor_contacts") or "").split(";") if s}
            rec["motif_change_flag"] = (
                "unknown" if not p_contacts or not c_contacts
                else ("changed" if p_contacts != c_contacts else "same"))
            rec["child_imaginary_modes"] = c.get("ledger_imaginary_modes")
            bs = bond_summary.get((mol_id, "LiM_plus->LiM_2plus"))
            if bs:
                rec["max_covalent_bond_change_ang"] = bs.get("max_covalent_bond_change_ang")
                rec["worst_covalent_bond"] = bs.get("worst_covalent_bond")
                rec["n_covalent_broken"] = bs.get("n_covalent_broken")
                # descriptive flag, registered for reporting only: a covalent
                # bond stretched by more than 0.25 A on oxidation is an
                # incipient-cleavage signal even when the bond-perception
                # cutoff still calls it a bond.
                rec["covalent_elongation_flag"] = (
                    "yes" if bs.get("max_covalent_bond_change_ang")
                    and float(bs["max_covalent_bond_change_ang"]) > 0.25 else "no")
            # a long-contact child is neither a plain intact minimum nor a
            # dissociated product: flag it so the pair is not silently used as
            # a normal conditional shift (the C09/C14 boundary of R1-P63)
            rec["boundary_distance_flag"] = (
                "yes" if "intact_long_contact" in (rec["structural_parent"],
                                                   rec["structural_child"]) else "no")

            if "dissociated" in (rec["structural_parent"], rec["structural_child"]):
                pair = "dissociated_optimized_product"
            elif c.get("ledger_imaginary_modes") not in (None, "") \
                    and int(float(c["ledger_imaginary_modes"])) > 0:
                pair = "no_intact_minimum_found"
            elif elec in ("Li_centered", "mixed"):
                pair = "Li_centered_or_mixed_redox"
            elif rec["motif_change_flag"] == "changed":
                pair = "motif_switch"
            elif elec == "molecule_centered":
                pair = "molecule_centered_redox"
            else:
                pair = "not_classifiable"
            rec["pair_class"] = pair
            rec["continuous_regression_applicable"] = (
                "yes" if pair in ("molecule_centered_redox", "motif_switch") else "no")
            ident_rows.append(rec)

    # pilot-level statement of the 2+ state, for the level-disagreement column
    pilot_shift = {}
    pilot_csv = REPO / "outputs" / "physics_completion" / "free_states" / "pilot_coordination_shift.csv"
    if pilot_csv.is_file():
        for r in read_csv(pilot_csv):
            pilot_shift[r["mol_id"]] = r.get("two_plus_state", "")
    for rec in ident_rows:
        pilot = pilot_by.get(rec["mol_id"], {})
        if rec["direction"] == "reduction":
            # the production [LiM]0 leg does not exist; point the row at the
            # pilot evidence instead of leaving it silently blank
            rec["pilot_level"] = pilot.get("level", "")
            rec["pilot_li_spin_share"] = pilot.get("spin_share_li_mulliken", "")
            rec["pilot_li_charge"] = pilot.get("li_charge_mulliken", "")
            rec["pilot_pair_class"] = ("Li_centered_or_mixed_redox"
                                       if pilot.get("redox_localization_mulliken") == "Li_centered"
                                       else ("" if pilot.get("status") != "parsed"
                                             else "not_Li_centered"))
            continue
        rec["pilot_round0_two_plus_state"] = pilot_shift.get(rec["mol_id"], "")
        prod = rec.get("structural_child", "")
        ppt = rec["pilot_round0_two_plus_state"]
        if not ppt or not prod:
            rec["pilot_vs_production"] = ""
        elif ppt.startswith("dissociated") and prod != "dissociated":
            rec["pilot_vs_production"] = "pilot_dissociated_production_bound"
        elif ppt.startswith("bound") and prod == "dissociated":
            rec["pilot_vs_production"] = "pilot_bound_production_dissociated"
        else:
            rec["pilot_vs_production"] = "agree"

    ident_fields = ["mol_id", "name", "direction", "parent_state", "child_state", "status",
                    "parent_li_charge_mulliken", "child_li_charge_mulliken",
                    "parent_li_charge_loewdin", "child_li_charge_loewdin",
                    "child_spin_share_li_mulliken", "child_spin_share_li_loewdin",
                    "redox_localization_class", "structural_parent", "structural_child",
                    "parent_denticity", "child_denticity", "parent_contacts",
                    "child_contacts", "motif_change_flag", "child_imaginary_modes",
                    "boundary_distance_flag", "pair_class",
                    "continuous_regression_applicable",
                    "max_covalent_bond_change_ang", "worst_covalent_bond",
                    "n_covalent_broken", "covalent_elongation_flag",
                    "pilot_round0_two_plus_state", "pilot_vs_production",
                    "pilot_level", "pilot_li_spin_share", "pilot_li_charge",
                    "pilot_pair_class"]
    write_csv(OUT / "c1_state_identity_v3.csv", ident_rows, ident_fields)

    # --- bond changes (already computed above for the identity rows) -------
    write_csv(OUT / "c1_bond_changes.csv", bond_rows,
              ["mol_id", "name", "pair", "status", "n_matched_bonds",
               "n_covalent_bonds_matched", "n_coordination_bonds_matched",
               "n_covalent_broken", "n_coordination_broken", "n_coordination_formed",
               "bonds_broken", "bonds_formed",
               "max_covalent_bond_change_ang", "worst_covalent_bond",
               "max_coordination_bond_change_ang", "worst_coordination_bond",
               "bond", "bond_kind", "d_parent_ang", "d_child_ang", "delta_ang",
               "symbols_parent", "symbols_child", "note"])

    # --- pilot reduction ----------------------------------------------------
    write_csv(OUT / "pilot_reduction_evidence.csv", pilot_rows,
              ["mol_id", "name", "state", "level", "production_status", "status",
               "source", "source_sha256", "charge", "multiplicity", "final_sp_eh",
               "n_atoms", "li_charge_mulliken", "li_spin_mulliken",
               "spin_share_li_mulliken", "li_charge_loewdin", "li_spin_loewdin",
               "spin_share_li_loewdin", "redox_localization_mulliken",
               "redox_localization_loewdin", "opt_geometry", "opt_geometry_sha256",
               "opt_li_donor_contacts", "opt_denticity_3a", "opt_structural_class",
               "opt_molecule_fragmented"])

    index = {
        "schema_version": "wp4-c1-evidence-1.0",
        "generator": "scripts/wp4_li_coordination/build_c1_state_evidence.py",
        "scope": "12 in_main molecules x {M, M_plus, LiM_plus, LiM_2plus} + pilot LiM_0",
        "new_electronic_structure": "none",
        "thresholds": {
            "li_contact_a": oc.LI_CONTACT_A,
            "li_bond_scale": oc.LI_BOND_SCALE,
            "heavy_bond_scale": oc.HEAVY_BOND_SCALE,
            "spin_share_li_centered": SPIN_LI_CENTERED,
            "spin_share_mixed": SPIN_MIXED,
            "donor_elements": list(oc.DONOR_ELEMENTS),
        },
        "outputs": {},
    }
    for fname in ("c1_leg_evidence.csv", "c1_state_identity_v3.csv",
                  "c1_bond_changes.csv", "pilot_reduction_evidence.csv"):
        p = OUT / fname
        index["outputs"][fname] = {"sha256": oc.sha256_of(p), "bytes": p.stat().st_size}
    (OUT / "evidence_index.json").write_text(json.dumps(index, ensure_ascii=False, indent=2),
                                             encoding="utf-8")

    # console summary (the numbers the report quotes come from these rows)
    print("molecules:", len(molecules))
    print("legs parsed:", sum(1 for r in leg_rows if r.get("status") == "parsed"),
          "/", len(leg_rows))
    worst = max((abs(float(r["energy_reconcile_eh"])) for r in leg_rows
                 if r.get("energy_reconcile_eh")), default=0.0)
    print("max |E_parsed - E_ledger| = %.2e Eh" % worst)
    for direction in ("oxidation", "reduction"):
        sel = [r for r in ident_rows if r["direction"] == direction]
        from collections import Counter
        print(direction, Counter(r["pair_class"] for r in sel))
    print("bond rows:", len(bond_rows))
    print("pilot reduction rows:", sum(1 for r in pilot_rows if r.get("status") == "parsed"))


if __name__ == "__main__":
    main()
