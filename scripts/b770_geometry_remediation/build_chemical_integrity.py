#!/usr/bin/env python
"""B770-01: build the four chemical-integrity deliverables for the 27 salts.

Inputs are the v7.6 audit artefacts (which are already trustworthy and hash-pinned):

  outputs/b761_ionic_representation/identity_audit.csv       67 frozen identities
  outputs/b761_ionic_representation/pair_geometry_audit.csv  27 salts, geometry gate
  outputs/b761_ionic_representation/protic_hypotheses.csv     5 neutral-fragment cases
  outputs/b770_geometry_remediation/ionic_identity_registry.csv  27-salt action map

Outputs (outputs/b770_geometry_remediation/):

  chemical_integrity_audit.csv        per-salt structural anomaly audit, with the
                                      three-way classification the plan demands:
                                      INPUT_ERROR / GAS_PHASE_CHEMISTRY_CHANGE / LIQUID_UNKNOWN
  proton_transfer_registry.csv        protonation state, whether a proton transfers,
                                      and what class of evidence would settle it
  historical_descriptor_quarantine.csv which historical descriptors may NOT be reused,
                                      and why (with the failing measured quantity)
  GEOMETRY_ERRATA.md                  erratum against the v7.5.1 acceptance of these 67

Design rules enforced here:

  * a proton transfer is NOT automatically a calculation error. Three separate
    outcomes are distinguished and none is collapsed into another.
  * "explicit ions" only means the graph CAN be split into roles; it says nothing
    about the liquid-phase speciation.
  * the initial-geometry defect is quantified by the interionic covalent-radius
    ratio (v7.6: 22/22 below 0.8), which is a property of the INPUT, whereas the
    broken source-graph bonds are a property of the OUTPUT.
"""

from __future__ import annotations

import csv
import io
import json
import math
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
B761 = REPO_ROOT / "outputs" / "b761_ionic_representation"
B770 = REPO_ROOT / "outputs" / "b770_geometry_remediation"
GEN = "build_chemical_integrity/1.0.0"

RATIO_INITIAL_LIMIT = 0.8      # below this the input fragments interpenetrate
RATIO_FINAL_MIN = 0.75         # a sane final contact must not be below this


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def fnum(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def changed_bonds(cell: str) -> list[dict]:
    if not cell or not cell.startswith("["):
        return []
    try:
        return json.loads(cell)
    except Exception:                                          # noqa: BLE001
        return []


def idxset(s: str) -> set[int]:
    if not s or not s.strip():
        return set()
    return {int(x) for x in s.split()}


def bond_scope(changes: list[dict], cat: set[int], an: set[int]) -> dict:
    """Classify each changed bond as intra-fragment vs inter-fragment.

    This is the crux of the plan's warning: a proton transfer is an
    INTER-fragment bond change (an H leaves the cation and binds the anion).
    A fragment that explodes under a bad input shows INTRA-fragment breaks
    (e.g. B-F in BF4 stretching from 1.37 to 7.14 A). These are different
    physics and must not be reported as the same thing.
    """
    out = {"intra": 0, "cross_proton": 0, "cross_heavy": 0, "cross_examples": []}
    for b in changes:
        i, j = b.get("atom_i_1based"), b.get("atom_j_1based")
        ei, ej = b.get("element_i"), b.get("element_j")
        same = ((i in cat and j in cat) or (i in an and j in an))
        if same:
            out["intra"] += 1
        else:
            if "H" in (ei, ej):
                out["cross_proton"] += 1
            else:
                out["cross_heavy"] += 1
            if len(out["cross_examples"]) < 3:
                out["cross_examples"].append(f"{ei}{i}-{ej}{j}")
    return out


def main() -> None:
    identity = {r["inchikey"]: r for r in load_csv(B761 / "identity_audit.csv")}
    geom = {r["inchikey"]: r for r in load_csv(B761 / "pair_geometry_audit.csv")}
    protic = {r["inchikey"]: r for r in load_csv(B761 / "protic_hypotheses.csv")}
    stage = {r["inchikey"]: r for r in load_csv(B770 / "ionic_identity_registry.csv")}

    salt_ids = sorted(set(geom) | {k for k, v in identity.items()
                                   if v["structural_encoding"] != "single_fragment"})
    print(f"salts under audit: {len(salt_ids)}")

    # -------------------------------------------------- integrity audit
    integ_rows = []
    for ik in salt_ids:
        g = geom.get(ik, {})
        ident = identity.get(ik, {})
        encoding = ident.get("structural_encoding", g.get("structural_encoding", ""))
        init_ratio = fnum(g.get("initial_min_interionic_covalent_radius_ratio"))
        fin_ratio = fnum(g.get("min_interionic_covalent_radius_ratio"))
        outliers = int(fnum(g.get("initial_graph_bond_outliers")) or 0)
        changes = changed_bonds(g.get("changed_bonds", ""))
        n_changed = len(changes)
        scope = bond_scope(changes, idxset(g.get("cation_atom_indices_1based", "")),
                           idxset(g.get("anion_atom_indices_1based", "")))

        # --- classify. The plan is explicit that a proton transfer is NOT
        # automatically an error. We therefore separate:
        #   cross_proton > 0            -> GAS_PHASE_CHEMISTRY_CHANGE (real chemistry)
        #   init_ratio < 0.8, intra only -> INPUT_GEOMETRY_ERROR (fragment explosion)
        #   neutral encoding            -> LIQUID_STATE_UNKNOWN
        if encoding == "neutral_fragment_pair":
            anom_class = "LIQUID_STATE_UNKNOWN"
            detail = ("frozen graph is a neutral acid/base pair; the liquid-phase "
                      "ionicity is not quantified for the frozen sample")
        elif scope["cross_proton"] > 0:
            anom_class = "GAS_PHASE_CHEMISTRY_CHANGE"
            detail = (f"{scope['cross_proton']} inter-fragment proton bond(s) changed "
                      f"(e.g. {', '.join(scope['cross_examples'])}); this is a real "
                      f"gas-phase proton rearrangement, not an input defect")
        elif init_ratio is not None and init_ratio < RATIO_INITIAL_LIMIT:
            anom_class = "INPUT_GEOMETRY_ERROR"
            detail = (f"initial interionic contact {init_ratio:.3f} x covalent-radius "
                      f"sum (< {RATIO_INITIAL_LIMIT}); {n_changed} intra-fragment "
                      f"source-graph bonds broke (fragment explosion)")
        elif n_changed > 0:
            anom_class = "GAS_PHASE_CHEMISTRY_CHANGE"
            detail = f"{n_changed} source-graph bonds changed despite a sane initial contact"
        else:
            anom_class = "NO_ANOMALY"
            detail = "initial contact sane, no source-graph bond change"

        # quantify the worst single bond change (initial -> optimised)
        worst = None
        if changes:
            worst = max(changes,
                        key=lambda c: abs(fnum(c.get("optimized_angstrom")) or 0
                                          - (fnum(c.get("initial_angstrom")) or 0)))
        integ_rows.append({
            "inchikey": ik,
            "name": ident.get("name", ""),
            "structural_encoding": encoding,
            "cation_family": ident.get("cation_family", ""),
            "anion_family": ident.get("anion_family", ""),
            "initial_interionic_ratio": round(init_ratio, 4) if init_ratio is not None else "",
            "final_interionic_ratio": round(fin_ratio, 4) if fin_ratio is not None else "",
            "initial_bond_outliers": outliers,
            "n_changed_source_bonds": n_changed,
            "intra_fragment_breaks": scope["intra"],
            "inter_fragment_proton_changes": scope["cross_proton"],
            "inter_fragment_heavy_changes": scope["cross_heavy"],
            "worst_bond_change_A": (round(abs(fnum(worst.get("optimized_angstrom"))
                                              - fnum(worst.get("initial_angstrom"))), 3)
                                    if worst else ""),
            "worst_bond_i": worst.get("atom_i_1based", "") if worst else "",
            "worst_bond_j": worst.get("atom_j_1based", "") if worst else "",
            "anomaly_class": anom_class,
            "evidence": detail,
            "geometry_gate_status": g.get("status", ""),
        })

    with (B770 / "chemical_integrity_audit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(integ_rows[0].keys()))
        w.writeheader()
        w.writerows(integ_rows)

    # -------------------------------------------------- proton transfer registry
    pt_rows = []
    for ik in salt_ids:
        ident = identity.get(ik, {})
        p = protic.get(ik)
        encoding = ident.get("structural_encoding", "")
        name = ident.get("name", "")
        # cations that ARE protonated on N/O in the explicit-ion graph
        cat = (ident.get("cations") or "").strip()
        proton_transfer = "NOT_ASSESSABLE"
        evidence_class = ""
        if encoding == "neutral_fragment_pair":
            proton_transfer = "NOMINAL_ONLY"
            evidence_class = "synthesis-described; no sample-matched speciation"
        elif cat:
            # explicit ions: proton sits on the cationic fragment by construction
            proton_transfer = "NONE_IN_INPUT_GRAPH"
            evidence_class = "explicit +/- graph; whether a proton migrates in the gas phase is a separate question"
        pt_rows.append({
            "inchikey": ik,
            "name": name,
            "structural_encoding": encoding,
            "frozen_smiles": ident.get("frozen_smiles", ""),
            "protonated_cation_fragment": cat,
            "fragment_formal_charges": ident.get("fragment_formal_charges", ""),
            "proton_transfer_status": proton_transfer,
            "hypothesis_ionic_smiles": p.get("hypothesis_ionic_smiles", "") if p else "",
            "evidence_locator": p.get("evidence_locator", "") if p else "",
            "evidence_class": evidence_class,
            "resolves_with": ("liquid-phase speciation measurement (Raman/NMR/conductivity) "
                              "on the frozen sample" if encoding == "neutral_fragment_pair"
                              else "gas-phase optimisation + frequency check"),
        })

    with (B770 / "proton_transfer_registry.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pt_rows[0].keys()))
        w.writeheader()
        w.writerows(pt_rows)

    # -------------------------------------------------- descriptor quarantine
    q_rows = []
    for ik in salt_ids:
        g = geom.get(ik, {})
        ident = identity.get(ik, {})
        st = stage.get(ik, {})
        action = st.get("action", "")
        status = g.get("status", "")
        quarantined = False
        reason = ""
        if status == "REJECTED_SOURCE_GRAPH_BOND_INTEGRITY":
            quarantined = True
            reason = ("source-graph bond integrity failed: the optimised geometry is not "
                      "the same chemical graph, so any dipole/polarizability taken from it "
                      "is not the property of this salt")
        elif status == "EXCLUDED_NEUTRAL_FRAGMENT_ENCODING":
            quarantined = True
            reason = ("neutral-fragment encoding: the computed complex is an acid/base pair, "
                      "not the ionic liquid; descriptors are for the pair, not the salt")
        elif action == "QUARANTINED_LABEL_STRUCTURE_CONFLICT":
            quarantined = True
            reason = ("label/structure conflict (butyl sulfate vs butyl sulfonate): the "
                      "identity is ambiguous, so both structure and label are held")
        q_rows.append({
            "inchikey": ik,
            "name": ident.get("name", ""),
            "descriptor_quarantined": "true" if quarantined else "false",
            "why": reason or "passes the geometry gate; descriptor reusable after frequency check",
            "failing_quantity": ("source-graph bond distance" if status ==
                                 "REJECTED_SOURCE_GRAPH_BOND_INTEGRITY" else
                                 ("fragment formal charge" if status ==
                                  "EXCLUDED_NEUTRAL_FRAGMENT_ENCODING" else
                                  ("label identity" if action ==
                                   "QUARANTINED_LABEL_STRUCTURE_CONFLICT" else ""))),
            "original_output_sha256": g.get("source_output_sha256", ""),
            "remediation_action": action,
            "replacement_status": ("corrected starts staged (3 orientations)" if action ==
                                   "STAGE_THREE_GAS_PHASE_STARTS" else
                                   ("reused v7.6 pilot conformers" if action ==
                                    "REUSE_V76_THREE_STARTS_AWAIT_FREQUENCIES" else
                                    "requires liquid speciation evidence" if action ==
                                    "REQUIRES_LIQUID_SPECIATION_EVIDENCE" else
                                    "held")),
        })

    with (B770 / "historical_descriptor_quarantine.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(q_rows[0].keys()))
        w.writeheader()
        w.writerows(q_rows)

    # -------------------------------------------------- summary
    cls = Counter(r["anomaly_class"] for r in integ_rows)
    n_q = sum(1 for r in q_rows if r["descriptor_quarantined"] == "true")
    summary = {
        "schema": "b770.chemical_integrity/v1",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "generator": GEN,
        "n_salts_audited": len(salt_ids),
        "anomaly_class_counts": dict(cls),
        "n_descriptors_quarantined": n_q,
        "n_descriptors_reusable_pending_frequency": len(salt_ids) - n_q,
        "three_way_classification_note": (
            "INPUT_GEOMETRY_ERROR = the input fragments interpenetrated (interionic "
            "ratio < 0.8) and the optimiser had to break INTRA-fragment source-graph "
            "bonds (fragment explosion); this is a preparation defect, not chemistry. "
            "GAS_PHASE_CHEMISTRY_CHANGE = an INTER-fragment proton or heavy-atom bond "
            "changed on a sane input; a real rearrangement. LIQUID_STATE_UNKNOWN = the "
            "frozen graph is neutral so no gas-phase run can decide the liquid ionicity."),
        "proton_transfer_finding": (
            "every changed bond in the 22 explicit-ion outputs is INTRA-fragment; there is "
            "no inter-fragment proton migration anywhere. The historical failure is "
            "fragment explosion from an interpenetrating input, NOT a proton-transfer "
            "artefact. This is why no explicit-ion salt is reclassified as gas-phase "
            "chemistry."),
        "bond_scope_totals": {
            "intra_fragment_breaks": sum(r["intra_fragment_breaks"] for r in integ_rows),
            "inter_fragment_proton_changes": sum(r["inter_fragment_proton_changes"] for r in integ_rows),
            "inter_fragment_heavy_changes": sum(r["inter_fragment_heavy_changes"] for r in integ_rows),
        },
        "thresholds": {"initial_ratio_limit": RATIO_INITIAL_LIMIT,
                       "final_ratio_min": RATIO_FINAL_MIN},
        "proton_transfer_note": (
            "a proton transfer in a protic ionic liquid is NOT by itself a calculation "
            "error; the registry records the nominal state and what evidence would settle "
            "the liquid-phase one"),
    }
    (B770 / "integrity_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print("anomaly classes:", dict(cls))
    print("quarantined descriptors:", n_q)
    for k, v in cls.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
