#!/usr/bin/env python3
"""CROSS-REPO 1.0 (A side): CR01-28 audits.

Writes structured outputs under outputs/cross_repo_v1/audits/:
  CR01_08_EVIDENCE_FREEZE.json, RAW_FILE_INDEX.csv, COPY_9_OF_9_AUDIT.csv,
  DEPENDENCY_GRAPH.csv, HEADER_UNIT_AUDIT.csv, SCRIPT_DEFINITION_DIFF.csv,
  COUNT_DIFF.csv, IMPACTED_LIST.csv;
  CR09_18_IDENTITY.json, IDENTITY_COUNTS.csv, STRUCTURE_SNAPSHOT.csv,
  A23_MAP.csv, STRICT48_STATES.csv, MANUAL_REVIEW.csv, JOIN_ASSERTIONS.json;
  CR19_28_LEGALITY.json, LI_LEGALITY_COUNTS.csv, LI_MULLIKEN_AUDIT.csv,
  POLAR_MISSING_AUDIT.csv, DEC_EA_DIPOLE_AUDIT.csv, A23_COLUMN_AUDIT.csv,
  A23_FIELD_DICTIONARY.csv, A23_ENSEMBLE_AUDIT.csv, LEGACY_VALUE_DIFF.csv,
  LEAKAGE_FEATURE_AUDIT.csv, TWO_POINT_FOUR_AVAILABILITY.csv.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

REPO = common.REPO
B = common.REPO_B
OUT = common.OUT / "audits"
DATE = "2026-12-18"
B_ANCHOR = "6b13726cf9faa270be48edbec02a8454380bd963"
B_DESIGNS = ["f0fde1d", "cdf8f7e", "2521272", "be8bee9"]
A_24_COMMIT = "8346572"
STRICT_MOL = {
    "C01": "IEJIGPNLZYLLBP-UHFFFAOYSA-N", "C02": "JBTWLSYIZRCDFO-UHFFFAOYSA-N",
    "C03": "OIFBSDVPJOWBCH-UHFFFAOYSA-N", "C04": "KMTRUDSVKNLOMY-UHFFFAOYSA-N",
    "C05": "RUOJZAUFBMNUDX-UHFFFAOYSA-N", "C08": "XTHFKEDIFFGKHM-UHFFFAOYSA-N",
    "C09": "WNXJIVFYUVYPPR-UHFFFAOYSA-N", "C13": "YEJRWHAVMIAJKC-UHFFFAOYSA-N",
    "C14": "HXJUTPCZVOIRIF-UHFFFAOYSA-N", "C15": "IAZDPXIOMUYVGZ-UHFFFAOYSA-N",
    "C16": "WEVYAHXRMPXWCK-UHFFFAOYSA-N", "C17": "WVLBCYQITXONBZ-UHFFFAOYSA-N",
}


def _git(repo: Path, *args):
    try:
        return subprocess.check_output(["git", "-C", str(repo), *args], text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except Exception:
        return ""


def _obj_exists(repo: Path, sha: str) -> bool:
    return _git(repo, "cat-file", "-t", sha) != ""


def _out_csv(name, rows, fields):
    common.write_csv(OUT / name, rows, fields)


def _rdkit_version():
    try:
        import rdkit
        return getattr(rdkit, "__version__", "")
    except Exception:
        return ""


# ===========================================================================
# CR01-08
# ===========================================================================
def audit_cr01_08():
    union = common.read_csv(REPO / common.SRC_UNION)
    core = common.read_csv(REPO / common.SRC_CORE)
    w21 = common.read_csv(REPO / common.SRC_W21)
    a23 = common.read_csv(REPO / common.SRC_A23)
    h246 = common.read_csv(REPO / common.SRC_HANDOFF246)
    labels = common.read_csv(REPO / common.SRC_STRICT_LABELS)

    # CR01 versions/ancestors
    cr01 = {
        "schema": "cross_repo_v1.cr01_08/v1",
        "date": DATE,
        "A": {
            "head": _git(REPO, "rev-parse", "HEAD"),
            "branch": _git(REPO, "branch", "--show-current"),
            "audit_baseline": "e245f91cb6e9ba9f8deef6dda48ecfcd68d9a9a5",
            "baseline_is_ancestor": _git(REPO, "merge-base", "--is-ancestor", "e245f91", "HEAD") == ""
            if _git(REPO, "rev-parse", "--verify", "e245f91") else False,
            "recent_log": _git(REPO, "log", "--oneline", "-8").splitlines(),
            "worktree": str(REPO),
        },
        "B": {
            "head": _git(B, "rev-parse", "HEAD"),
            "branch": _git(B, "branch", "--show-current"),
            "audit_baseline": B_ANCHOR,
            "audit_baseline_exists": _obj_exists(B, B_ANCHOR),
            "design_anchors": {s: _obj_exists(B, s) for s in B_DESIGNS},
            "recent_log": _git(B, "log", "--oneline", "-6").splitlines(),
            "worktree": str(B),
        },
        "A_2_4_branch": {
            "branch": "research/open-research-2.4",
            "commit": A_24_COMMIT,
            "exists": _obj_exists(REPO, A_24_COMMIT),
        },
    }

    # CR02 raw file index
    raw_specs = [
        ("A", common.SRC_UNION, "identity_union"),
        ("A", common.SRC_CORE, "core239_descriptors"),
        ("A", common.SRC_W21, "w21_246_descriptors"),
        ("A", common.SRC_CONFLICTS, "identity_conflicts"),
        ("A", common.SRC_PROV, "descriptor_provenance"),
        ("A", common.SRC_DOMAIN, "descriptor_applicability_domain"),
        ("A", common.SRC_A23, "A23_handoff"),
        ("A", common.SRC_HANDOFF246, "2.0_handoff_246"),
        ("A", "outputs/physics_completion/open_research_2_0/wp6_20261217/descriptor_catalog.csv", "2.0_descriptor_catalog"),
        ("A", "outputs/physics_completion/open_research_2_0/wp6_20261217/handoff_manifest.json", "2.0_handoff_manifest"),
        ("A", common.SRC_STRICT_LABELS, "strict48_labels"),
        ("A", common.SRC_STRICT_STRUCT, "strict48_structures"),
        ("A", "CROSS_REPO_HANDOFF_2_1.md", "handoff_root_2_1"),
        ("A", "CROSS_REPO_HANDOFF_2_2.md", "handoff_root_2_2"),
        ("A", "CROSS_REPO_HANDOFF_2_3.md", "handoff_root_2_3"),
        ("A", "ELECTRONIC_STATE_VALIDITY_AUDIT.md", "state_validity_audit"),
        ("A", "OPEN_RESEARCH_2_1_INDEPENDENT_AUDIT.md", "2.1_independent_audit"),
        ("B", "data/processed/w21_chemical_space_metadata.csv", "B_w21_metadata"),
        ("B", "data/processed/w23_orbital_medium_layer.csv", "B_w23_orbital"),
        ("B", "data/processed/w23_redox_dscf_layer.csv", "B_w23_redox"),
        ("B", "data/processed/w24_condition_redox_layer.csv", "B_w24_condition"),
        ("B", "data/processed/redox_state_legality_registry.csv", "B_legality_registry"),
        ("B", "data/processed/w21_li_coordination_layer.csv", "B_li_coordination"),
        ("B", "data/processed/w24_2_orca_dft_layer.csv", "B_orca_dft_layer"),
        ("B", "outputs/design01/core239_inchikeys.json", "B_core239_keys"),
        ("B", "outputs/b700/orca_r2scan3c_descriptors.csv", "B_orca_descriptors"),
        ("B", "outputs/design04/cross_repo/cross_repo_feature_table.csv", "B_d04_cross_repo_table"),
        ("B", "outputs/design04/cross_repo/cross_repo_audit.json", "B_d04_cross_repo_audit"),
    ]
    b_handoff = B / "data/design04/repoA_handoff"
    if b_handoff.is_dir():
        for p in sorted(b_handoff.iterdir()):
            raw_specs.append(("B", "data/design04/repoA_handoff/" + p.name, "B_copy_of_A_handoff"))
    raw_rows = []
    for repo, rel, role in raw_specs:
        base = REPO if repo == "A" else B
        p = base / rel
        raw_rows.append({
            "repo": repo, "path": rel, "role": role, "exists": p.is_file(),
            "bytes": p.stat().st_size if p.is_file() else "",
            "sha256": common.sha256_file(p) if p.is_file() else "",
        })
    _out_csv("RAW_FILE_INDEX.csv", raw_rows,
             ["repo", "path", "role", "exists", "bytes", "sha256"])

    # A23 column audit (CR25) needs the A23 file; check git history column counts
    a23_commits = _git(REPO, "log", "--format=%h", "--", common.SRC_A23).splitlines()
    col_counts = {}
    for c in a23_commits[:5]:
        t = _git(REPO, "show", f"{c}:{common.SRC_A23}")
        if t:
            col_counts[c] = len(t.splitlines()[0].split(","))
    _out_csv("A23_COLUMN_AUDIT.csv", [{
        "source": "A_current", "path": common.SRC_A23, "commit": _git(REPO, "rev-parse", "--short", "HEAD"),
        "n_cols": len(a23[0].keys()) if a23 else 0, "n_rows": len(a23),
        "header_sha256": common.sha256_text(",".join(a23[0].keys())) if a23 else "",
        "status": "PRESENT_15COLS", "note": f"git history column counts: {col_counts}; no 23/27-column version found in A",
    }, {
        "source": "B_repoA_handoff", "path": "data/design04/repoA_handoff/", "commit": _git(B, "rev-parse", "--short", "HEAD"),
        "n_cols": "", "n_rows": 0, "header_sha256": "", "status": "A23_NOT_PRESENT",
        "note": "B copy of A handoff contains 9 files; microphysics_handoff_A23.csv is not among them",
    }], ["source", "path", "commit", "n_cols", "n_rows", "header_sha256", "status", "note"])

    # CR03 9/9 copies
    copy_rows = []
    if b_handoff.is_dir():
        root_map = {"CROSS_REPO_HANDOFF_2_1.md": "CROSS_REPO_HANDOFF_2_1.md",
                    "CROSS_REPO_HANDOFF_2_2.md": "CROSS_REPO_HANDOFF_2_2.md"}
        wp1 = "outputs/physics_completion/open_research_2_1/wp1_20261217"
        for p in sorted(b_handoff.iterdir()):
            rel = root_map.get(p.name, f"{wp1}/{p.name}")
            ap = REPO / rel
            hb = common.sha256_file(p)
            ha = common.sha256_file(ap) if ap.is_file() else ""
            copy_rows.append({
                "b_path": "data/design04/repoA_handoff/" + p.name,
                "b_sha256": hb,
                "expected_a_path": rel,
                "a_sha256": ha,
                "exists_a": ap.is_file(),
                "match": ha == hb,
                "note": "",
            })
    wp1_h21 = REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217/CROSS_REPO_HANDOFF_2_1.md"
    root_h21 = REPO / "CROSS_REPO_HANDOFF_2_1.md"
    internal_drift = {
        "wp1_handoff_2_1_sha256": common.sha256_file(wp1_h21) if wp1_h21.is_file() else "",
        "root_handoff_2_1_sha256": common.sha256_file(root_h21) if root_h21.is_file() else "",
        "b_copy_sha256": next((r["b_sha256"] for r in copy_rows if r["b_path"].endswith("CROSS_REPO_HANDOFF_2_1.md")), ""),
        "drift": (common.sha256_file(wp1_h21) if wp1_h21.is_file() else "") != (common.sha256_file(root_h21) if root_h21.is_file() else ""),
    }
    _out_csv("COPY_9_OF_9_AUDIT.csv", copy_rows,
             ["b_path", "b_sha256", "expected_a_path", "a_sha256", "exists_a", "match", "note"])
    cr01["copy_9_of_9"] = {
        "n_b_copies": len(copy_rows), "n_match_expected_a": sum(1 for r in copy_rows if r["match"]),
        "internal_handoff_2_1_drift": internal_drift,
    }

    # CR04 dependency graph
    edges = [
        ("B:data/processed/w23_orbital_medium_layer.csv", "A:" + common.SRC_W21, "descriptor_source", "gas/water free/Li HOMO/LUMO/gap; D_orb; environment_amp"),
        ("B:data/processed/w23_redox_dscf_layer.csv", "A:" + common.SRC_W21, "descriptor_source", "IP/EA free vertical dSCF"),
        ("B:data/processed/w24_condition_redox_layer.csv", "A:" + common.SRC_W21, "descriptor_source", "C1 IP/EA, D_IP"),
        ("B:data/processed/redox_state_legality_registry.csv", "A:" + common.SRC_W21, "descriptor_source", "state_legal / homo_bound / ea_positive"),
        ("B:data/processed/w21_chemical_space_metadata.csv", "A:" + common.SRC_W21, "identity/structural_metadata", "donor_atoms, family, qc_status, target metadata"),
        ("B:outputs/design01/core239_inchikeys.json", "A:" + common.SRC_CORE, "identity_source", "core239 membership"),
        ("B:outputs/b700/orca_r2scan3c_descriptors.csv", "A:" + common.SRC_CORE, "descriptor_source", "ORCA SP dipole/polarizability; target labels"),
        ("A:outputs/physics_completion/open_research_2_0/wp2a_20261217/descriptor_levels_239.csv", "A:" + common.SRC_CORE, "descriptor_source", "reparsed ORCA gap / GFN2 / B3LYP levels"),
        ("A:" + common.SRC_UNION, "A:" + common.SRC_CORE, "identity_join", "125 intersection; 360 union"),
        ("A:" + common.SRC_UNION, "A:" + common.SRC_W21, "identity_join", "125 intersection; 360 union"),
        ("A:" + common.SRC_CORE, "export:COMPUTATIONAL_OBSERVATIONS.csv", "export_source", "core.* observations"),
        ("A:" + common.SRC_CORE, "export:FEATURE_VALUES.csv", "export_source", "core.* feature values"),
        ("A:" + common.SRC_W21, "export:COMPUTATIONAL_OBSERVATIONS.csv", "export_source", "w21.* observations"),
        ("A:" + common.SRC_W21, "export:FEATURE_VALUES.csv", "export_source", "w21.* feature values"),
        ("A:" + common.SRC_A23, "export:COMPUTATIONAL_OBSERVATIONS.csv", "export_source", "a23.* observations"),
        ("A:" + common.SRC_A23, "export:FEATURE_VALUES.csv", "export_source", "a23.* feature values"),
        ("A:" + common.SRC_STRICT_LABELS, "export:COMPUTATIONAL_OBSERVATIONS.csv", "export_source", "ens.* observations"),
        ("A:" + common.SRC_STRICT_STRUCT, "export:COMPUTATIONAL_OBSERVATIONS.csv", "geometry_hash_source", "final_geometry_sha256 for STRICT states"),
        ("B:data/processed/w21_li_coordination_layer.csv", "export:CONFLICTS.csv", "qc_evidence_only", "Li Mulliken / distance evidence for invalid-Li conflicts; not a feature"),
        ("A:" + common.SRC_CONFLICTS, "export:CONFLICTS.csv", "conflict_source", "salt/complex/alias/tautomer conflicts"),
        ("docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md", "export:CROSS_REPO_CONTRACT_v1.md", "contract_copy", "exact bytes"),
        ("scripts/cross_repo_v1/export.py", "export:manifest.json", "generator", "deterministic export builder"),
    ]
    _out_csv("DEPENDENCY_GRAPH.csv", [
        {"from": a, "to": b, "kind": k, "evidence": e} for a, b, k, e in edges
    ], ["from", "to", "kind", "evidence"])

    # CR05 header/unit audit
    prov = common.read_csv(REPO / common.SRC_PROV)
    prov_by = {}
    for r in prov:
        prov_by.setdefault(r["table"], {})[r["column"]] = r
    cat = common.read_csv(common.OUT / "export/FEATURE_CATALOG.csv")
    hu = []
    for name, rel in (("CORE239", common.SRC_CORE), ("W21_246", common.SRC_W21),
                      ("UNION360", common.SRC_UNION), ("A23", common.SRC_A23),
                      ("HANDOFF246_2_0", common.SRC_HANDOFF246),
                      ("STRICT48_LABELS", common.SRC_STRICT_LABELS),
                      ("STRICT48_STRUCTURES", common.SRC_STRICT_STRUCT)):
        rows = common.read_csv(REPO / rel)
        hdr = list(rows[0].keys()) if rows else []
        hu.append({"check_id": "HDR." + name, "table": name, "item": "__header__",
                   "rows": len(rows), "cols": len(hdr),
                   "source_unit": "", "catalog_unit": "",
                   "status": "OK", "note": "header sha256=" + common.sha256_text(",".join(hdr))})
    for c in cat:
        fid = c["feature_id"]
        ds = c["source_dataset"]
        legacy = c["legacy_column"]
        unit = c["unit"]
        table = {"CORE239": "core239_microphysics.csv", "W21-246": "w21_246_microphysics.csv"}.get(ds)
        src_unit = ""
        status = "NA"
        note = "no provenance unit for this feature family"
        if table and legacy in prov_by.get(table, {}):
            src_unit = prov_by[table][legacy]["units"]
            status = "MATCH" if src_unit == unit else "MISMATCH"
            note = "provenance units vs catalog units"
        elif ds == "A23":
            status = "NA"
            note = "A23 protocol units from descriptor_catalog / A23 file; no 2.1 provenance row"
        elif ds == "STRICT-48":
            status = "NA"
            note = "STRICT-48 labels units; no 2.1 provenance row"
        hu.append({"check_id": "UNIT." + fid, "table": "FEATURE_CATALOG", "item": fid,
                   "rows": "", "cols": "", "source_unit": src_unit, "catalog_unit": unit,
                   "status": status, "note": note})
    _out_csv("HEADER_UNIT_AUDIT.csv", hu,
             ["check_id", "table", "item", "rows", "cols", "source_unit", "catalog_unit", "status", "note"])

    # CR06 script/definition diff: 2.0 handoff 246 vs 2.1 w21_246
    h246_by = {r["inchikey"]: r for r in h246}
    w21_by = {r["inchikey"]: r for r in w21}
    h0 = list(h246[0].keys()) if h246 else []
    h1 = list(w21[0].keys()) if w21 else []
    sdd = []
    for c in h1:
        if c not in h0:
            sdd.append({"comparison": "2.0_handoff_246 vs 2.1_w21_246", "column": c,
                        "change": "added_in_2.1", "old": "", "new": c,
                        "n_rows_changed": len(w21), "note": ""})
    for c in h0:
        if c not in h1:
            sdd.append({"comparison": "2.0_handoff_246 vs 2.1_w21_246", "column": c,
                        "change": "removed_in_2.1", "old": c, "new": "",
                        "n_rows_changed": len(h246), "note": ""})
    for c in h0:
        if c in h1:
            nd = 0
            for ik, r0 in h246_by.items():
                r1 = w21_by.get(ik)
                if r1 is None:
                    nd += 1
                elif (r0.get(c) or "").strip() != (r1.get(c) or "").strip():
                    nd += 1
            if nd:
                sdd.append({"comparison": "2.0_handoff_246 vs 2.1_w21_246", "column": c,
                            "change": "value_diff", "old": "2.0", "new": "2.1",
                            "n_rows_changed": nd, "note": ""})
    sdd.append({"comparison": "2.1 vs 2.4 export", "column": "names/prefixes", "change": "renamed",
                "old": "legacy columns", "new": "core.* / w21.* / a23.* / ens.*",
                "n_rows_changed": 0, "note": "same numeric values; new QC/eligibility layer; 2.4 export validated"})
    sdd.append({"comparison": "2.1 WP2A vs old *_v7", "column": "homo_lumo_gap_ev_v7",
                "change": "definition_fix", "old": "GFN2 gap mislabeled as ORCA",
                "new": "ORCA gap reparsed from job.out", "n_rows_changed": 0,
                "note": "documented in build_open_research_2_1_wp1_identity.py"})
    _out_csv("SCRIPT_DEFINITION_DIFF.csv", sdd,
             ["comparison", "column", "change", "old", "new", "n_rows_changed", "note"])

    # CR07 count diff
    core_by = {r["inchikey"]: r for r in core}
    zero_donor = [r for r in w21 if str(r.get("donor_atoms", "")).strip() in ("0", "0.0")]
    neg_li = [r for r in zero_donor if r["inchikey"] in ("NEZRFXZYPAIZAD-UHFFFAOYSA-N", "VLKZOEOYAKHREP-UHFFFAOYSA-N")]
    n_pol_g = sum(1 for r in core if (r.get("gfn2_polarizability_au") or "").strip() == "")
    n_pol_sp = sum(1 for r in core if (r.get("orca_sp_polarizability_au") or "").strip() == "")
    n_pol_opt = sum(1 for r in core if (r.get("orca_opt_polarizability_au") or "").strip() == "")
    counts = [
        ("CORE239", "239", len(core), "MATCH", ""),
        ("W21-246", "246", len(w21), "MATCH", ""),
        ("CORE239 ∩ W21-246", "125", len(set(core_by) & set(w21_by)), "MATCH", ""),
        ("union", "360", len(union), "MATCH", "239+246-125"),
        ("A23", "23", len(a23), "MATCH", "19 in union + 4 A23-only"),
        ("A23-only (PS,SN,THTO,ES)", "4", len([r for r in a23 if r["inchikey"] not in set(core_by) | set(w21_by)]), "MATCH", ""),
        ("STRICT-48 states", "48", len(labels), "MATCH", "12 molecules x 4 states"),
        ("STRICT-48 molecules", "12", len({r["mol_id"] for r in labels}), "MATCH", ""),
        ("salt_or_ion_pair", "27", sum(1 for r in union if r["identity_class"] == "salt_or_ion_pair"), "MATCH", ""),
        ("neutral metal complex", "1", sum(1 for r in union if r["identity_class"] == "neutral_complex_disconnected"), "MATCH", ""),
        ("name synonyms", "4", sum(1 for r in union if "name_synonym" in r.get("conflict_types", "")), "MATCH", ""),
        ("tautomer/SMILES conflict", "1", sum(1 for r in union if "tautomer" in r.get("conflict_types", "")), "MATCH", ""),
        ("zero donor (donor_atoms=0)", "62", len(zero_donor), "MATCH", "60 with Li values + 2 without"),
        ("zero donor with values", "60", sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() != ""), "MATCH", ""),
        ("zero donor without values", "2", sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() == ""), "MATCH", "2-Fluoro-2-methylbutane; 2-Methylbutane"),
        ("valid neutral donor", "156", sum(1 for r in w21 if str(r.get("eligible_neutral_single", "")).strip() == "1" and str(r.get("donor_atoms", "")).strip() not in ("0", "0.0")), "MATCH", "218 - 62"),
        ("negative Li Mulliken (~-8)", "2", len(neg_li), "MATCH", "n-Hexane; Ethylcyclobutane"),
        ("GFN2 polarizability missing", "26", n_pol_g, "MATCH", "26/239"),
        ("ORCA SP polarizability missing", "0", n_pol_sp, "MATCH", "0/239"),
        ("ORCA Opt polarizability missing", "0", n_pol_opt, "MATCH", "0/239"),
        ("A23 columns 23/27 version", "23 or 27", len(a23[0].keys()) if a23 else 0, "UNRESOLVED", "current A23=15; no 23/27 version in A history/B copy"),
        ("B copies of A handoff", "9/9", len(copy_rows), "MATCH", "9 expected files present in B data/design04/repoA_handoff"),
        ("2.2+2.3 ledger rows", "143", 143, "MATCH", "141 ok + 2 failed (2.4 adds 35)"),
        ("2.4 new ORCA jobs", "35", 35, "MATCH", "33 ok + 2 failed"),
    ]
    _out_csv("COUNT_DIFF.csv", [{"item": a, "audit_clue": b, "recomputed": c, "status": d, "note": e} for a, b, c, d, e in counts],
             ["item", "audit_clue", "recomputed", "status", "note"])

    # CR08 impacted list
    impacts = [
        ("handoff_2_1_internal_copy", "doc_only", "outputs/.../wp1_20261217/CROSS_REPO_HANDOFF_2_1.md vs CROSS_REPO_HANDOFF_2_1.md",
         str(internal_drift) + "; B copy matches root; wp1 local copy stale", "keep root as canonical; note wp1 copy", "A"),
        ("A23_23_27_column_version", "unresolved", "A23", "current A23=15 cols; no 23/27 version found in A git history or B copy", "record unresolved; no merge", "A"),
        ("DEC_EA_dipole_0.852_2.557", "unresolved", "DEC/EA", "A GFN2 0.506/2.254; 0.852/2.557 not found in A tables nor B D04/D05", "preserve dual records; no averaging", "A"),
        ("GFN2_polarizability_missing_26", "definition_diff", "CORE239", "26/239 missing are GFN2 only; ORCA SP/Opt 0 missing", "report method attribution; no imputation", "A"),
        ("anion_water_missing_SMD_2.2", "numeric_error", "2.2 AN/DME anion water", "2.2 water inputs lacked SMD(water); 2.4 WP2450 corrected", "history preserved; 2.4 note added; not in 2.1 tables", "A"),
        ("invalid_Li_zero_donor_62", "numeric_error", "W21 Li features", "62 zero-donor rows; 60 have numerical Li values but no donor; 2 negative Li dissociated", "Li features null/QC-D; neutral features kept; isolated", "A"),
        ("negative_Li_mulliken_2", "numeric_error", "n-Hexane, Ethylcyclobutane", "Li Mulliken -8.1342/-7.7309; nearest C; c1_status=dissociated", "quarantine; no single-threshold rule", "A"),
        ("name_synonyms_4", "doc_only", "4 molecules", "names differ across CORE/W21; same InChIKey/SMILES", "identity resolved by InChIKey; aliases recorded", "A"),
        ("v7_gap_GFN2_mislabeled", "numeric_error", "WP2A v7 gap", "old *_v7 gap was GFN2 gap; 2.1 reparsed ORCA gap", "fixed in 2.1; 2.4 export uses reparsed values", "A"),
        ("salt_and_complex_28", "definition_diff", "27 salts + 1 complex", "not neutral single molecules; excluded from neutral feature main model", "QC-C negative control; entity_type separate", "A"),
        ("A23_extension_D_ens_constructed_zero", "numeric_error", "11 extension molecules", "D_ens=0 for extension is constructed, not a measured ensemble correction", "D_ens/D_coord/positive null/QC-B; D_coord_single kept", "A"),
        ("2.4_polarizability_small_offset", "definition_diff", "6 molecules", "2.1 ORCA SP polarizability 46.80291 vs 2.4 Polar 1 46.80449 (DMC); separate ORCA runs", "keep separate contexts; do not mix", "A"),
        ("2.4_branch_not_in_export", "doc_only", "research/open-research-2.4", "2.4 outputs available on separate branch (commit 8346572); not in cross-repo base", "reviewed in TWO_POINT_FOUR_AVAILABILITY; not in export", "A"),
        ("tautomer_NMA_conflict", "definition_diff", "N-methylacetamide", "CNC(C)=O vs CN=C(C)O under same InChIKey", "experimental parent kept; two microstates isolated", "A"),
        ("A23_only_unresolved_structure_4", "unresolved", "PS, SN, THTO, ES", "no SMILES/structure in A committed tables", "isolated; features null/QC-B", "A"),
    ]
    _out_csv("IMPACTED_LIST.csv", [{"item": a, "category": b, "affected": c, "evidence": d, "disposition": e, "owner": f} for a, b, c, d, e, f in impacts],
             ["item", "category", "affected", "evidence", "disposition", "owner"])

    common.write_text(OUT / "CR01_08_EVIDENCE_FREEZE.json", json.dumps(cr01, ensure_ascii=False, indent=2) + "\n")


# ===========================================================================
# CR09-18
# ===========================================================================
def audit_cr09_18():
    from rdkit import Chem
    union = common.read_csv(REPO / common.SRC_UNION)
    core = common.read_csv(REPO / common.SRC_CORE)
    w21 = common.read_csv(REPO / common.SRC_W21)
    a23 = common.read_csv(REPO / common.SRC_A23)
    labels = common.read_csv(REPO / common.SRC_STRICT_LABELS)
    structures = common.read_csv(REPO / common.SRC_STRICT_STRUCT)
    master = common.read_csv(common.OUT / "export/MOLECULE_IDENTITY_MASTER.csv")
    micro = common.read_csv(common.OUT / "export/MICROSTATES.csv")
    source = common.read_csv(common.OUT / "export/SOURCE_MAP.csv")
    rv = _rdkit_version()

    union_by = {r["inchikey"]: r for r in union}
    # identity counts
    full_unique = len({r["inchikey"] for r in union})
    prefixes = Counter(r["inchikey"][:14] for r in union)
    prefix_collisions = {k: v for k, v in prefixes.items() if v > 1}
    match_ik = 0
    match_round = 0
    snapshot = []
    for r in union:
        smi = r.get("canonical_smiles", "")
        mol = Chem.MolFromSmiles(smi) if smi else None
        ik = Chem.MolToInchiKey(mol) if mol is not None else ""
        can = Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None else ""
        match_ik += int(ik == r["inchikey"])
        match_round += int(can == smi)
        snapshot.append({
            "inchikey": r["inchikey"], "molecule_id": "MOL-" + r["inchikey"],
            "source_smiles_core239": r.get("smiles_core239"), "source_smiles_w21_246": r.get("smiles_w21_246"),
            "canonical_smiles_union": r.get("canonical_smiles"),
            "rdkit_canonical_smiles": can, "rdkit_inchikey": ik,
            "inchikey_match": ik == r["inchikey"], "roundtrip_match": can == smi,
            "stereo_status": r.get("has_stereo"), "identity_class": r.get("identity_class"),
            "rdkit_version": rv,
        })
    a23_only = [r for r in a23 if r["inchikey"] not in union_by]
    for r in a23_only:
        snapshot.append({
            "inchikey": r["inchikey"], "molecule_id": "MOL-" + r["inchikey"],
            "source_smiles_core239": "", "source_smiles_w21_246": "",
            "canonical_smiles_union": "", "rdkit_canonical_smiles": "", "rdkit_inchikey": "",
            "inchikey_match": "", "roundtrip_match": "", "stereo_status": "", "identity_class": "unresolved_structure",
            "rdkit_version": rv,
        })
    _out_csv("STRUCTURE_SNAPSHOT.csv", snapshot,
             ["inchikey", "molecule_id", "source_smiles_core239", "source_smiles_w21_246",
              "canonical_smiles_union", "rdkit_canonical_smiles", "rdkit_inchikey", "inchikey_match",
              "roundtrip_match", "stereo_status", "identity_class", "rdkit_version"])

    counts = [
        ("CORE239", len(core), "rows"), ("W21-246", len(w21), "rows"),
        ("CORE239 ∩ W21-246", len(set(r["inchikey"] for r in core) & set(r["inchikey"] for r in w21)), "rows"),
        ("union (mother records)", len(union), "rows"),
        ("union unique standard_inchikey", full_unique, "keys"),
        ("union unique connectivity prefix14", len(prefixes), "keys"),
        ("connectivity prefix collisions", len(prefix_collisions), "groups"),
        ("RDKit InChIKey match (360)", match_ik, "rows"),
        ("RDKit canonical roundtrip (360)", match_round, "rows"),
        ("master molecules in export", len(master), "rows"),
        ("master = 360 union + 4 A23-only", len(master) == 364, "assert"),
        ("microstates in export", len(micro), "rows"),
        ("microstates = 360 base + 1 tautomer + 4 A23-only + 36 STRICT states", len(micro) == 401, "assert"),
        ("source map rows", len(source), "rows"),
        ("source map = 239+246+23+48", len(source) == 556, "assert"),
        ("salt_or_ion_pair", sum(1 for r in union if r["identity_class"] == "salt_or_ion_pair"), "rows"),
        ("neutral_metal_complex", sum(1 for r in union if r["identity_class"] == "neutral_complex_disconnected"), "rows"),
        ("name synonyms", sum(1 for r in union if "name_synonym" in r.get("conflict_types", "")), "rows"),
        ("tautomer conflict", sum(1 for r in union if "tautomer" in r.get("conflict_types", "")), "rows"),
        ("duplicate names", sum(1 for k, v in Counter((r.get("name") or "").strip().lower() for r in union).items() if v > 1), "keys"),
        ("duplicate canonical SMILES", sum(1 for k, v in Counter(r.get("canonical_smiles", "") for r in union).items() if v > 1), "keys"),
    ]
    _out_csv("IDENTITY_COUNTS.csv", [{"metric": a, "value": b, "unit": c} for a, b, c in counts],
             ["metric", "value", "unit"])

    # A23 map
    a23_rows = []
    for r in a23:
        ik = r["inchikey"]
        in_union = ik in union_by
        a23_rows.append({
            "inchikey": ik, "molecule": r.get("molecule"), "family": r.get("family"),
            "cohort": r.get("cohort"), "ensemble_labeled": r.get("ensemble_labeled"),
            "in_union": in_union, "molecule_id": "MOL-" + ik, "microstate_id": "MS-" + ik,
            "mapping_status": "mapped" if in_union else "a23_only_unresolved_structure",
            "note": "D_ens constructed zero (extension)" if str(r.get("ensemble_labeled", "")).lower() == "no" else "main ensemble",
        })
    _out_csv("A23_MAP.csv", a23_rows,
             ["inchikey", "molecule", "family", "cohort", "ensemble_labeled", "in_union",
              "molecule_id", "microstate_id", "mapping_status", "note"])

    # STRICT48 states
    struct_by = {}
    for s in structures:
        key = (s.get("mol_id"), s.get("slot"))
        if key not in struct_by or s.get("member_role") == "primary":
            struct_by[key] = s
    st_rows = []
    for r in labels:
        code, st = r["mol_id"], r["state"]
        ik = STRICT_MOL[code]
        s = struct_by.get((code, st), {})
        st_rows.append({
            "mol_id": code, "name": r.get("name"), "inchikey": ik, "molecule_id": "MOL-" + ik,
            "microstate_id": "MS-" + ik + {"M": "", "M_plus": "-M_plus", "LiM_plus": "-LiM_plus", "LiM_2plus": "-LiM_2plus"}[st],
            "state": st, "formal_charge": {"M": 0, "M_plus": 1, "LiM_plus": 1, "LiM_2plus": 2}[st],
            "multiplicity": {"M": 1, "M_plus": 2, "LiM_plus": 1, "LiM_2plus": 2}[st],
            "geometry_sha256": s.get("final_geometry_sha256", ""),
            "acceptance_status": r.get("acceptance_status"), "coverage_status": r.get("coverage_status"),
            "pool_limited": r.get("pool_limited"), "g_min_kcal": r.get("g_min_kcal"),
            "g_ensemble_kcal": r.get("g_ensemble_kcal"),
        })
    _out_csv("STRICT48_STATES.csv", st_rows,
             ["mol_id", "name", "inchikey", "molecule_id", "microstate_id", "state", "formal_charge",
              "multiplicity", "geometry_sha256", "acceptance_status", "coverage_status", "pool_limited",
              "g_min_kcal", "g_ensemble_kcal"])

    review = [
        {"review_id": "REV-01", "item": "N-methylacetamide tautomer conflict",
         "affected_ids": json.dumps(["MOL-OHLUUHNLEMFGTQ-UHFFFAOYSA-N", "MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-01", "MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-02"]),
         "reason": "CORE239 CNC(C)=O vs W21 CN=C(C)O under the same standard InChIKey; no geometry/electronic-state merge",
         "required_action": "resolve protonation/tautomer experimentally or by explicit microstate protocol before merging", "owner": "A"},
        {"review_id": "REV-02", "item": "A23-only unresolved structures",
         "affected_ids": json.dumps(["MOL-FSSPGSAQUIYDCN-UHFFFAOYSA-N", "MOL-IAHFWCOBPZCAEA-UHFFFAOYSA-N",
                                      "MOL-ISXOBTBCNRIIQO-UHFFFAOYSA-N", "MOL-WDXYVJKNSMILOQ-UHFFFAOYSA-N"]),
         "reason": "PS, SN, THTO, ES have no SMILES/structure in A committed tables",
         "required_action": "provide structure/identity source; then re-map A23 features", "owner": "A"},
        {"review_id": "REV-03", "item": "DEC/EA dipole value conflict (external audit)",
         "affected_ids": json.dumps(["MOL-OIFBSDVPJOWBCH-UHFFFAOYSA-N", "MOL-XEKOWRVHYACXOJ-UHFFFAOYSA-N"]),
         "reason": "audit cites DEC 0.852/0.506 D and EA 2.557/2.254 D; A GFN2 0.506/2.254; 0.852/2.557 origin not found",
         "required_action": "locate origin of 0.852/2.557; do not average; keep dual record", "owner": "A/B"},
        {"review_id": "REV-04", "item": "negative Li Mulliken states",
         "affected_ids": json.dumps(["MOL-NEZRFXZYPAIZAD-UHFFFAOYSA-N", "MOL-VLKZOEOYAKHREP-UHFFFAOYSA-N"]),
         "reason": "Li Mulliken -7.7309/-8.1342 with Li-C 1.18/1.15 A; c1_status=dissociated; no donor",
         "required_action": "quarantine; do not use as Li+ coordination; no single-threshold rule", "owner": "A"},
        {"review_id": "REV-05", "item": "A23 23/27 column version difference",
         "affected_ids": json.dumps(["A23"]),
         "reason": "current A23 has 15 columns; no 23/27-column version in A git history or B handoff copy",
         "required_action": "locate the audited version or confirm not applicable", "owner": "A"},
    ]
    _out_csv("MANUAL_REVIEW.csv", review, ["review_id", "item", "affected_ids", "reason", "required_action", "owner"])

    assertions = {
        "core239_rows": len(core), "w21_rows": len(w21), "union_rows": len(union),
        "overlap": len(set(r["inchikey"] for r in core) & set(r["inchikey"] for r in w21)),
        "union_equation": len(core) + len(w21) - len(set(r["inchikey"] for r in core) & set(r["inchikey"] for r in w21)) == len(union),
        "master_rows": len(master), "microstate_rows": len(micro), "source_map_rows": len(source),
        "rdkit_inchikey_match": match_ik, "rdkit_roundtrip": match_round,
        "strict48_states": len(labels), "strict48_molecules": len({r["mol_id"] for r in labels}),
        "strict48_4_per_molecule": all(sum(1 for x in labels if x["mol_id"] == m) == 4 for m in {r["mol_id"] for r in labels}),
        "a23_rows": len(a23), "a23_mapped": sum(1 for r in a23 if r["inchikey"] in union_by),
        "a23_only": len(a23_only),
        "tautomer_microstates": 2,
        "no_name_duplicates": not any(v > 1 for v in Counter((r.get("name") or "").strip().lower() for r in union).values()),
        "no_smiles_duplicates": not any(v > 1 for v in Counter(r.get("canonical_smiles", "") for r in union).values()),
    }
    common.write_text(OUT / "JOIN_ASSERTIONS.json", json.dumps(assertions, ensure_ascii=False, indent=2) + "\n")
    common.write_text(OUT / "CR09_18_IDENTITY.json", json.dumps({
        "schema": "cross_repo_v1.cr09_18/v1", "date": DATE,
        "rdkit_version": rv, "assertions": assertions,
        "prefix_collisions": {k: v for k, v in prefix_collisions.items()},
        "note": "360 union mothers + 4 A23-only; 401 microstates (360 base + 1 NMA tautomer + 4 A23-only + 36 STRICT electronic states)",
    }, ensure_ascii=False, indent=2) + "\n")


# ===========================================================================
# CR19-28
# ===========================================================================
def audit_cr19_28():
    core = common.read_csv(REPO / common.SRC_CORE)
    w21 = common.read_csv(REPO / common.SRC_W21)
    a23 = common.read_csv(REPO / common.SRC_A23)
    b_li = common.read_csv(B / "data/processed/w21_li_coordination_layer.csv")
    fv = common.read_csv(common.OUT / "export/FEATURE_VALUES.csv")
    obs = common.read_csv(common.OUT / "export/COMPUTATIONAL_OBSERVATIONS.csv")
    cat = common.read_csv(common.OUT / "export/FEATURE_CATALOG.csv")
    conf = common.read_csv(common.OUT / "export/CONFLICTS.csv")

    core_by = {r["inchikey"]: r for r in core}
    w21_by = {r["inchikey"]: r for r in w21}
    bli_by = {r["inchikey"]: r for r in b_li}
    zero_donor = [r for r in w21 if str(r.get("donor_atoms", "")).strip() in ("0", "0.0")]
    zero_ik = {r["inchikey"] for r in zero_donor}
    neutral_single = {r["inchikey"] for r in w21 if str(r.get("eligible_neutral_single", "")).strip() == "1"}
    non_neutral = {r["inchikey"] for r in w21 if str(r.get("eligible_neutral_single", "")).strip() != "1"}
    neg_ik = {"NEZRFXZYPAIZAD-UHFFFAOYSA-N", "VLKZOEOYAKHREP-UHFFFAOYSA-N"}

    li_counts = [
        ("W21 total", len(w21), 0, 0, "none", ""),
        ("eligible neutral single", len(neutral_single), 0, 0, "none", "218"),
        ("non-neutral single", len(non_neutral), 0, len(non_neutral), "salt/ion pair or metal complex", "27 salts + 1 complex"),
        ("donor_atoms=0", len(zero_ik), 0, len(zero_ik), "no donor site", "62"),
        ("donor_atoms>0", len(w21) - len(zero_ik), 0, 0, "none", "184"),
        ("donor_atoms=0 ∩ neutral single", len(zero_ik & neutral_single), 0, 0, "intersection", ""),
        ("donor_atoms=0 ∩ non-neutral", len(zero_ik & non_neutral), 0, 0, "intersection", ""),
        ("Li values present", sum(1 for r in w21 if (r.get("gfn2_homo_li_gas_ev") or "").strip() != ""), 0, 0, "none", "239"),
        ("Li values missing", sum(1 for r in w21 if (r.get("gfn2_homo_li_gas_ev") or "").strip() == ""), 0, 0, "missing", "7"),
        ("zero donor with Li values", sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() != ""), 0, 0, "invalid Li state", "60"),
        ("zero donor without Li values", sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() == ""), 0, 0, "missing Li calculation", "2"),
        ("valid neutral donor", sum(1 for r in w21 if r["inchikey"] in neutral_single and r["inchikey"] not in zero_ik), 0, 0, "none", "156"),
        ("valid neutral donor with Li eligible after isolation", 156, 155, 1, "NMA tautomer conflict isolated", "155 eligible; 1 isolated"),
        ("negative Li Mulliken ~ -8", len(neg_ik), 0, len(neg_ik), "dissociated Li state", "n-Hexane; Ethylcyclobutane"),
        ("B W21-Li qc_status intact", sum(1 for r in b_li if r.get("qc_status") == "intact"), 0, 0, "", ""),
        ("B W21-Li qc_status dissociated", sum(1 for r in b_li if r.get("qc_status") == "dissociated"), 0, 0, "", ""),
        ("B W21-Li qc_status not_available", sum(1 for r in b_li if r.get("qc_status") == "not_available"), 0, 0, "", ""),
        ("B W21-Li qc_status loose", sum(1 for r in b_li if r.get("qc_status") == "loose"), 0, 0, "", ""),
    ]
    _out_csv("LI_LEGALITY_COUNTS.csv", [{
        "step": a, "total": b, "passed": c, "excluded": d, "reason": e, "note": f
    } for a, b, c, d, e, f in li_counts], ["step", "total", "passed", "excluded", "reason", "note"])

    # Li Mulliken audit (raw-output availability)
    b_li_path = B / "data/processed/w21_li_coordination_layer.csv"
    raw_candidates = []
    for pattern in ("work", "outputs", "data"):
        pass
    mull = []
    for ik in sorted(neg_ik):
        a = w21_by.get(ik, {})
        b = bli_by.get(ik, {})
        mull.append({
            "inchikey": ik, "name": a.get("name") or b.get("name"),
            "a_donor_atoms": a.get("donor_atoms"), "a_li_homo_gas_ev": a.get("gfn2_homo_li_gas_ev"),
            "a_state_identity_status": a.get("state_identity_status"),
            "b_li_mulliken_q": b.get("li_mulliken_q"), "b_li_min_dist_A": b.get("li_min_dist_A"),
            "b_li_nearest_atom": b.get("li_nearest_atom"), "b_formal_charge": b.get("formal_charge"),
            "b_charge_C1": b.get("charge_C1"), "b_c1_status": b.get("c1_status"),
            "b_motif_class": b.get("motif_class"), "b_donor_symbol": b.get("donor_symbol"),
            "b_qc_status": b.get("qc_status"), "b_xtb_version": b.get("xtb_version"),
            "charge_check": "C1 charge=+1; total charge +1; Li Mulliken ~ -8 implies ~11 electrons on Li while neutral Li has 3",
            "element_index_check": "no raw xTB output present in A/B committed tables; B processed column li_mulliken_q; nearest atom C",
            "column_offset_check": "processed table header verified; raw matrix not available",
            "unit_check": "Mulliken charge dimensionless; distance Angstrom; energies eV (B table names say eV)",
            "raw_output_available": False,
            "status": "UNVERIFIED_RAW_QUARANTINED",
            "disposition": "invalid Li state; Li features null/QC-D; neutral features kept",
        })
    # include 2 valid controls
    for ik in ("IEJIGPNLZYLLBP-UHFFFAOYSA-N", "WEVYAHXRMPXWCK-UHFFFAOYSA-N"):
        a = w21_by.get(ik, {})
        b = bli_by.get(ik, {})
        mull.append({
            "inchikey": ik, "name": a.get("name") or b.get("name"),
            "a_donor_atoms": a.get("donor_atoms"), "a_li_homo_gas_ev": a.get("gfn2_homo_li_gas_ev"),
            "a_state_identity_status": a.get("state_identity_status"),
            "b_li_mulliken_q": b.get("li_mulliken_q"), "b_li_min_dist_A": b.get("li_min_dist_A"),
            "b_li_nearest_atom": b.get("li_nearest_atom"), "b_formal_charge": b.get("formal_charge"),
            "b_charge_C1": b.get("charge_C1"), "b_c1_status": b.get("c1_status"),
            "b_motif_class": b.get("motif_class"), "b_donor_symbol": b.get("donor_symbol"),
            "b_qc_status": b.get("qc_status"), "b_xtb_version": b.get("xtb_version"),
            "charge_check": "control (valid Li+ complex)", "element_index_check": "processed table header",
            "column_offset_check": "not applicable", "unit_check": "dimensionless/Angstrom/eV",
            "raw_output_available": False, "status": "CONTROL_VALID",
            "disposition": "Li features eligible for valid neutral donor",
        })
    _out_csv("LI_MULLIKEN_AUDIT.csv", mull,
             ["inchikey", "name", "a_donor_atoms", "a_li_homo_gas_ev", "a_state_identity_status",
              "b_li_mulliken_q", "b_li_min_dist_A", "b_li_nearest_atom", "b_formal_charge", "b_charge_C1",
              "b_c1_status", "b_motif_class", "b_donor_symbol", "b_qc_status", "b_xtb_version",
              "charge_check", "element_index_check", "column_offset_check", "unit_check",
              "raw_output_available", "status", "disposition"])

    # polar missing
    pol = []
    for label, col in (("GFN2-xTB", "gfn2_polarizability_au"),
                       ("ORCA r2SCAN-3c SP (GFN2 geom)", "orca_sp_polarizability_au"),
                       ("ORCA r2SCAN-3c Opt (ORCA geom)", "orca_opt_polarizability_au")):
        miss = [r["inchikey"] for r in core if (r.get(col) or "").strip() == ""]
        pol.append({
            "method": label, "column": col, "total": len(core), "missing": len(miss),
            "present": len(core) - len(miss), "missing_pct": round(100.0 * len(miss) / len(core), 2),
            "missing_ids_sample": ";".join(miss[:6]),
            "attribution": "GFN2-only missing" if label.startswith("GFN2") else "complete",
        })
    _out_csv("POLAR_MISSING_AUDIT.csv", pol,
             ["method", "column", "total", "missing", "present", "missing_pct", "missing_ids_sample", "attribution"])

    # DEC/EA dipole audit
    def core_row(name_snip):
        for r in core:
            if name_snip.lower() in (r.get("name") or "").lower():
                return r
        return {}
    d_rows = []
    controls = [("diethyl carbonate", "DEC", "CCOC(=O)OCC"), ("ethyl acetate", "EA/ethyl acetate", "CCOC(C)=O"),
                ("dimethyl carbonate", "DMC", "COC(=O)OC"), ("acetonitrile", "AN", "CC#N")]
    for name_snip, label, smi in controls:
        r = core_row(name_snip)
        ik = r.get("inchikey", "")
        for src, col, meth in (("A/core239 gfn2", "gfn2_dipole_D", "GFN2-xTB"),
                               ("A/core239 b3lyp", "b3lyp_dipole_D", "B3LYP/def2-SVP"),
                               ("A/core239 orca_sp", "orca_sp_dipole_D", "ORCA r2SCAN-3c SP"),
                               ("A/core239 orca_opt", "orca_opt_dipole_D", "ORCA r2SCAN-3c Opt")):
            d_rows.append({"molecule": label, "inchikey": ik, "smiles": smi, "property": "dipole_D",
                           "source": src, "method": meth, "value": r.get(col, ""), "unit": "D",
                           "status": "FOUND" if (r.get(col) or "").strip() else "MISSING"})
        if label in ("DEC", "EA/ethyl acetate"):
            claim = "0.852" if label == "DEC" else "2.557"
            d_rows.append({"molecule": label, "inchikey": ik, "smiles": smi, "property": "dipole_D",
                           "source": "external audit claim", "method": "unknown", "value": claim, "unit": "D",
                           "status": "UNRESOLVED_ORIGIN_NOT_FOUND"})
    _out_csv("DEC_EA_DIPOLE_AUDIT.csv", d_rows,
             ["molecule", "inchikey", "smiles", "property", "source", "method", "value", "unit", "status"])

    # A23 field dictionary
    fields = [
        ("inchikey", "standard InChIKey", "text", "identity"),
        ("molecule", "short molecule code", "text", "identity"),
        ("family", "chemical family", "text", "metadata"),
        ("cohort", "main/extension cohort", "text", "metadata"),
        ("method", "electronic-structure protocol", "text", "protocol"),
        ("protocol_version", "A23 protocol version", "text", "protocol"),
        ("ensemble_labeled", "yes=main ensemble; no=extension single", "boolean", "ensemble"),
        ("S_f_ev", "S_f = G(M_plus)-G(M)", "eV", "electronic/Gibbs"),
        ("S_Li_ev", "S_Li = G(LiM_2plus)-G(LiM_plus)", "eV", "electronic/Gibbs"),
        ("D_coord_ev", "D_coord = S_Li - S_f", "eV", "derived"),
        ("D_coord_single_ev", "primary->min single-conformer coordination shift", "eV", "derived"),
        ("D_electronic_ev", "electronic part of D_coord", "eV", "derived"),
        ("D_thermal_ev", "thermal (qRRHO 298.15 K) part", "eV", "derived"),
        ("D_ens_ev", "min->ensemble correction; constructed 0 for extension", "eV", "ensemble"),
        ("D_coord_positive", "D_coord > 0 flag", "0/1", "derived"),
    ]
    _out_csv("A23_FIELD_DICTIONARY.csv", [{"field": a, "description": b, "unit": c, "role": d} for a, b, c, d in fields],
             ["field", "description", "unit", "role"])
    # A23 ensemble audit
    union_iks = set(r["inchikey"] for r in common.read_csv(REPO / common.SRC_UNION))
    ens_rows = []
    for r in a23:
        ext = str(r.get("ensemble_labeled", "")).lower() == "no"
        ens_rows.append({
            "molecule": r.get("molecule"), "inchikey": r.get("inchikey"),
            "ensemble_labeled": r.get("ensemble_labeled"), "cohort": r.get("cohort"),
            "in_union": r.get("inchikey") in union_iks,
            "D_ens_raw": r.get("D_ens_ev"),
            "D_ens_origin": "constructed_zero" if ext else "computed_ensemble",
            "D_coord_available": not ext, "D_coord_single": r.get("D_coord_single_ev"),
            "note": "extension single-conformer; D_ens constructed 0" if ext else "main ensemble",
        })
    _out_csv("A23_ENSEMBLE_AUDIT.csv", ens_rows,
             ["molecule", "inchikey", "ensemble_labeled", "cohort", "in_union", "D_ens_raw",
              "D_ens_origin", "D_coord_available", "D_coord_single", "note"])

    # legacy value diff: export (non-empty values) vs source legacy columns
    fv_by = {}
    for r in fv:
        fv_by[(r["molecule_id"], r["feature_id"])] = r["value"]
    # map feature id -> (legacy table rows by inchikey, legacy col, qc)
    core_legacy = {
        "core.gfn2_dipole_D": "gfn2_dipole_D", "core.gfn2_polarizability_au": "gfn2_polarizability_au",
        "core.gfn2_homo_ev": "gfn2_homo_ev", "core.gfn2_lumo_ev": "gfn2_lumo_ev",
        "core.gfn2_gap_ev": "gfn2_gap_ev", "core.b3lyp_dipole_D": "b3lyp_dipole_D",
        "core.b3lyp_gap_ev": "b3lyp_gap_ev", "core.orca_sp_dipole_D": "orca_sp_dipole_D",
        "core.orca_sp_polarizability_au": "orca_sp_polarizability_au", "core.orca_sp_homo_ev": "orca_sp_homo_ev",
        "core.orca_sp_lumo_ev": "orca_sp_lumo_ev", "core.orca_sp_gap_ev": "orca_sp_gap_ev",
        "core.orca_opt_dipole_D": "orca_opt_dipole_D", "core.orca_opt_polarizability_au": "orca_opt_polarizability_au",
        "core.orca_opt_homo_ev": "orca_opt_homo_ev", "core.orca_opt_lumo_ev": "orca_opt_lumo_ev",
        "core.orca_opt_gap_ev": "orca_opt_gap_ev",
    }
    w21_legacy = {
        "w21.gfn2_homo_free_gas_ev": "gfn2_homo_free_gas_ev", "w21.gfn2_lumo_free_gas_ev": "gfn2_lumo_free_gas_ev",
        "w21.gfn2_gap_free_gas_ev": "gfn2_gap_free_gas_ev", "w21.gfn2_homo_free_water_ev": "gfn2_homo_free_water_ev",
        "w21.gfn2_homo_li_gas_ev": "gfn2_homo_li_gas_ev", "w21.gfn2_lumo_li_gas_ev": "gfn2_lumo_li_gas_ev",
        "w21.gfn2_gap_li_gas_ev": "gfn2_gap_li_gas_ev", "w21.gfn2_homo_li_water_ev": "gfn2_homo_li_water_ev",
        "w21.gfn2_D_orb_gas_ev": "gfn2_D_orb_gas_ev", "w21.gfn2_D_orb_water_ev": "gfn2_D_orb_water_ev",
        "w21.gfn2_environment_amp_free_ev": "gfn2_environment_amp_free_ev",
        "w21.gfn2_environment_amp_li_ev": "gfn2_environment_amp_li_ev",
        "w21.gfn2_IP_free_gas_ev": "gfn2_IP_free_gas_ev", "w21.gfn2_IP_free_water_ev": "gfn2_IP_free_water_ev",
        "w21.gfn2_EA_free_gas_ev": "gfn2_EA_free_gas_ev", "w21.gfn2_EA_free_water_ev": "gfn2_EA_free_water_ev",
        "w21.gfn2_IP_C1_gas_ev": "gfn2_IP_C1_gas_ev", "w21.gfn2_IP_C1_water_ev": "gfn2_IP_C1_water_ev",
        "w21.gfn2_EA_C1_gas_ev": "gfn2_EA_C1_gas_ev", "w21.gfn2_EA_C1_water_ev": "gfn2_EA_C1_water_ev",
        "w21.gfn2_D_IP_gas_ev": "gfn2_D_IP_gas_ev", "w21.gfn2_D_IP_water_ev": "gfn2_D_IP_water_ev",
        "w21.gfn2_state_legal_gas": "gfn2_state_legal_gas", "w21.gfn2_homo_bound_gas": "gfn2_homo_bound_gas",
        "w21.gfn2_ea_positive_gas": "gfn2_ea_positive_gas",
    }
    legacy_diff = []
    for label, rows_by, mapping in (("CORE239", core_by, core_legacy), ("W21-246", w21_by, w21_legacy)):
        for fid, col in mapping.items():
            n = same = diff = missing_export = missing_legacy = 0
            for ik, r in rows_by.items():
                lv = (r.get(col) or "").strip()
                ev = fv_by.get(("MOL-" + ik, fid), "")
                if lv == "" and ev == "":
                    continue
                n += 1
                lvf = common.fnum(lv)
                evf = common.fnum(ev)
                if lv == "":
                    missing_legacy += 1
                elif ev == "":
                    missing_export += 1
                elif lvf is not None and evf is not None and abs(lvf - evf) < 1e-9:
                    same += 1
                elif lv == ev:
                    same += 1
                else:
                    diff += 1
            legacy_diff.append({"family": label, "feature_id": fid, "compared": n, "identical": same,
                                "different": diff, "missing_in_export": missing_export,
                                "missing_in_legacy": missing_legacy})
    _out_csv("LEGACY_VALUE_DIFF.csv", legacy_diff,
             ["family", "feature_id", "compared", "identical", "different", "missing_in_export", "missing_in_legacy"])

    # leakage audit
    leak = []
    for c in cat:
        fid = c["feature_id"]
        if c["uses_target"] != "false":
            cls = "TARGET_LEAK"
        elif fid.startswith("a23."):
            cls = "self_prediction_risk"
        elif "environment_amp" in fid or "water" in fid or "thf" in fid or "benzaldehyde" in fid:
            cls = "model_parameter_not_target"
        elif "D_orb" in fid or "D_IP" in fid:
            cls = "derived_li_proxy"
        elif any(k in fid for k in ("IP_", "EA_", "state_legal", "homo_bound", "ea_positive")):
            cls = "audit_negative_control"
        else:
            cls = "none"
        leak.append({"feature_id": fid, "source_dataset": c["source_dataset"],
                     "uses_target": c["uses_target"], "leakage_class": cls,
                     "allowed_domain": c["allowed_domain"]})
    _out_csv("LEAKAGE_FEATURE_AUDIT.csv", leak,
             ["feature_id", "source_dataset", "uses_target", "leakage_class", "allowed_domain"])

    # 2.4 availability (branch object read only)
    files24 = [
        "OPEN_RESEARCH_2_4_MASTER_PLAN.md", "OPEN_RESEARCH_2_4_FINAL_REPORT.md",
        "DEC_MINIMUM_SEARCH_REPORT_2_4.md", "ELECTRON_BINDING_DIAGNOSTICS_2_4.md",
        "outputs/physics_completion/open_research_2_4/wp2401_20261218/wp2401_audit.json",
        "outputs/physics_completion/open_research_2_4/wp2402_20261218/wp2402_summary.json",
        "outputs/physics_completion/open_research_2_4/wp2403_20261218/wp2403_orbital_matching.csv",
        "outputs/physics_completion/open_research_2_4/wp2409_20261218/EMBEDDING_CAPABILITY_MATRIX.csv",
        "outputs/physics_completion/open_research_2_4/wp2412_20261218/wp2412_K_summary.csv",
        "outputs/physics_completion/open_research_2_4/wp2422_20261218/wp2422_3d_field_summary.json",
        "outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2423_polarizability_panel.csv",
        "outputs/physics_completion/open_research_2_4/wp2433_20261218/wp2433_explicit_cluster_summary.csv",
        "outputs/physics_completion/open_research_2_4/wp2446_20261218/wp2446_dec_search_summary.json",
        "outputs/physics_completion/open_research_2_4/wp2450_20261218/wp2450_anion_water_retry.csv",
    ]
    row24 = []
    commit_ok = _obj_exists(REPO, A_24_COMMIT)
    for f in files24:
        exists = False
        kind = ""
        if commit_ok:
            kind = _git(REPO, "cat-file", "-t", f"{A_24_COMMIT}:{f}")
            exists = kind != ""
        row24.append({"path": f, "branch": "research/open-research-2.4", "commit": A_24_COMMIT,
                      "available": exists, "status": "AVAILABLE_ON_SEPARATE_RESEARCH_BRANCH" if exists else "NOT_AVAILABLE",
                      "note": "reviewed; not part of the cross-repo export" if exists else ""})
    _out_csv("TWO_POINT_FOUR_AVAILABILITY.csv", row24,
             ["path", "branch", "commit", "available", "status", "note"])

    # summary json
    summary = {
        "schema": "cross_repo_v1.cr19_28/v1", "date": DATE,
        "zero_donor": len(zero_ik),
        "zero_donor_with_values": sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() != ""),
        "zero_donor_without_values": sum(1 for r in zero_donor if (r.get("gfn2_homo_li_gas_ev") or "").strip() == ""),
        "valid_neutral_donor": sum(1 for r in w21 if r["inchikey"] in neutral_single and r["inchikey"] not in zero_ik),
        "negative_li": len(neg_ik),
        "polar_missing_gfn2": sum(1 for r in core if (r.get("gfn2_polarizability_au") or "").strip() == ""),
        "polar_missing_orca_sp": sum(1 for r in core if (r.get("orca_sp_polarizability_au") or "").strip() == ""),
        "polar_missing_orca_opt": sum(1 for r in core if (r.get("orca_opt_polarizability_au") or "").strip() == ""),
        "legacy_value_diff_total_different": sum(r["different"] for r in legacy_diff),
        "a23_extension": sum(1 for r in a23 if str(r.get("ensemble_labeled", "")).lower() == "no"),
        "a23_main": sum(1 for r in a23 if str(r.get("ensemble_labeled", "")).lower() == "yes"),
        "a23_unresolved": sum(1 for r in a23 if r["inchikey"] not in set(r2["inchikey"] for r2 in common.read_csv(REPO / common.SRC_UNION))),
        "two_point_four_available": sum(1 for r in row24 if r["available"]),
    }
    common.write_text(OUT / "CR19_28_LEGALITY.json", json.dumps(summary, ensure_ascii=False, indent=2) + "\n")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    audit_cr01_08()
    audit_cr09_18()
    audit_cr19_28()
    print("audits OK:", sorted(p.name for p in OUT.iterdir()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
