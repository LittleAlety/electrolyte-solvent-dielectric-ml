#!/usr/bin/env python3
"""CROSS-REPO 1.1A — batch A1 (CR129-134), zero new quantum calculations.

Reads the frozen v1.0 export (outputs/cross_repo_v1/export) and writes the
v1.1 metadata / Core qualification / selection tables under
outputs/cross_repo_v1_1/metadata/ and docs/cross_repo_v1_1/.
"""
from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
V10 = REPO / "outputs/cross_repo_v1/export"
OUT = REPO / "outputs/cross_repo_v1_1/metadata"
DOCS = REPO / "docs/cross_repo_v1_1"
REPO_B = Path(r"E:/Claude Code/电解质ML/电解质ML")
B_1B = Path(r"E:/Claude Code/电解质ML/electrolyte_cross_repo_1_1b")
DATE = "2026-12-18"
RULE_VERSION = "v1.1-selection-1.0"
CORE_METHOD = {
    "CALC-CORE-GFN2": ("GFN2-xTB", "GFN2", "GFN2 opt geometry"),
    "CALC-CORE-B3LYP": ("B3LYP/def2-SVP", "def2-SVP", "GFN2 opt geometry"),
    "CALC-CORE-ORCA-SP": ("ORCA r2SCAN-3c", "def2-mTZVPP (r2SCAN-3c composite)", "GFN2 opt geometry"),
    "CALC-CORE-ORCA-OPT": ("ORCA r2SCAN-3c", "def2-mTZVPP (r2SCAN-3c composite)", "ORCA opt geometry"),
}
B0_STRUCTURE = ["MolWt", "MolLogP", "TPSA", "HBD", "HBA", "RotBonds", "HeavyAtomCount",
                "RingCount", "NumAromaticRings", "NumAliphaticRings", "NumSaturatedRings",
                "FractionCSP3", "NumHeteroatoms", "formal_charge", "n_components"]


def _csv(p, key="utf-8-sig"):
    with Path(p).open(encoding=key, newline="") as fh:
        return list(csv.DictReader(fh))


def _write(name, rows, fields):
    p = OUT / name
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})


def _f(v):
    s = str(v).strip() if v is not None else ""
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    cat = _csv(V10 / "FEATURE_CATALOG.csv")
    fv = _csv(V10 / "FEATURE_VALUES.csv")
    obs = _csv(V10 / "COMPUTATIONAL_OBSERVATIONS.csv")
    master = _csv(V10 / "MOLECULE_IDENTITY_MASTER.csv")
    micro = _csv(V10 / "MICROSTATES.csv")
    srcmap = _csv(V10 / "SOURCE_MAP.csv")
    conflicts = _csv(V10 / "CONFLICTS.csv")
    prov = _csv(REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217/descriptor_provenance.csv")
    a23 = _csv(REPO / "outputs/physics_completion/open_research_2_0/wp6_20261217/microphysics_handoff_A23.csv")
    labels = _csv(REPO / "outputs/physics_completion/ensembles/production_ensemble_labels.csv")

    cat_by = {c["feature_id"]: c for c in cat}
    obs_by = {o["observation_id"]: o for o in obs}
    micro_by = {m["microstate_id"]: m for m in micro}
    master_by = {m["molecule_id"]: m for m in master}
    fv_by_feat = defaultdict(list)
    for r in fv:
        fv_by_feat[r["feature_id"]].append(r)
    prov_core = {r["column"]: r for r in prov if r["table"] == "core239_microphysics.csv"}

    core_feats = [c for c in cat if c["feature_id"].startswith("core.")]
    # ------------------------------------------------------------------ CR129
    core_avail = []
    present_sets = {}
    for c in core_feats:
        fid = c["feature_id"]
        rows = fv_by_feat[fid]
        present = {r["molecule_id"] for r in rows if r["value"] != ""}
        missing = [r["molecule_id"] for r in rows if r["value"] == ""]
        elig = [r["molecule_id"] for r in rows if r["eligible"] == "true"]
        present_sets[fid] = present
        oo = [obs_by[oid] for r in rows for oid in json.loads(r["source_observation_ids"])]
        calc = Counter(o["calc_id"] for o in oo).most_common(1)[0][0] if oo else ""
        meth, basis, geom = CORE_METHOD.get(calc, ("", "", ""))
        pr = prov_core.get(c["legacy_column"], {})
        core_avail.append({
            "feature_id": fid, "legacy_column": c["legacy_column"],
            "method": meth or pr.get("method", ""), "basis": basis,
            "geometry": geom or pr.get("geometry_source", ""),
            "state": "neutral singlet (CORE239)",
            "environment": "gas",
            "experimental_environment_input": "none (gas-phase electronic structure; no experimental medium or target)",
            "unit": c["unit"],
            "source_file": pr.get("source_file", ""),
            "source_generator": pr.get("source_generator", ""),
            "source_definition": pr.get("physical_definition", ""),
            "n_total": len(rows), "n_present": len(present), "n_missing": len(missing),
            "n_eligible": len(elig), "missing_molecule_ids": ";".join(sorted(missing)[:40]),
            "geometry_source_note": pr.get("geometry_source", geom),
            "software_version": Counter(o["software_version"] for o in oo).most_common(1)[0][0] if oo else "",
            "allowed_domain": c["allowed_domain"],
        })
    common = set.intersection(*present_sets.values()) if present_sets else set()
    for r in core_avail:
        r["common_available_all17"] = len(common)
        r["common_available_flag"] = r["molecule_id"] if False else ""
    _write("CORE_AVAILABILITY.csv", core_avail,
           ["feature_id", "legacy_column", "method", "basis", "geometry", "state", "environment",
            "experimental_environment_input", "unit", "source_file", "source_generator",
            "source_definition", "n_total", "n_present", "n_missing", "n_eligible",
            "missing_molecule_ids", "software_version", "common_available_all17", "allowed_domain"])
    _write("CORE_COMMON_AVAILABLE.csv", [
        {"molecule_id": mid, "inchikey": master_by[mid]["standard_inchikey"] if mid in master_by else "",
         "name_family": master_by[mid].get("family", "") if mid in master_by else "",
         "n_core_present": 17, "note": "all 17 core features present"}
        for mid in sorted(common)
    ], ["molecule_id", "inchikey", "name_family", "n_core_present", "note"])

    # CORE_PROVENANCE.csv: one row per core feature, required fields
    core_prov = []
    for r in core_avail:
        core_prov.append({
            "feature_id": r["feature_id"], "method": r["method"], "geometry": r["geometry"],
            "state": r["state"], "unit": r["unit"],
            "source": f"{r['source_file']} / {r['source_generator']}",
            "dependency": "none (directly computed from the electronic-structure run)"
            if not r["feature_id"].endswith("_gap_ev") else "HOMO and LUMO of the same run (gap = LUMO - HOMO)",
            "experimental_environment_input": r["experimental_environment_input"],
            "allowed_scope": r["allowed_domain"],
            "available_domain": f"CORE239 neutral single molecules; {r['n_present']}/{r['n_total']} present; {r['n_eligible']}/{r['n_total']} eligible",
            "basis": r["basis"], "software_version": r["software_version"],
            "legacy_column": r["legacy_column"], "source_definition": r["source_definition"],
        })
    _write("CORE_PROVENANCE.csv", core_prov,
           ["feature_id", "method", "geometry", "state", "unit", "source", "dependency",
            "experimental_environment_input", "allowed_scope", "available_domain", "basis",
            "software_version", "legacy_column", "source_definition"])

    # B0 overlap / algebraic redundancy
    b0 = [{"b0_column": x, "kind": "structure_numeric" if x not in ("formal_charge", "n_components") else "structure_charge",
           "overlap_with_core": "none"} for x in B0_STRUCTURE]
    b0.append({"b0_column": "family_one_hot", "kind": "categorical_one_hot", "overlap_with_core": "none"})
    _write("CORE_B0_OVERLAP.csv", b0, ["b0_column", "kind", "overlap_with_core"])

    # algebraic redundancy check (gap = LUMO - HOMO)
    alg = []
    for tag, gap, homo, lumo in (
        ("GFN2", "core.gfn2_gap_ev", "core.gfn2_homo_ev", "core.gfn2_lumo_ev"),
        ("ORCA_SP", "core.orca_sp_gap_ev", "core.orca_sp_homo_ev", "core.orca_sp_lumo_ev"),
        ("ORCA_OPT", "core.orca_opt_gap_ev", "core.orca_opt_homo_ev", "core.orca_opt_lumo_ev"),
    ):
        g = {r["molecule_id"]: _f(r["value"]) for r in fv_by_feat[gap]}
        h = {r["molecule_id"]: _f(r["value"]) for r in fv_by_feat[homo]}
        l = {r["molecule_id"]: _f(r["value"]) for r in fv_by_feat[lumo]}
        res = []
        for mid in g:
            if g[mid] is not None and h.get(mid) is not None and l.get(mid) is not None:
                res.append(abs(g[mid] - (l[mid] - h[mid])))
        alg.append({"method": tag, "n_checked": len(res),
                    "max_abs_residual_ev": max(res) if res else "",
                    "mean_abs_residual_ev": (sum(res) / len(res)) if res else "",
                    "status": "IDENTITY_VERIFIED" if res and max(res) < 1e-6 else ("MISMATCH" if res else "NOT_TESTABLE")})
    alg.append({"method": "B3LYP", "n_checked": 0, "max_abs_residual_ev": "", "mean_abs_residual_ev": "",
                "status": "NOT_TESTABLE_IN_EXPORT (only gap exported; B3LYP HOMO/LUMO not in A tables)"})
    _write("CORE_ALGEBRAIC_REDUNDANCY.csv", alg,
           ["method", "n_checked", "max_abs_residual_ev", "mean_abs_residual_ev", "status"])

    # ------------------------------------------------------------------ CR130
    # duplicates among legal records (eligible=true) for same inchikey + feature_id
    def dup_stats(rows_filter):
        groups = defaultdict(list)
        for r in fv:
            if not rows_filter(r):
                continue
            mid = r["molecule_id"]
            ik = master_by.get(mid, {}).get("standard_inchikey", "")
            groups[(ik, r["feature_id"])].append(r)
        multi = {k: v for k, v in groups.items() if len(v) > 1}
        multi_ms = {k: v for k, v in multi.items() if len({x["microstate_id"] for x in v}) > 1}
        multi_ctx = {k: v for k, v in multi.items() if len({x["context_id"] for x in v}) > 1}
        # conformers via observations
        multi_conf = {}
        for k, v in multi.items():
            confs = set()
            for x in v:
                for oid in json.loads(x["source_observation_ids"]):
                    confs.add(obs_by[oid].get("conformer_id", ""))
            if len(confs) > 1:
                multi_conf[k] = v
        return groups, multi, multi_ms, multi_ctx, multi_conf

    for tag, filt in (("legal_eligible_true", lambda r: r["eligible"] == "true"),
                      ("all_rows_non_null", lambda r: r["value"] != "")):
        groups, multi, mms, mctx, mconf = dup_stats(filt)
        _write(f"DUPLICATE_AUDIT_{tag}.csv", [
            {"metric": "groups_(inchikey,feature_id)", "value": len(groups)},
            {"metric": "multi_row_groups", "value": len(multi)},
            {"metric": "multi_microstate_groups", "value": len(mms)},
            {"metric": "multi_context_groups", "value": len(mctx)},
            {"metric": "multi_conformer_groups", "value": len(mconf)},
            {"metric": "multi_row_keys_sample", "value": ";".join(f"{k[0]}|{k[1]}" for k in list(multi)[:10])},
        ], ["metric", "value"])

    # NMA
    nma_mid = "MOL-OHLUUHNLEMFGTQ-UHFFFAOYSA-N"
    nma_ms = ["MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-01", "MS-OHLUUHNLEMFGTQ-UHFFFAOYSA-N-02"]
    nma_rows = [r for r in fv if r["molecule_id"] == nma_mid]
    _write("NMA_AUDIT.csv", [
        {"item": "microstate_01", "value": "amide CNC(C)=O", "detail": "from CORE239; electronic-state features isolated"},
        {"item": "microstate_02", "value": "imidic CN=C(C)O", "detail": "from W21; electronic-state features isolated"},
        {"item": "parent_smiles", "value": master_by.get(nma_mid, {}).get("parent_smiles", ""), "detail": "experimental parent retained"},
        {"item": "feature_rows", "value": len(nma_rows), "detail": ""},
        {"item": "eligible_rows", "value": sum(1 for r in nma_rows if r["eligible"] == "true"), "detail": "must be 0"},
        {"item": "qc_grade_counts", "value": json.dumps(Counter(r["qc_grade"] for r in nma_rows), ensure_ascii=False), "detail": ""},
        {"item": "missing_reason_counts", "value": json.dumps(Counter(r["missing_reason"] for r in nma_rows if r["missing_reason"]), ensure_ascii=False), "detail": ""},
        {"item": "conflict_rows", "value": sum(1 for c in conflicts if "OHLUUHNLEMFGTQ" in c["affected_ids"]), "detail": "tautomer_conflict"},
    ], ["item", "value", "detail"])

    # unresolved identities PS/SN/THTO/ES
    unr = []
    for mid in ("MOL-FSSPGSAQUIYDCN-UHFFFAOYSA-N", "MOL-IAHFWCOBPZCAEA-UHFFFAOYSA-N",
                "MOL-ISXOBTBCNRIIQO-UHFFFAOYSA-N", "MOL-WDXYVJKNSMILOQ-UHFFFAOYSA-N"):
        rows = [r for r in fv if r["molecule_id"] == mid]
        m = master_by.get(mid, {})
        unr.append({
            "molecule_id": mid, "inchikey": m.get("standard_inchikey", ""), "name": m.get("family", ""),
            "identity_status": m.get("identity_status", ""), "entity_type": m.get("entity_type", ""),
            "parent_smiles": m.get("parent_smiles", ""), "n_feature_rows": len(rows),
            "eligible_rows": sum(1 for r in rows if r["eligible"] == "true"),
            "source_map_status": ";".join(sorted({s["review_status"] for s in srcmap if s["molecule_id"] == mid})),
        })
    _write("UNRESOLVED_IDENTITY_AUDIT.csv", unr,
           ["molecule_id", "inchikey", "name", "identity_status", "entity_type", "parent_smiles",
            "n_feature_rows", "eligible_rows", "source_map_status"])

    # strict selection impact keys
    impact = []
    impact.append({"affected_key": "OHLUUHNLEMFGTQ-UHFFFAOYSA-N|NMA", "kind": "tautomer_conflict",
                   "old_average_risk": "old union canonical SMILES (CN=C(C)O) mixes amide/imidic; strict selection splits 2 microstates",
                   "strict_action": "both microstates isolated; all electronic-state features null/QC-B/non-eligible", "n_rows": len(nma_rows)})
    for u in unr:
        impact.append({"affected_key": u["inchikey"] + "|A23-only", "kind": "unresolved_structure",
                       "old_average_risk": "not in 360 union; no structure; old average not possible",
                       "strict_action": "isolated; all A23 features non-eligible", "n_rows": u["n_feature_rows"]})
    for ik in ("BBMCTIGTTCKYKF-UHFFFAOYSA-N", "KBPLFHHGFOOTCA-UHFFFAOYSA-N",
               "KFZMGEQAYNKOFK-UHFFFAOYSA-N", "ZNSMNVMLTJELDZ-UHFFFAOYSA-N"):
        impact.append({"affected_key": ik + "|alias", "kind": "name_synonym",
                       "old_average_risk": "same InChIKey/SMILES; name differs; no numeric averaging issue",
                       "strict_action": "identity resolved by InChIKey; aliases recorded", "n_rows": ""})
    impact.append({"affected_key": "4 connectivity-prefix collision pairs", "kind": "stereo_or_representation",
                   "old_average_risk": "different full InChIKeys; not duplicates; no averaging",
                   "strict_action": "kept as separate full-InChIKey molecules", "n_rows": ""})
    _write("STRICT_SELECTION_IMPACT.csv", impact,
           ["affected_key", "kind", "old_average_risk", "strict_action", "n_rows"])

    # ------------------------------------------------------------------ CR131
    # DEC/EA trace
    def core_val(name_snip, feature_id):
        for r in fv_by_feat[feature_id]:
            if name_snip.lower() in (master_by.get(r["molecule_id"], {}).get("standard_inchikey", "") or "").lower():
                return r["value"]
        return ""
    core_mid = {r["name"].strip().lower(): r for r in _csv(REPO / "outputs/physics_completion/open_research_2_1/wp1_20261217/core239_microphysics.csv")}
    def val_by_name(nm, feat):
        mid = "MOL-" + core_mid.get(nm.lower(), {}).get("inchikey", "")
        for r in fv_by_feat[feat]:
            if r["molecule_id"] == mid:
                return r["value"]
        return ""
    dec_rows = []
    for nm, label in (("diethyl carbonate", "DEC"), ("ethyl acetate", "EA"), ("dimethyl carbonate", "DMC"), ("acetonitrile", "AN")):
        for feat, prop, meth in (("core.gfn2_dipole_D", "dipole_D", "GFN2-xTB"),
                                 ("core.b3lyp_dipole_D", "dipole_D", "B3LYP/def2-SVP"),
                                 ("core.orca_sp_dipole_D", "dipole_D", "ORCA r2SCAN-3c SP"),
                                 ("core.orca_opt_dipole_D", "dipole_D", "ORCA r2SCAN-3c Opt")):
            dec_rows.append({"molecule": label, "name": nm, "property": prop, "method": meth,
                             "a_value": val_by_name(nm, feat), "unit": "D",
                             "status": "FOUND" if val_by_name(nm, feat) != "" else "MISSING"})
    for label, claim in (("DEC", "0.852"), ("EA", "2.557")):
        dec_rows.append({"molecule": label, "name": "", "property": "dipole_D", "method": "external audit claim",
                         "a_value": claim, "unit": "D", "status": "UNTRACED_NOT_IN_A_OR_B_TABLES"})
    _write("DEC_EA_TRACE.csv", dec_rows, ["molecule", "name", "property", "method", "a_value", "unit", "status"])

    # A23 column audit
    a23_cols = len(a23[0].keys()) if a23 else 0
    a23_rows = [{"source": "A_current", "path": "outputs/physics_completion/open_research_2_0/wp6_20261217/microphysics_handoff_A23.csv",
                 "n_cols": a23_cols, "n_rows": len(a23), "status": "PRESENT_15COLS",
                 "note": "git history only 15 columns; no 23/27-column version found in A or B copies"},
                {"source": "external_audit_claim", "path": "", "n_cols": "23 or 27", "n_rows": "",
                 "status": "UNTRACED", "note": "no source file with 23/27 columns located in A git history, B D04/D05 snapshots, or B 1B return"}]
    _write("A23_COLUMN_TRACE.csv", a23_rows, ["source", "path", "n_cols", "n_rows", "status", "note"])

    # geometry hash audit
    gh = Counter()
    for o in obs:
        fam = "core" if o["calc_id"].startswith("CALC-CORE") else (
            "a23" if o["calc_id"].startswith("CALC-A23") else (
                "strict48" if o["calc_id"] == "CALC-STRICT48" else "w21"))
        gh[(fam, "nonnull" if o["geometry_sha256"] else "null")] += 1
    gha = [{"family": k[0], "geometry_sha256": k[1], "n_observations": v} for k, v in sorted(gh.items())]
    _write("GEOMETRY_HASH_AUDIT.csv", gha, ["family", "geometry_sha256", "n_observations"])

    # GFN2 polar / ORCA coverage
    cov = []
    for fid, label in (("core.gfn2_polarizability_au", "GFN2 polarizability"),
                       ("core.orca_sp_polarizability_au", "ORCA SP polarizability"),
                       ("core.orca_opt_polarizability_au", "ORCA Opt polarizability")):
        rows = fv_by_feat[fid]
        cov.append({"feature_id": fid, "label": label, "n_total": len(rows),
                    "n_present": sum(1 for r in rows if r["value"] != ""),
                    "n_missing": sum(1 for r in rows if r["value"] == "")})
    _write("POLAR_COVERAGE_AUDIT.csv", cov, ["feature_id", "label", "n_total", "n_present", "n_missing"])

    # ------------------------------------------------------------------ CR132
    # method x geometry pairs
    def common_n(fids):
        s = None
        for f in fids:
            ss = {r["molecule_id"] for r in fv_by_feat[f] if r["value"] != ""}
            s = ss if s is None else s & ss
        return len(s or set())
    pairs = []
    contrasts = [
        ("C1", "same_geometry_method", "GFN2@GFN2geom vs ORCA-SP@GFN2geom", "GFN2-xTB", "ORCA r2SCAN-3c", "GFN2 opt",
         [("dipole", "core.gfn2_dipole_D", "core.orca_sp_dipole_D"),
          ("polarizability", "core.gfn2_polarizability_au", "core.orca_sp_polarizability_au"),
          ("HOMO", "core.gfn2_homo_ev", "core.orca_sp_homo_ev"),
          ("LUMO", "core.gfn2_lumo_ev", "core.orca_sp_lumo_ev"),
          ("gap", "core.gfn2_gap_ev", "core.orca_sp_gap_ev")]),
        ("C2", "same_geometry_method", "B3LYP@GFN2geom vs ORCA-SP@GFN2geom", "B3LYP/def2-SVP", "ORCA r2SCAN-3c", "GFN2 opt",
         [("dipole", "core.b3lyp_dipole_D", "core.orca_sp_dipole_D"),
          ("gap", "core.b3lyp_gap_ev", "core.orca_sp_gap_ev")]),
        ("C3", "same_geometry_method", "GFN2@GFN2geom vs B3LYP@GFN2geom", "GFN2-xTB", "B3LYP/def2-SVP", "GFN2 opt",
         [("dipole", "core.gfn2_dipole_D", "core.b3lyp_dipole_D"),
          ("gap", "core.gfn2_gap_ev", "core.b3lyp_gap_ev")]),
        ("C4", "same_method_geometry", "ORCA-SP@GFN2geom vs ORCA-OPT@ORCAopt", "ORCA r2SCAN-3c", "ORCA r2SCAN-3c", "GFN2 opt vs ORCA opt",
         [("dipole", "core.orca_sp_dipole_D", "core.orca_opt_dipole_D"),
          ("polarizability", "core.orca_sp_polarizability_au", "core.orca_opt_polarizability_au"),
          ("HOMO", "core.orca_sp_homo_ev", "core.orca_opt_homo_ev"),
          ("LUMO", "core.orca_sp_lumo_ev", "core.orca_opt_lumo_ev"),
          ("gap", "core.orca_sp_gap_ev", "core.orca_opt_gap_ev")]),
        ("C5", "joint_method_geometry_only", "GFN2@GFN2geom vs ORCA-OPT@ORCAopt", "GFN2-xTB", "ORCA r2SCAN-3c", "GFN2 opt vs ORCA opt (JOINT ONLY)",
         [("dipole", "core.gfn2_dipole_D", "core.orca_opt_dipole_D"),
          ("polarizability", "core.gfn2_polarizability_au", "core.orca_opt_polarizability_au"),
          ("HOMO", "core.gfn2_homo_ev", "core.orca_opt_homo_ev"),
          ("LUMO", "core.gfn2_lumo_ev", "core.orca_opt_lumo_ev"),
          ("gap", "core.gfn2_gap_ev", "core.orca_opt_gap_ev")]),
    ]
    for cid, ctype, label, m1, m2, geom, items in contrasts:
        for prop, f1, f2 in items:
            pairs.append({
                "pair_id": f"{cid}.{prop}", "contrast_id": cid, "contrast_type": ctype,
                "contrast": label, "property": prop, "method_a": m1, "method_b": m2,
                "geometry": geom, "feature_a": f1, "feature_b": f2,
                "n_common": common_n([f1, f2]),
                "note": "joint difference only; missing crossed cells (e.g. GFN2/B3LYP at ORCA geometry) not computed"
                if ctype == "joint_method_geometry_only" else "",
            })
    # missing cross cells
    for m, geom, fids in (("GFN2-xTB", "ORCA opt", ["core.gfn2_dipole_D"]),
                          ("B3LYP/def2-SVP", "ORCA opt", ["core.b3lyp_dipole_D"]),
                          ("B3LYP/def2-SVP", "GFN2 opt", ["core.b3lyp_polarizability_au"]),
                          ("B3LYP/def2-SVP", "GFN2 opt", ["core.b3lyp_homo_ev", "core.b3lyp_lumo_ev"])):
        pairs.append({"pair_id": "MISSING." + m + "@" + geom + "." + fids[0], "contrast_id": "MISSING",
                      "contrast_type": "missing_cross_cell", "contrast": f"{m} at {geom}",
                      "property": fids[0], "method_a": m, "method_b": "", "geometry": geom,
                      "feature_a": ";".join(fids), "feature_b": "", "n_common": 0,
                      "note": "cell not computed in A tables; cannot separate method from geometry"})
    _write("METHOD_GEOMETRY_PAIRS.csv", pairs,
           ["pair_id", "contrast_id", "contrast_type", "contrast", "property", "method_a", "method_b",
            "geometry", "feature_a", "feature_b", "n_common", "note"])

    # quantity classification: raw vs derived
    raw_feats = set()
    for c in cat:
        fid = c["feature_id"]
        if fid.startswith("core.") and not fid.endswith("_gap_ev"):
            raw_feats.add(fid)
        elif fid.startswith("a23.") and fid in ("a23.S_f_ev", "a23.S_Li_ev", "a23.D_electronic_ev"):
            raw_feats.add(fid)
        elif fid.startswith("ens.") and fid.endswith(("g_min_kcal", "g_ensemble_kcal")):
            raw_feats.add(fid)
    qclass = []
    for c in cat:
        fid = c["feature_id"]
        if fid in raw_feats:
            cls = "raw_computed"
        elif fid.endswith("_gap_ev"):
            cls = "derived_orbital_gap"
        elif fid == "a23.D_ens_ev" and "constructed" in c["allowed_domain"]:
            cls = "derived_constructed"
        elif fid.startswith(("core.", "a23.", "ens.")) or "D_orb" in fid or "D_IP" in fid or "D_coord" in fid or "environment_amp" in fid or "lowering" in fid or "weight_sum" in fid:
            cls = "derived_difference_or_aggregate"
        else:
            cls = "computed_or_flag"
        qclass.append({"feature_id": fid, "source_dataset": c["source_dataset"], "quantity_class": cls,
                       "unit": c["unit"], "definition": c["definition"],
                       "algebraic_note": "gap = LUMO - HOMO (same run)" if fid.endswith("_gap_ev") else ""})
    _write("QUANTITY_CLASSIFICATION.csv", qclass,
           ["feature_id", "source_dataset", "quantity_class", "unit", "definition", "algebraic_note"])

    # ------------------------------------------------------------------ CR133
    a23_main = [r for r in a23 if str(r.get("ensemble_labeled", "")).strip().lower() == "yes"]
    a23_ext = [r for r in a23 if str(r.get("ensemble_labeled", "")).strip().lower() == "no"]
    # value_origin of a23.D_ens observations
    dens_obs = []
    for r in fv_by_feat["a23.D_ens_ev"]:
        for oid in json.loads(r["source_observation_ids"]):
            dens_obs.append(obs_by[oid])
    dens_origins = Counter(o["value_origin"] for o in dens_obs)
    labels_temp = Counter(r.get("temp_k") for r in labels)
    weight_sums = [_f(r.get("weight_sum")) for r in labels]
    weight_sums = [w for w in weight_sums if w is not None]
    pool = Counter(r.get("pool_limited") for r in labels)
    acc = Counter(r.get("acceptance_status") for r in labels)
    ens_audit = [
        {"metric": "A23_total", "value": len(a23), "note": ""},
        {"metric": "A23_main_ensemble", "value": len(a23_main), "note": "real ensemble D_ens"},
        {"metric": "A23_extension", "value": len(a23_ext), "note": "single-conformer; source D_ens=0 constructed"},
        {"metric": "A23_D_ens_observation_origins", "value": json.dumps(dens_origins, ensure_ascii=False),
         "note": "v1.0 export: 7 resolved extension rows constructed (D_ens/D_coord/positive = 21 obs); 4 A23-only isolated"},
        {"metric": "v1.0_constructed_observations_total", "value": sum(1 for o in obs if o["value_origin"] == "constructed"), "note": "all in A23 extension rows"},
        {"metric": "STRICT48_states", "value": len(labels), "note": "12 molecules x 4 states"},
        {"metric": "STRICT48_temperature_K", "value": json.dumps(labels_temp, ensure_ascii=False), "note": "all states must share the temperature"},
        {"metric": "STRICT48_weight_sum_min_max", "value": f"{min(weight_sums):.12f} .. {max(weight_sums):.12f}" if weight_sums else "", "note": "Boltzmann weight sums"},
        {"metric": "STRICT48_pool_limited", "value": json.dumps(pool, ensure_ascii=False), "note": ""},
        {"metric": "STRICT48_acceptance_status", "value": json.dumps(acc, ensure_ascii=False), "note": ""},
        {"metric": "coverage_12_of_360_pct", "value": round(100.0 * 12 / 360, 2), "note": "STRICT-48 molecules / 360 union; not representative"},
        {"metric": "coverage_23_of_360_pct", "value": round(100.0 * 23 / 360, 2), "note": "A23 / 360 union; not representative"},
        {"metric": "B_L6_primary_coverage", "value": "3/87 (eps), 3/58 (eta)", "note": "B RETURN_TO_A RTA-005; cannot infer whole population"},
    ]
    _write("ENSEMBLE_BOUNDARY_AUDIT.csv", ens_audit, ["metric", "value", "note"])
    _write("SOLVENT_PARAMETER_USAGE.csv", [
        {"parameter": "ALPB thf 7.58", "used_in": "w21.gfn2_homo_free_thf_ev / li_thf", "is_experimental_target": "false",
         "note": "fixed model dielectric parameter, not the molecule's experimental epsilon"},
        {"parameter": "ALPB benzaldehyde 18.0", "used_in": "w21.gfn2_homo_free_benzaldehyde_ev / li_benzaldehyde", "is_experimental_target": "false",
         "note": "fixed model parameter"},
        {"parameter": "ALPB water 80.4", "used_in": "w21.*_water_ev", "is_experimental_target": "false", "note": "fixed model parameter"},
        {"parameter": "SMD(water)", "used_in": "2.4 polar panel water; 2.4 explicit cluster; 2.3 high-level", "is_experimental_target": "false",
         "note": "continuum model, not experimental epsilon"},
        {"parameter": "SMD(acetonitrile)", "used_in": "A23/STRICT-48", "is_experimental_target": "false", "note": "continuum model"},
    ], ["parameter", "used_in", "is_experimental_target", "note"])

    # ------------------------------------------------------------------ CR134 selection
    task_scope = {}
    for c in cat:
        fid = c["feature_id"]
        if fid.startswith("core."):
            task_scope[fid] = "neutral_core"
        elif fid.startswith("w21."):
            if c["requires_li"] == "true":
                task_scope[fid] = "li_coordination"
            elif any(k in fid for k in ("IP_", "EA_", "state_legal", "homo_bound", "ea_positive")):
                task_scope[fid] = "negative_control"
            else:
                task_scope[fid] = "neutral_environment"
        elif fid.startswith("a23."):
            task_scope[fid] = "a23_exploratory"
        elif fid.startswith("ens."):
            task_scope[fid] = "ensemble_state"
        else:
            task_scope[fid] = "other"
    sel = []
    for r in fv:
        fid = r["feature_id"]; mid = r["molecule_id"]
        catr = cat_by[fid]
        val = r["value"]; elig = r["eligible"] == "true"; qc = r["qc_grade"]
        ms = r["microstate_id"]
        if elig and qc == "QC-A" and val != "":
            action, reason = "KEEP", "unique legal QC-A value"
        elif qc == "QC-B" and val != "":
            action, reason = "REVIEW", "QC-B exploratory/sensitivity only; not main model"
        elif qc == "QC-C":
            action, reason = "EXCLUDE", "QC-C negative control / non-target state"
        elif r["missing_reason"]:
            action, reason = "EXCLUDE", r["missing_reason"]
        elif qc == "QC-D":
            action, reason = "EXCLUDE", "QC-D missing/failed"
        else:
            action, reason = "EXCLUDE", "not eligible (qc=" + qc + ")"
        sel.append({
            "molecule_id": mid, "microstate_id": ms, "feature_id": fid, "context_id": r["context_id"],
            "feature_value_id": r["feature_value_id"], "task_scope": task_scope[fid],
            "action": action, "reason": reason, "rule_version": RULE_VERSION,
        })
    # multiple KEEP per (molecule_id, microstate_id, feature_id) -> halt column
    groups = defaultdict(list)
    for i, r in enumerate(sel):
        groups[(r["molecule_id"], r["microstate_id"], r["feature_id"])].append(i)
    conflicts_out = []
    for k, idxs in groups.items():
        keeps = [i for i in idxs if sel[i]["action"] == "KEEP"]
        if len(keeps) > 1:
            for i in idxs:
                sel[i]["action"] = "REVIEW"
                sel[i]["reason"] = "multiple KEEP contexts for the same task key; column halted, no averaging"
            conflicts_out.append({"molecule_id": k[0], "microstate_id": k[1], "feature_id": k[2],
                                  "n_keep": len(keeps), "disposition": "column halted; REVIEW"})
    _write("CONTEXT_SELECTION.csv", sel,
           ["molecule_id", "microstate_id", "feature_id", "context_id", "feature_value_id",
            "task_scope", "action", "reason", "rule_version"])
    _write("CONTEXT_CONFLICTS.csv", conflicts_out,
           ["molecule_id", "microstate_id", "feature_id", "n_keep", "disposition"])
    excl = []
    for i, r in enumerate(sel):
        if r["action"] != "KEEP":
            excl.append({"exclusion_id": f"EXC-{len(excl)+1:06d}", "molecule_id": r["molecule_id"],
                         "microstate_id": r["microstate_id"], "feature_id": r["feature_id"],
                         "context_id": r["context_id"], "feature_value_id": r["feature_value_id"],
                         "action": r["action"], "qc_grade": fv[i]["qc_grade"], "reason": r["reason"],
                         "rule_version": RULE_VERSION})
    _write("QC_EXCLUSIONS.csv", excl,
           ["exclusion_id", "molecule_id", "microstate_id", "feature_id", "context_id",
            "feature_value_id", "action", "qc_grade", "reason", "rule_version"])

    # blockers
    blockers = [
        {"blocker_id": "B11-01", "item": "A23 23/27 column version", "status": "UNTRACED",
         "evidence": "current A23=15 cols; A git history 15; B D04/D05 copies and B 1B return do not contain a 23/27-col A23",
         "next_action": "locate audited version or confirm not applicable", "owner": "A"},
        {"blocker_id": "B11-02", "item": "DEC 0.852 D / EA 2.557 D audit values", "status": "UNTRACED",
         "evidence": "A v1.0 core values 0.506/2.254 D; not found in A/B tables or D04/D05 snapshots",
         "next_action": "locate origin; do not average or fabricate", "owner": "A"},
        {"blocker_id": "B11-03", "item": "raw xTB Li Mulliken output", "status": "MISSING",
         "evidence": "B processed w21_li_coordination_layer only; no raw output in committed tables",
         "next_action": "provide raw xTB output for element-index/spin/column-offset check", "owner": "A/B"},
        {"blocker_id": "B11-04", "item": "geometry hashes for CORE239/W21/A23", "status": "MISSING",
         "evidence": "geometry_sha256 only for STRICT-48 (192 obs); historical processed tables have no per-molecule geometry files",
         "next_action": "export geometry files or hashes in a future release", "owner": "A"},
        {"blocker_id": "B11-05", "item": "A23-only structures PS/SN/THTO/ES", "status": "MISSING",
         "evidence": "no SMILES/structure in A committed tables", "next_action": "provide structure source", "owner": "A"},
        {"blocker_id": "B11-06", "item": "NMA tautomer conflict", "status": "UNRESOLVED",
         "evidence": "CNC(C)=O vs CN=C(C)O under same InChIKey; isolated", "next_action": "resolve microstate experimentally/with explicit protocol", "owner": "A"},
        {"blocker_id": "B11-07", "item": "L6/L8 coverage", "status": "PARTIAL_OPEN",
         "evidence": "B RETURN_TO_A RTA-005: ens only 3/87 eps, 3/58 eta; L8 many-body absent",
         "next_action": "broader ensemble/many-body tables; not in 1.1 increment", "owner": "A/B"},
        {"blocker_id": "B11-08", "item": "2.4 explicit water clusters", "status": "SCOPE_EXCLUDED",
         "evidence": "water-containing Li clusters must not be mapped to unsalted pure-liquid monomers",
         "next_action": "keep as QC evidence only; separate ion/environment context", "owner": "A"},
        {"blocker_id": "B11-09", "item": "2.5 results in 1.1 package", "status": "BY_DESIGN_EXCLUDED",
         "evidence": "2.5 is a separate research line; new results do not enter frozen 1.1 package",
         "next_action": "separate version if needed", "owner": "A"},
    ]
    _write("BLOCKERS.csv", blockers, ["blocker_id", "item", "status", "evidence", "next_action", "owner"])

    print("CR129-134 metadata OK:", {k: len(v) for k, v in {
        "core_avail": core_avail, "common": list(common), "pairs": pairs, "selection": sel,
        "exclusions": excl, "blockers": blockers}.items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
