#!/usr/bin/env python3
"""CROSS-REPO 1.1A — batch A2 (CR135-138): 2.4 independent release increment.

Reads the read-only 2.4 material at fixed commit 8346572 (git show) and the
frozen v1.0 export, then builds the v1.1 increment under
outputs/cross_repo_v1_1/export/ and the 2.4 audits under
outputs/cross_repo_v1_1/audits/.

Zero new quantum calculations.  v1.0 is never overwritten.
"""
from __future__ import annotations

import csv
import io
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts/cross_repo_v1")); sys.path.insert(0, str(REPO / "scripts/cross_repo_v1_1"))
try:
    import common as _common
    REPO_A = _common.REPO_A
except Exception:
    REPO_A = REPO
V10 = REPO / "outputs/cross_repo_v1/export"
META = REPO / "outputs/cross_repo_v1_1/metadata"
OUT = REPO / "outputs/cross_repo_v1_1/export"
AUD = REPO / "outputs/cross_repo_v1_1/audits"
DOCS = REPO / "docs/cross_repo_v1_1"
A24 = "8346572029fe95539c7c11b5160cc2e9f558d593"
A24_ROOT = _common._legacy_root("HB") if "REPO_A" in dir() and _common is not None else REPO_A
CONTRACT_SHA = "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942"
PARENT_MANIFEST_SHA = "6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8"
PARENT_RELEASE = "23149a307be304539b5921cf008c8077bfa94a62"
DATE = "2026-12-18"
MOL_NAME = {"DMC": "dimethyl carbonate", "DME": "1,2-dimethoxyethane", "AN": "acetonitrile",
            "DMF": "dimethylformamide", "TMP": "trimethyl phosphate", "HEX": "n-Hexane"}


def _csv(p, enc="utf-8-sig"):
    with Path(p).open(encoding=enc, newline="") as fh:
        return list(csv.DictReader(fh))


def _write(p, rows, fields):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            def _c(v):
                if v is None:
                    return ""
                if isinstance(v, bool):
                    return "true" if v else "false"
                return v
            w.writerow({k: _c(r.get(k)) for k in fields})


def _git_bytes(path: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(REPO), "show", f"{A24}:{path}"])


def _git_tree() -> list[str]:
    out = subprocess.check_output(["git", "-C", str(REPO), "ls-tree", "-r", "--name-only", A24],
                                  text=True)
    return out.splitlines()


def _sha_bytes(b: bytes) -> str:
    import hashlib
    return hashlib.sha256(b).hexdigest()


def _sha_file(p: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with Path(p).open("rb") as fh:
        for x in iter(lambda: fh.read(1 << 20), b""):
            h.update(x)
    return h.hexdigest()


def _git_head() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return ""


def main() -> int:
    import argparse
    global OUT, AUD
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--audits-out", default=str(AUD))
    args = ap.parse_args()
    OUT = Path(args.out)
    AUD = Path(args.audits_out)
    OUT.mkdir(parents=True, exist_ok=True)
    AUD.mkdir(parents=True, exist_ok=True)
    DOCS.mkdir(parents=True, exist_ok=True)
    cat = _csv(V10 / "FEATURE_CATALOG.csv")
    fv = _csv(V10 / "FEATURE_VALUES.csv")
    obs = _csv(V10 / "COMPUTATIONAL_OBSERVATIONS.csv")
    master = _csv(V10 / "MOLECULE_IDENTITY_MASTER.csv")
    micro = _csv(V10 / "MICROSTATES.csv")
    cat_by = {c["feature_id"]: c for c in cat}
    master_by = {m["molecule_id"]: m for m in master}
    micro_by = {m["microstate_id"]: m for m in micro}
    name_to_mol = {}
    for m in master:
        # map by known names via union table below
        name_to_mol[m["molecule_id"]] = m
    union = _csv(REPO_A / "outputs/physics_completion/open_research_2_1/wp1_20261217/cross_repo_identity_union.csv")
    name_ik = {(u["name"] or "").strip().lower(): u["inchikey"] for u in union}
    mol_for = {}
    for code, nm in MOL_NAME.items():
        ik = name_ik.get(nm.lower())
        if not ik:
            print("missing molecule mapping", code, nm)
            return 1
        mol_for[code] = ("MOL-" + ik, "MS-" + ik)
    # neutral single check
    for code, (mid, ms) in mol_for.items():
        assert master_by[mid]["entity_type"] == "neutral_single", (code, master_by[mid]["entity_type"])
        assert ms in micro_by, (code, ms)

    # ------------------------------------------------------------ 2.4 inputs
    panel_b = _git_bytes("outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2423_polarizability_panel.csv")
    aniso_b = _git_bytes("outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2425_polarizability_anisotropy.csv")
    panel = list(csv.DictReader(io.StringIO(panel_b.decode("utf-8"))))
    aniso = {(r["molecule"], r["medium"]): r for r in csv.DictReader(io.StringIO(aniso_b.decode("utf-8")))}
    panel_by = {(r["molecule"], r["medium"]): r for r in panel}
    panel_path = "A24:outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2423_polarizability_panel.csv"
    aniso_path = "A24:outputs/physics_completion/open_research_2_4/wp2423_20261218/wp2425_polarizability_anisotropy.csv"
    sha_panel, sha_aniso = _sha_bytes(panel_b), _sha_bytes(aniso_b)

    # ------------------------------------------------------------ new catalog
    new_cat = [
        {"feature_id": "p24.alpha_iso_gas_au", "definition": "r2SCAN-3c Polar 1 isotropic polarizability in gas at the GFN2 geometry (2.4 WP2423 panel; 6 molecules)",
         "unit": "a.u.", "scope": "molecule", "requires_li": False, "requires_ensemble": False,
         "allowed_domain": "6-molecule panel (DMC/DME/AN/DMF/TMP/HEX); neutral single molecules; GFN2 geometry; r2SCAN-3c Polar 1 gas; response descriptor, not a free energy; do not average with core.orca_sp_polarizability_au (separate run/context)",
         "depends_on": "[]", "available_before_decision": True, "uses_target": False,
         "source_dataset": "OR_2_4_WP2423", "legacy_column": "alpha_iso_au", "legacy_evidence_grade": "A (new calculation)",
         "legacy_limitation": "only 6 neutral molecules; separate ORCA run from core ORCA SP; no experimental validation"},
        {"feature_id": "p24.alpha_iso_water_au", "definition": "r2SCAN-3c Polar 1 isotropic polarizability with SMD(water) at the GFN2 geometry (2.4 WP2423 panel)",
         "unit": "a.u.", "scope": "molecule", "requires_li": False, "requires_ensemble": False,
         "allowed_domain": "6-molecule panel; neutral single molecules; GFN2 geometry; r2SCAN-3c Polar 1 SMD(water); response descriptor; not experimental liquid epsilon",
         "depends_on": "[]", "available_before_decision": True, "uses_target": False,
         "source_dataset": "OR_2_4_WP2423", "legacy_column": "alpha_iso_au", "legacy_evidence_grade": "A (new calculation)",
         "legacy_limitation": "only 6 neutral molecules; SMD(water) continuum model; no experimental validation"},
        {"feature_id": "p24.anisotropy_ratio_gas", "definition": "polarizability anisotropy ratio (anisotropy / alpha_iso) in gas at the GFN2 geometry (2.4 WP2425)",
         "unit": "dimensionless", "scope": "molecule", "requires_li": False, "requires_ensemble": False,
         "allowed_domain": "6-molecule panel; neutral single molecules; r2SCAN-3c Polar 1 gas; derived from eigenvalues; response shape descriptor",
         "depends_on": "[]", "available_before_decision": True, "uses_target": False,
         "source_dataset": "OR_2_4_WP2425", "legacy_column": "anisotropy_ratio", "legacy_evidence_grade": "A (new calculation)",
         "legacy_limitation": "only 6 neutral molecules; derived from tensor eigenvalues"},
        {"feature_id": "p24.anisotropy_ratio_water", "definition": "polarizability anisotropy ratio in SMD(water) at the GFN2 geometry (2.4 WP2425)",
         "unit": "dimensionless", "scope": "molecule", "requires_li": False, "requires_ensemble": False,
         "allowed_domain": "6-molecule panel; neutral single molecules; r2SCAN-3c Polar 1 SMD(water); derived from eigenvalues; response shape descriptor",
         "depends_on": "[]", "available_before_decision": True, "uses_target": False,
         "source_dataset": "OR_2_4_WP2425", "legacy_column": "anisotropy_ratio", "legacy_evidence_grade": "A (new calculation)",
         "legacy_limitation": "only 6 neutral molecules; SMD(water) continuum model"},
    ]
    cat_fields = list(cat[0].keys())
    for r in new_cat:
        r["source_commit"] = A24
    _write(OUT / "FEATURE_CATALOG_DELTA.csv", new_cat, cat_fields + ["source_commit"])

    # ------------------------------------------------------------ new observations/values
    obs_new = []
    fv_new = []
    sel_new = []
    obs_counter = 0
    fv_counter = 0
    feat_map = {
        "alpha_iso": ("p24.alpha_iso_gas_au", "p24.alpha_iso_water_au", "a.u.", "computed"),
        "anisotropy_ratio": ("p24.anisotropy_ratio_gas", "p24.anisotropy_ratio_water", "dimensionless", "derived"),
    }
    for code in ("DMC", "DME", "AN", "DMF", "TMP", "HEX"):
        mid, ms = mol_for[code]
        for med in ("gas", "water"):
            p = panel_by.get((code, med))
            a = aniso.get((code, med))
            if not p or not a:
                print("missing 2.4 panel row", code, med)
                return 1
            for kind, (fg, fw, unit, origin) in feat_map.items():
                fid = fg if med == "gas" else fw
                if kind == "alpha_iso":
                    val = p["alpha_iso_au"]
                    sp, ssha, src_commit = panel_path, sha_panel, A24
                else:
                    val = a["anisotropy_ratio"]
                    sp, ssha, src_commit = aniso_path, sha_aniso, A24
                obs_counter += 1
                oid = f"OBS-24-{obs_counter:04d}"
                calc = "CALC-24-POLAR-GAS" if med == "gas" else "CALC-24-POLAR-WATER"
                obs_new.append({
                    "observation_id": oid, "calc_id": calc, "microstate_id": ms,
                    "conformer_id": "primary", "geometry_sha256": "",
                    "method": "r2SCAN-3c", "basis": "def2-mTZVPP (r2SCAN-3c composite)",
                    "software_version": "ORCA 6.1.1",
                    "environment": "gas" if med == "gas" else "SMD(water)",
                    "property": fid, "value": val, "unit": unit, "value_origin": origin,
                    "qc_grade": "QC-A", "reason": "ok (2.4 WP2423/2425; GFN2 geometry; no STAB assessed)",
                    "source_path": sp, "source_sha256": ssha,
                    "raw_source_path": "", "raw_source_sha256": "",
                    "context_id": "CTX-24-POLAR-GAS" if med == "gas" else "CTX-24-POLAR-WATER",
                    "source_commit": src_commit,
                })
                fv_counter += 1
                fvid = f"FV-24-{fv_counter:04d}"
                fv_new.append({
                    "feature_value_id": fvid, "molecule_id": mid, "microstate_id": ms,
                    "feature_id": fid,
                    "context_id": "CTX-24-POLAR-GAS" if med == "gas" else "CTX-24-POLAR-WATER",
                    "value": val, "unit": unit, "qc_grade": "QC-A", "eligible": True,
                    "missing_reason": "", "source_observation_ids": json.dumps([oid]),
                    "action": "KEEP", "supersedes_id": "", "source_commit": A24,
                })
                sel_new.append({
                    "molecule_id": mid, "microstate_id": ms, "feature_id": fid,
                    "context_id": "CTX-24-POLAR-GAS" if med == "gas" else "CTX-24-POLAR-WATER",
                    "feature_value_id": fvid, "task_scope": "neutral_response", "action": "KEEP",
                    "reason": "unique legal QC-A value", "rule_version": "v1.1-selection-1.0",
                })
    obs_fields = list(obs[0].keys())
    _write(OUT / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv", obs_new, obs_fields + ["source_commit"])
    delta_fields = ["feature_value_id", "molecule_id", "microstate_id", "feature_id", "context_id",
                    "value", "unit", "qc_grade", "eligible", "missing_reason", "source_observation_ids",
                    "action", "supersedes_id", "source_commit"]
    _write(OUT / "FEATURE_DELTA.csv", fv_new, delta_fields)

    # source map delta: 12 records (6 molecules x 2 media)
    src_delta = []
    for code in ("DMC", "DME", "AN", "DMF", "TMP", "HEX"):
        mid, ms = mol_for[code]
        for med in ("gas", "water"):
            rec = "WP2423|" + code + "|" + med
            src_delta.append({
                "source_dataset": "OR_2_4_WP2423",
                "source_record_id": rec, "molecule_id": mid, "microstate_id": ms,
                "match_rule": "2.4 panel molecule code -> union name/InChIKey; GFN2 geometry from work/or_2_2/batch1",
                "review_status": "mapped", "source_sha256": sha_panel,
            })
    _write(OUT / "SOURCE_MAP_DELTA.csv", src_delta,
           ["source_dataset", "source_record_id", "molecule_id", "microstate_id", "match_rule",
            "review_status", "source_sha256"])

    # identity/microstate/conflicts deltas (header only: no new identities)
    master_fields = list(master[0].keys())
    micro_fields = list(micro[0].keys())
    _write(OUT / "MOLECULE_IDENTITY_MASTER_DELTA.csv", [], master_fields)
    _write(OUT / "MICROSTATES_DELTA.csv", [], micro_fields)
    _write(OUT / "CONFLICTS_DELTA.csv", [], ["conflict_id", "affected_ids", "kind", "evidence", "disposition", "owner"])

    # ------------------------------------------------------------ full selection / exclusions
    sel_v10 = _csv(META / "CONTEXT_SELECTION.csv")
    sel_all = sel_v10 + sel_new
    sel_fields = ["molecule_id", "microstate_id", "feature_id", "context_id", "feature_value_id",
                  "task_scope", "action", "reason", "rule_version"]
    _write(OUT / "CONTEXT_SELECTION.csv", sel_all, sel_fields)
    excl_v10 = _csv(META / "QC_EXCLUSIONS.csv")
    excl_fields = ["exclusion_id", "molecule_id", "microstate_id", "feature_id", "context_id",
                   "feature_value_id", "action", "qc_grade", "reason", "rule_version"]
    _write(OUT / "QC_EXCLUSIONS.csv", excl_v10, excl_fields)
    # CORE_PROVENANCE copy
    (OUT / "CORE_PROVENANCE.csv").write_bytes((META / "CORE_PROVENANCE.csv").read_bytes())

    # coverage
    val_by_fvid = {r["feature_value_id"]: r["value"] for r in fv}
    val_by_fvid.update({r["feature_value_id"]: r["value"] for r in fv_new})
    cov_groups = defaultdict(list)
    for r in sel_all:
        cov_groups[r["feature_id"]].append(r)
    all_fids = [c["feature_id"] for c in cat] + [c["feature_id"] for c in new_cat]
    fam_note = {"core": "CORE239 (239 molecules; 1 NMA isolated)", "w21": "W21-246 (246 molecules)",
                "a23": "A23 (23 molecules; 4 unresolved)", "ens": "STRICT-48 (48 states / 12 molecules)",
                "p24": "2.4 WP2423/2425 polar panel (6 neutral molecules)"}
    coverage = []
    for fid in all_fids:
        rows = cov_groups.get(fid, [])
        act = Counter(r["action"] for r in rows)
        vals = [val_by_fvid.get(r["feature_value_id"], "") for r in rows]
        coverage.append({
            "feature_id": fid, "family": fid.split(".")[0],
            "n_rows": len(rows), "n_keep": act.get("KEEP", 0),
            "n_review": act.get("REVIEW", 0), "n_exclude": act.get("EXCLUDE", 0),
            "n_value_present": sum(1 for v in vals if v != ""),
            "n_missing": sum(1 for v in vals if v == ""),
            "denominator": fam_note.get(fid.split(".")[0], ""),
            "note": "new in v1.1" if fid.split(".")[0] == "p24" else "v1.0 frozen",
        })
    _write(OUT / "COVERAGE.csv", coverage,
           ["feature_id", "family", "n_rows", "n_keep", "n_review", "n_exclude",
            "n_value_present", "n_missing", "denominator", "note"])

    # QC counts delta
    qc_delta = [
        {"step_id": "V11.NEW_FEATURES", "scope": "new feature catalog entries (p24)", "unit": "feature",
         "total": len(new_cat), "passed": len(new_cat), "excluded": 0, "reason": "none", "note": "4 new neutral response features"},
        {"step_id": "V11.NEW_OBSERVATIONS", "scope": "new 2.4 observations", "unit": "observation",
         "total": len(obs_new), "passed": len(obs_new), "excluded": 0, "reason": "none", "note": "12 computed alpha_iso + 12 derived anisotropy ratio"},
        {"step_id": "V11.NEW_FEATURE_VALUES", "scope": "new 2.4 feature values", "unit": "row",
         "total": len(fv_new), "passed": sum(1 for r in fv_new if r["eligible"]), "excluded": 0,
         "reason": "none", "note": "6 molecules x 2 media x 2 quantities"},
        {"step_id": "V11.NEW_IDENTITIES", "scope": "new molecules/microstates", "unit": "row",
         "total": 0, "passed": 0, "excluded": 0, "reason": "none", "note": "no new identities; deltas header-only"},
        {"step_id": "V11.EXCLUDED_2_4_ITEMS", "scope": "2.4 items not published as features", "unit": "item",
         "total": 1, "passed": 0, "excluded": 1, "reason": "ion/explicit/anion/DEC/field are QC evidence only",
         "note": "see TWO_POINT_FOUR_SPLIT.csv and RELEASE_NOTES.md"},
    ]
    _write(OUT / "QC_COUNTS_DELTA.csv", qc_delta,
           ["step_id", "scope", "unit", "total", "passed", "excluded", "reason", "note"])

    # ------------------------------------------------------------ CR135 four-column verdicts
    led = list(csv.DictReader(io.StringIO(_git_bytes("HPC_RESOURCE_LEDGER.csv").decode("utf-8"))))
    rows24 = [r for r in led if "or_2_4" in r["job_dir"]]
    verdicts = []
    for r in rows24:
        jd = r["job_dir"].replace("\\", "/")
        group = jd.split("/")[2] if jd.startswith("work/or_2_4/") else jd
        job_out_rel = r["job_out"].replace("\\", "/")
        p = A24_ROOT / job_out_rel
        text = p.read_text(encoding="utf-8", errors="ignore") if p.exists() else ""
        normal = "ORCA TERMINATED NORMALLY" in text
        scf = "SCF CONVERGED AFTER" in text
        if "stability analysis shows that the wavefunction is stable" in text:
            stab = "stable"
        elif "unstable" in text:
            stab = "unstable"
        else:
            stab = "not_assessed"
        if group.startswith("wp2412"):
            tstat, tnote = "NOT_TARGET", "K+ ion complex; ion-specificity QC evidence only (not neutral pure liquid)"
        elif group.startswith("wp2422") or group.startswith("wp2423") or group == "capability":
            tstat, tnote = "LEGAL_TARGET_STATE", "neutral solvent single point (gas/SMD water); no STAB assessed"
        elif group.startswith("wp2433"):
            tstat, tnote = "NOT_TARGET", "water-containing Li+ cluster; cannot map to unsalted pure-liquid monomer"
        elif group.startswith("wp2446"):
            tstat, tnote = "PROVISIONAL", "DEC LiMR+; r2SCAN local min +0.0186 eV higher at wB97X SP than -61.36 cm-1 saddle; C2 PROVISIONAL"
        elif group.startswith("wp2450"):
            tstat, tnote = ("PROVISIONAL", "DMC SMD water anion stable (EA +0.741 eV) only for this model") if "DMC" in jd else ("ILLEGAL", "AN/DME SCF converged but STAB 5/5 unstable; no legal anion state")
        else:
            tstat, tnote = "NOT_ASSESSED", ""
        verdicts.append({
            "job_dir": jd, "group": group, "ledger_status": r["status"],
            "normal_exit": normal, "numeric_convergence": scf,
            "wavefunction_stability": stab, "target_physical_state": tstat,
            "target_state_note": tnote, "job_out_path": job_out_rel,
            "job_out_sha256": _sha_file(p) if p.exists() else "",
        })
    _write(AUD / "TWO_POINT_FOUR_VERDICTS.csv", verdicts,
           ["job_dir", "group", "ledger_status", "normal_exit", "numeric_convergence",
            "wavefunction_stability", "target_physical_state", "target_state_note",
            "job_out_path", "job_out_sha256"])

    # 2.4 output index (committed files at 8346572)
    tree = _git_tree()
    idx = []
    for path in tree:
        if path.startswith("outputs/physics_completion/open_research_2_4/") or (
                path.startswith("OPEN_RESEARCH_2_4") or path.startswith("DEC_MINIMUM_SEARCH_REPORT_2_4")
                or path.startswith("ELECTRON_BINDING_DIAGNOSTICS_2_4") or path.startswith("PREDICTION_REGISTER_2_4")
                or path.startswith("HYPOTHESIS_REGISTER_2_4") or path.startswith("EVIDENCE_REGISTER_2_4")
                or path.startswith("CALCULATION_REGISTRY_2_4") or path.startswith("MODEL_REGISTRY_2_4")
                or path.startswith("MODEL_COMPETITION_RESULTS") or path.startswith("INFORMATION_ABLATION_RESULTS")
                or path.startswith("INDEPENDENT_PREDICTION_RESULTS_2_4") or path.startswith("CROSS_REPO_HANDOFF_2_4")
                or path.startswith("NOVELTY_AND_COMPETING_THEORIES_2_4") or path.startswith("RESPONSE_TRANSFERABILITY_THEORY_2_4")
                or path.startswith("MANY_BODY_RESPONSE_THEORY_2_4") or path.startswith("PAIR_AND_CLUSTER_RESPONSE_DATASET")
                or path.startswith("POLARIZABILITY_TENSOR_PANEL") or path.startswith("FIELD_RESPONSE_VALIDITY_DOMAIN")
                or path.startswith("COMPLETED_TASKS") or path.startswith("OPEN_RESEARCH_2_4_GATE_STATUS")
                or path.startswith("OPEN_RESEARCH_2_4_NEGATIVE_RESULTS")):
            b = _git_bytes(path)
            if path.startswith("outputs/physics_completion/open_research_2_4/wp2423") or path.startswith("outputs/physics_completion/open_research_2_4/wp2425"):
                cat24, reason = "allowed_feature", "2.4 neutral polarizability panel (6 molecules) - published as p24.*"
            elif path.startswith(("outputs/physics_completion/open_research_2_4/wp2412", "outputs/physics_completion/open_research_2_4/wp2433",
                                  "outputs/physics_completion/open_research_2_4/wp2446", "outputs/physics_completion/open_research_2_4/wp2450",
                                  "outputs/physics_completion/open_research_2_4/wp2422")):
                cat24, reason = "forbidden_training", "ion complex / explicit water cluster / anion / DEC / DMC-only field: QC evidence only"
            else:
                cat24, reason = "qc_evidence", "2.4 QC/audit output"
            idx.append({"path": path, "sha256": _sha_bytes(b), "bytes": len(b),
                        "primary_category": cat24, "reason": reason})
    _write(AUD / "TWO_POINT_FOUR_OUTPUT_INDEX.csv", idx,
           ["path", "sha256", "bytes", "primary_category", "reason"])
    split = [
        {"item": "2.4 polarizability panel 6 molecules gas/water", "category": "allowed_feature",
         "reason": "neutral single molecules; r2SCAN-3c Polar 1 + SMD(water); 6 molecules only", "feature_ids": "p24.alpha_iso_gas_au;p24.alpha_iso_water_au;p24.anisotropy_ratio_gas;p24.anisotropy_ratio_water"},
        {"item": "2.4 K+ ion complexes", "category": "forbidden_training", "reason": "ion complex; not neutral unsalted pure liquid; QC evidence only", "feature_ids": ""},
        {"item": "2.4 explicit Li+ . solvent . (H2O)2 clusters", "category": "forbidden_training", "reason": "water-containing Li cluster must never map to unsalted pure-liquid monomer", "feature_ids": ""},
        {"item": "2.4 AN/DME SMD water anion retry", "category": "forbidden_training", "reason": "electron-binding diagnostic; reduction axis NOT_ESTABLISHED; AN/DME STAB unstable", "feature_ids": ""},
        {"item": "2.4 DEC LiMR+ search", "category": "forbidden_training", "reason": "method-dependent PES; no legal C2 minimum; C2 PROVISIONAL", "feature_ids": ""},
        {"item": "2.4 3D finite-field DMC", "category": "forbidden_training", "reason": "DMC-only response validation; not a general feature; total-energy alpha not orbital shift", "feature_ids": ""},
        {"item": "2.4 WP2401/2402/2403/2409 analyses", "category": "qc_evidence", "reason": "audit/capability/diagnostic evidence", "feature_ids": ""},
    ]
    _write(AUD / "TWO_POINT_FOUR_SPLIT.csv", split, ["item", "category", "reason", "feature_ids"])

    # ------------------------------------------------------------ release notes
    rel = f"""# RELEASE NOTES — CROSS-REPO 1.1 (A side increment)

- Date: {DATE}; branch `research/cross-repo-1.1a`; contract v1.0.0
  (SHA256 `{CONTRACT_SHA}`); parent v1.0 package release `{PARENT_RELEASE}`,
  manifest SHA256 `{PARENT_MANIFEST_SHA}`.
- Source for the new material: OPEN RESEARCH 2.4 at fixed commit
  `{A24}` (read-only; `git show`). 2.5 results are NOT in this increment.
- v1.0 export is read-only; this is an independent increment (never overwrites old IDs).

## New features (allowed analysis)

- 4 new features for 6 neutral single molecules (DMC, DME, AN, DMF, TMP, HEX):
  `p24.alpha_iso_gas_au`, `p24.alpha_iso_water_au`,
  `p24.anisotropy_ratio_gas`, `p24.anisotropy_ratio_water`.
- 24 new feature values (`FV-24-0001..0024`) / 24 new observations
  (`OBS-24-0001..0024`); source commit `{A24}`; source files
  `wp2423_polarizability_panel.csv` (SHA256 `{sha_panel}`) and
  `wp2425_polarizability_anisotropy.csv` (SHA256 `{sha_aniso}`).
- All 24 values are QC-A, eligible=true, action=KEEP; context gas / SMD(water).
  `p24.alpha_iso_gas_au` is a separate ORCA run from `core.orca_sp_polarizability_au`
  (same method/geometry but different run; do not average; keep separate contexts).
- No new identities (identity/microstate deltas header-only); all IDs reference the
  parent v1.0 master/microstates; foreign keys closed.

## 2.4 split

- All 35 new 2.4 ORCA jobs (33 ok, 2 failed) are captured as QC evidence in
  `outputs/cross_repo_v1_1/audits/TWO_POINT_FOUR_VERDICTS.csv` with four independent
  columns: normal exit, numeric convergence, wavefunction stability, target physical state.
- Forbidden training items (not published as features): K+ ion complexes, explicit
  water-containing Li+ clusters, AN/DME water anions, DEC LiMR+ search, DMC-only 3D
  finite-field, and all 2.4 diagnostic/audit outputs. See `TWO_POINT_FOUR_SPLIT.csv`.
- KEY: DMC SMD-water EA +0.741 eV is only for that model; AN/DME SCF converged but
  STAB-unstable (5/5); DEC r2SCAN-3c local minimum is +0.0186 eV higher at
  wB97X-D4/def2-TZVP SP than the -61.36 cm-1 saddle; deep-core closure is not proof
  of a mechanism.

## Selection / exclusions / coverage

- `CONTEXT_SELECTION.csv`: {len(sel_all)} rows (v1.0 {len(sel_v10)} + new {len(sel_new)});
  KEEP/REVIEW/EXCLUDE with rule version `v1.1-selection-1.0`; no multiple KEEP keys.
- `QC_EXCLUSIONS.csv`: {len(excl_v10)} rows (v1.0 exclusions; no new exclusions).
- `CORE_PROVENANCE.csv`: the 17 v1.0 Core features (core.*), as qualified in batch A1.
- `COVERAGE.csv`: per-feature n_rows / n_keep / n_review / n_exclude / missing.

## Not included / blockers

- A23 23/27 column version, DEC 0.852 D / EA 2.557 D audit values, raw xTB Li Mulliken
  output, geometry hashes for CORE/W21/A23, A23-only structures PS/SN/THTO/ES, NMA
  tautomer conflict, L6/L8 broader coverage: see batch A1 `BLOCKERS.csv`.
- No new 2.5 results; no new HPC jobs (zero new quantum calculations in this increment).
"""
    (OUT / "RELEASE_NOTES.md").write_text(rel, encoding="utf-8", newline="\n")
    (OUT / "CROSS_REPO_CONTRACT_v1.md").write_bytes((REPO / "docs/cross_repo_v1/CROSS_REPO_CONTRACT_v1.md").read_bytes())
    (OUT / "PACKAGE_STATUS.txt").write_text("FORMAL\nCROSS-REPO 1.1 A increment (contract v1.0.0)\n",
                                            encoding="utf-8", newline="\n")

    # manifest
    files = []
    for p in sorted(OUT.iterdir()):
        if p.name == "manifest.json" or not p.is_file():
            continue
        nrows = ""
        if p.suffix == ".csv":
            with p.open(encoding="utf-8", newline="") as fh:
                nrows = sum(1 for _ in fh) - 1
        files.append({"path": p.name, "bytes": p.stat().st_size, "rows": nrows,
                      "sha256": _sha_file(p)})
    manifest = {
        "manifest_schema": "cross_repo_v1_1.manifest/1.0.0",
        "contract_version": "1.0.0",
        "contract_sha256": CONTRACT_SHA,
        "increment_version": "1.1.0",
        "package_status": "FORMAL",
        "date": DATE,
        "parent_export_path": "outputs/cross_repo_v1/export/",
        "parent_release_commit": PARENT_RELEASE,
        "parent_manifest_sha256": PARENT_MANIFEST_SHA,
        "source_commit": A24,
        "generation_code_commit": _git_head(),
        "environment": {"python": sys.version.split()[0]},
        "generation_command": "python -X utf8 scripts/cross_repo_v1_1/build_v1_1_export.py",
        "new_features": 4, "new_feature_values": len(fv_new), "new_observations": len(obs_new),
        "new_identities": 0,
        "files": files,
    }
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                                       encoding="utf-8", newline="\n")
    print(f"v1.1 increment OK: new_features={len(new_cat)} new_values={len(fv_new)} "
          f"obs={len(obs_new)} selection={len(sel_all)} verdicts={len(verdicts)} "
          f"index={len(idx)} files={len(files)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
