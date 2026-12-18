#!/usr/bin/env python3
"""Validate a CROSS-REPO 1.1A increment against contract v1.0 rules and the parent v1.0 package."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONTRACT_SHA = "cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942"
A24 = "8346572029fe95539c7c11b5160cc2e9f558d593"
PARENT_DEFAULT = REPO / "outputs/cross_repo_v1/export"


def _rows(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _null(v):
    return v is None or str(v).strip() == ""


def validate_increment(inc_dir: Path, parent_dir: Path | None = None):
    inc_dir = Path(inc_dir)
    parent_dir = Path(parent_dir) if parent_dir else PARENT_DEFAULT
    issues: list[str] = []
    info: dict = {}

    def err(m):
        issues.append(m)

    required = ["manifest.json", "CORE_PROVENANCE.csv", "CONTEXT_SELECTION.csv", "FEATURE_DELTA.csv",
                "QC_EXCLUSIONS.csv", "COVERAGE.csv", "RELEASE_NOTES.md", "PACKAGE_STATUS.txt",
                "CROSS_REPO_CONTRACT_v1.md", "FEATURE_CATALOG_DELTA.csv",
                "COMPUTATIONAL_OBSERVATIONS_DELTA.csv", "SOURCE_MAP_DELTA.csv",
                "MOLECULE_IDENTITY_MASTER_DELTA.csv", "MICROSTATES_DELTA.csv",
                "CONFLICTS_DELTA.csv", "QC_COUNTS_DELTA.csv"]
    for f in required:
        if not (inc_dir / f).exists():
            err(f"required file missing: {f}")
    if (inc_dir / "CROSS_REPO_CONTRACT_v1.md").exists():
        if _sha(inc_dir / "CROSS_REPO_CONTRACT_v1.md") != CONTRACT_SHA:
            err("contract sha256 mismatch")
    status = (inc_dir / "PACKAGE_STATUS.txt").read_text(encoding="utf-8").strip().splitlines()[0] if (inc_dir / "PACKAGE_STATUS.txt").exists() else ""
    if status != "FORMAL":
        err(f"PACKAGE_STATUS must be FORMAL, got {status!r}")
    info["package_status"] = status

    # parent package checks
    pman = parent_dir / "manifest.json"
    if not pman.exists():
        err("parent manifest missing")
        pman_d = {}
    else:
        pman_d = json.loads(pman.read_text(encoding="utf-8"))
        for f in pman_d.get("files", []):
            p = parent_dir / f["path"]
            if not p.exists():
                err(f"parent file missing: {f['path']}")
            elif _sha(p) != f["sha256"]:
                err(f"parent file hash mismatch: {f['path']}")
    # manifest
    man = {}
    if (inc_dir / "manifest.json").exists():
        man = json.loads((inc_dir / "manifest.json").read_text(encoding="utf-8"))
        if man.get("contract_sha256") != CONTRACT_SHA:
            err("manifest contract_sha256 mismatch")
        if pman.exists():
            psha = _sha(pman)
            if man.get("parent_manifest_sha256") != psha:
                err("manifest parent_manifest_sha256 does not match parent package")
        listed = {f["path"]: f for f in man.get("files", [])}
        for p in sorted(inc_dir.iterdir()):
            if not p.is_file() or p.name == "manifest.json":
                continue
            if p.name not in listed:
                err(f"manifest missing entry for {p.name}")
            else:
                if listed[p.name]["sha256"] != _sha(p):
                    err(f"manifest sha256 mismatch for {p.name}")
                if int(listed[p.name].get("bytes", -1)) != p.stat().st_size:
                    err(f"manifest bytes mismatch for {p.name}")
        for f in listed:
            if not (inc_dir / f).exists():
                err(f"manifest lists missing file {f}")
        info["source_commit"] = man.get("source_commit")

    # load tables
    try:
        v_cat = _rows(parent_dir / "FEATURE_CATALOG.csv")
        v_fv = _rows(parent_dir / "FEATURE_VALUES.csv")
        v_obs = _rows(parent_dir / "COMPUTATIONAL_OBSERVATIONS.csv")
        v_master = _rows(parent_dir / "MOLECULE_IDENTITY_MASTER.csv")
        v_micro = _rows(parent_dir / "MICROSTATES.csv")
        v_cat_by = {r["feature_id"]: r for r in v_cat}
        v_fv_by = {r["feature_value_id"]: r for r in v_fv}
        v_obs_by = {r["observation_id"]: r for r in v_obs}
        v_mol = {r["molecule_id"] for r in v_master}
        v_ms = {r["microstate_id"] for r in v_micro}
        v_entity = {r["molecule_id"]: r["entity_type"] for r in v_master}
        v_ms_status = {r["microstate_id"]: r["identity_status"] for r in v_micro}
    except Exception as e:
        err(f"cannot load parent tables: {e}")
        return False, issues, info

    cat_d = _rows(inc_dir / "FEATURE_CATALOG_DELTA.csv") if (inc_dir / "FEATURE_CATALOG_DELTA.csv").exists() else []
    obs_d = _rows(inc_dir / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv") if (inc_dir / "COMPUTATIONAL_OBSERVATIONS_DELTA.csv").exists() else []
    fv_d = _rows(inc_dir / "FEATURE_DELTA.csv") if (inc_dir / "FEATURE_DELTA.csv").exists() else []
    sel = _rows(inc_dir / "CONTEXT_SELECTION.csv") if (inc_dir / "CONTEXT_SELECTION.csv").exists() else []
    exc = _rows(inc_dir / "QC_EXCLUSIONS.csv") if (inc_dir / "QC_EXCLUSIONS.csv").exists() else []
    cov = _rows(inc_dir / "COVERAGE.csv") if (inc_dir / "COVERAGE.csv").exists() else []
    corep = _rows(inc_dir / "CORE_PROVENANCE.csv") if (inc_dir / "CORE_PROVENANCE.csv").exists() else []
    src_d = _rows(inc_dir / "SOURCE_MAP_DELTA.csv") if (inc_dir / "SOURCE_MAP_DELTA.csv").exists() else []
    ident_d = _rows(inc_dir / "MOLECULE_IDENTITY_MASTER_DELTA.csv") if (inc_dir / "MOLECULE_IDENTITY_MASTER_DELTA.csv").exists() else []
    micro_d = _rows(inc_dir / "MICROSTATES_DELTA.csv") if (inc_dir / "MICROSTATES_DELTA.csv").exists() else []
    conf_d = _rows(inc_dir / "CONFLICTS_DELTA.csv") if (inc_dir / "CONFLICTS_DELTA.csv").exists() else []

    cat_d_by = {r["feature_id"]: r for r in cat_d}
    obs_d_by = {r["observation_id"]: r for r in obs_d}
    fv_d_by = {r["feature_value_id"]: r for r in fv_d}

    # delta catalog checks
    if len(cat_d) != 4:
        err(f"FEATURE_CATALOG_DELTA expected 4 rows, got {len(cat_d)}")
    if ident_d or micro_d:
        err("identity/microstate deltas must be header-only (no new identities)")
    for r in cat_d:
        fid = r.get("feature_id", "")
        if fid in v_cat_by:
            err(f"delta feature id collides with v1.0: {fid}")
        if r.get("uses_target") != "false":
            err(f"{fid} uses_target must be false")
        if r.get("requires_li") != "false":
            err(f"{fid} requires_li must be false (neutral response feature)")
        if r.get("available_before_decision") not in ("true", "false"):
            err(f"{fid} available_before_decision invalid")
        if not fid.startswith("p24."):
            err(f"unexpected delta feature id {fid}")
        if any(k in fid for k in ("li", "cluster", "anion", "target", "epsilon")):
            err(f"forbidden feature naming/scope: {fid}")
    # duplicate PKs
    for name, rows, key in (("FEATURE_CATALOG_DELTA", cat_d, "feature_id"),
                            ("COMPUTATIONAL_OBSERVATIONS_DELTA", obs_d, "observation_id"),
                            ("FEATURE_DELTA", fv_d, "feature_value_id"),
                            ("QC_EXCLUSIONS", exc, "exclusion_id"),
                            ("CORE_PROVENANCE", corep, "feature_id"),
                            ("SOURCE_MAP_DELTA", src_d, "source_record_id"),
                            ("COVERAGE", cov, "feature_id")):
        c = Counter(r.get(key, "") for r in rows)
        dup = [k for k, n in c.items() if n > 1]
        if dup:
            err(f"{name} duplicate {key}: {dup[:5]}")

    cat_all = dict(v_cat_by)
    cat_all.update(cat_d_by)
    # observations delta
    if len(obs_d) != 24:
        err(f"COMPUTATIONAL_OBSERVATIONS_DELTA expected 24, got {len(obs_d)}")
    for r in obs_d:
        oid = r["observation_id"]
        if oid in v_obs_by:
            err(f"delta observation id collides with v1.0: {oid}")
        if r.get("microstate_id") not in v_ms:
            err(f"{oid} microstate_id not in parent")
        if r.get("unit") != cat_d_by.get(r.get("property", ""), {}).get("unit"):
            err(f"{oid} unit mismatch with delta catalog")
        if r.get("source_sha256") and (len(r["source_sha256"]) != 64):
            err(f"{oid} source_sha256 invalid")
        if r.get("source_commit") != A24:
            err(f"{oid} source_commit mismatch")
        if _null(r.get("value")) or r.get("qc_grade") != "QC-A":
            err(f"{oid} must be QC-A with a value")
        if r.get("value_origin") not in ("computed", "derived"):
            err(f"{oid} invalid value_origin")
    # feature delta
    if len(fv_d) != 24:
        err(f"FEATURE_DELTA expected 24, got {len(fv_d)}")
    for r in fv_d:
        fvid = r["feature_value_id"]
        if fvid in v_fv_by:
            err(f"delta feature_value_id collides with v1.0: {fvid}")
        fid = r["feature_id"]
        if fid not in cat_d_by:
            err(f"{fvid} feature not in delta catalog")
        if r.get("molecule_id") not in v_mol or r.get("microstate_id") not in v_ms:
            err(f"{fvid} molecule/microstate not in parent")
        elif v_entity.get(r.get("molecule_id")) != "neutral_single":
            err(f"{fvid} maps to non-neutral entity (cross-environment mis-merge)")
        elif v_ms_status.get(r.get("microstate_id")) != "resolved":
            err(f"{fvid} maps to a non-resolved microstate (multi-state/conflict leak)")
        if fid in ("p24.alpha_iso_gas_au", "p24.alpha_iso_water_au"):
            try:
                if float(r.get("value")) <= 0:
                    err(f"{fvid} non-positive polarizability (fake zero)")
            except (TypeError, ValueError):
                err(f"{fvid} non-numeric polarizability")
        if fid in ("p24.anisotropy_ratio_gas", "p24.anisotropy_ratio_water"):
            try:
                if float(r.get("value")) < 0:
                    err(f"{fvid} negative anisotropy ratio")
            except (TypeError, ValueError):
                err(f"{fvid} non-numeric anisotropy ratio")
        if r.get("action") != "KEEP" or r.get("eligible") != "true" or r.get("qc_grade") != "QC-A":
            err(f"{fvid} must be KEEP/eligible=true/QC-A")
        if _null(r.get("value")):
            err(f"{fvid} KEEP with null value")
        if r.get("supersedes_id"):
            err(f"{fvid} new value must not supersede an old ID")
        if r.get("source_commit") != A24:
            err(f"{fvid} source_commit mismatch")
        if r.get("unit") != cat_d_by.get(fid, {}).get("unit"):
            err(f"{fvid} unit mismatch")
        try:
            oids = json.loads(r.get("source_observation_ids") or "[]")
        except Exception:
            oids = []
        if not oids:
            err(f"{fvid} missing source_observation_ids")
        for oid in oids:
            if oid not in obs_d_by:
                err(f"{fvid} orphan observation {oid}")
            else:
                o = obs_d_by[oid]
                if o.get("unit") != r.get("unit"):
                    err(f"{fvid} unit differs from observation")
                if str(o.get("value")) != str(r.get("value")):
                    err(f"{fvid} value differs from observation")

    # CORE provenance
    if len(corep) != 17:
        err(f"CORE_PROVENANCE expected 17, got {len(corep)}")
    for r in corep:
        fid = r.get("feature_id", "")
        if fid not in v_cat_by or not fid.startswith("core."):
            err(f"CORE_PROVENANCE feature not a v1.0 core feature: {fid}")
        for col in ("method", "geometry", "state", "unit", "source", "dependency", "experimental_environment_input", "allowed_scope"):
            if _null(r.get(col)):
                err(f"CORE_PROVENANCE {fid} missing {col}")

    # selection
    if len(sel) != 11597:
        err(f"CONTEXT_SELECTION expected 11597 rows, got {len(sel)}")
    seen = set()
    groups = defaultdict(list)
    for r in sel:
        fvid = r.get("feature_value_id", "")
        if fvid in seen:
            err(f"CONTEXT_SELECTION duplicate feature_value_id {fvid}")
        seen.add(fvid)
        if fvid not in v_fv_by and fvid not in fv_d_by:
            err(f"CONTEXT_SELECTION unknown feature_value_id {fvid}")
        if r.get("feature_id") not in cat_all:
            err(f"CONTEXT_SELECTION unknown feature {r.get('feature_id')}")
        if r.get("molecule_id") not in v_mol or r.get("microstate_id") not in v_ms:
            err(f"CONTEXT_SELECTION bad molecule/microstate for {fvid}")
        if r.get("action") not in ("KEEP", "EXCLUDE", "REVIEW"):
            err(f"CONTEXT_SELECTION bad action {r.get('action')}")
        if r.get("rule_version") != "v1.1-selection-1.0":
            err("CONTEXT_SELECTION rule_version mismatch")
        groups[(r.get("molecule_id"), r.get("microstate_id"), r.get("feature_id"))].append(r)
        if r.get("action") == "KEEP":
            src = v_fv_by.get(fvid) or fv_d_by.get(fvid)
            if not src or src.get("qc_grade") != "QC-A" or _null(src.get("value")) or src.get("eligible") != "true":
                err(f"KEEP row {fvid} is not a unique legal QC-A value")
    multi = {k: v for k, v in groups.items() if sum(1 for x in v if x["action"] == "KEEP") > 1}
    if multi:
        err(f"multiple KEEP contexts for {len(multi)} task keys")
    acts = Counter(r["action"] for r in sel)
    info["selection_actions"] = dict(acts)
    # new rows must be KEEP
    new_sel = [r for r in sel if r["feature_value_id"] in fv_d_by]
    if len(new_sel) != 24 or any(r["action"] != "KEEP" for r in new_sel):
        err("new p24 selection rows must be 24 and all KEEP")
    # exclusions must equal non-KEEP selection
    nonkeep = {r["feature_value_id"] for r in sel if r["action"] != "KEEP"}
    exc_ids = {r["feature_value_id"] for r in exc}
    if nonkeep != exc_ids:
        err("QC_EXCLUSIONS does not match non-KEEP selection rows")
    if any(r["action"] == "KEEP" for r in exc):
        err("QC_EXCLUSIONS contains KEEP")

    # coverage
    if len(cov) != 74:
        err(f"COVERAGE expected 74 features, got {len(cov)}")
    cov_by = {r["feature_id"]: r for r in cov}
    for fid in cat_all:
        if fid not in cov_by:
            err(f"COVERAGE missing {fid}")

    # target / leakage
    for name in ("CONTEXT_SELECTION.csv", "FEATURE_DELTA.csv", "COVERAGE.csv"):
        p = inc_dir / name
        if p.exists():
            with p.open(encoding="utf-8", newline="") as fh:
                h = next(csv.reader(fh))
            if any(c.startswith("target_") for c in h):
                err(f"{name} has target_* column")

    info["issues"] = issues
    return (len(issues) == 0), issues, info


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("increment_dir")
    ap.add_argument("--parent", default=str(PARENT_DEFAULT))
    args = ap.parse_args()
    ok, issues, info = validate_increment(Path(args.increment_dir), Path(args.parent))
    print(f"VALIDATE INCREMENT {'OK' if ok else 'FAILED'} issues={len(issues)} actions={info.get('selection_actions')}")
    for x in issues[:50]:
        print("  ERROR:", x)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
