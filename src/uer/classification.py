"""Unified research asset classification (UER v1.0 section 4 & 6).

A research asset is identified by scientific domain + asset type + entity id +
version + lineage, never by WP number.  This module is the single
implementation used by the classification tests and by the registry.
"""
from __future__ import annotations

import re
from pathlib import PurePosixPath
from typing import Iterable

ASSET_CATEGORIES = {
    "00_project_management", "01_literature", "02_literature_search",
    "03_ai_logs", "04_research_topics", "05_code", "06_data", "07_runs",
    "08_evidence", "09_papers", "90_migration", "99_local",
}

# Section 4.1 forbidden patterns: WP-numbered output/results/deliverables
# directories, e.g. outputs/WP001, outputs/uer_v1/wp001, results/WP001.
WP_OUTPUT_RE = re.compile(
    r"(?i)(?:^|/)(?:outputs?|results?|deliverables?)/"
    r"(?:[^/]+/)*(?:wp|uer)[-_]?\d+[^/]*"
)
# A WP numbered directory placed directly under a scientific production layer.
PRODUCTION_LAYERS = ("04_research_topics", "06_data", "07_runs", "08_evidence", "09_papers")
WP_DIRECT_RE = re.compile(r"(?i)^(?:(?:wp|uer)[-_]?\d+.*|.*_wp\d+.*)$")

# Historical raw directories that predate the rule are legitimate.
LEGACY_EXCEPTION_CATEGORIES = ("90_migration", "03_ai_logs", "99_local")
# Migrated pre-UER historical layers keep their original WP-labelled subfolders
# (rule 4.1 exception: "保留的历史原始目录").
HISTORICAL_EXCEPTION_PREFIXES = (
    "08_evidence/06_独立审计与历史复验",
    "07_runs/01_量子化学/HB/computations",
    "07_runs/01_量子化学/HB/work",
    "03_ai_logs",
    "99_local",
)

DOMAINS = (
    "molecular_identity", "electronic_structure", "conformational",
    "coordination", "solvation", "intermolecular", "dielectric", "viscosity",
    "density", "refractive_index", "diffusion", "electrochemical",
    "thermodynamic", "mixtures", "quantum", "statistical",
)
CHINESE_DOMAIN_HINTS = {
    "微观计算可靠性": "microphysics", "化学环境": "environment_response",
    "液相": "collective_response", "物理信息": "information_value",
    "可信筛选": "decision_boundaries", "跨专题": "cross",
    "量子化学": "electronic_structure", "构象与系综": "conformational",
    "机器学习训练": "cross", "独立审计与历史复验": "cross",
}

ASSET_TYPES = (
    "dataset", "calculation_output", "derived_feature", "panel", "model",
    "observation", "evidence_report", "figure", "specification", "registry",
    "audit", "manuscript",
)

EVIDENCE_LEVELS = ("QC-A", "QC-B", "QC-C", "QC-D", "NA")

SCIENTIFIC_DOMAINS = DOMAINS + (
    "cross", "na", "microphysics", "environment_response",
    "collective_response", "information_value", "decision_boundaries",
)


def _norm(path: str) -> str:
    return PurePosixPath(str(path).replace("\\", "/")).as_posix()


def is_wp_directory(path: str) -> bool:
    """True if ``path`` is a WP-numbered directory that must not hold new assets."""
    p = _norm(path).strip("/")
    if not p:
        return False
    if WP_OUTPUT_RE.search("/" + p):
        return True
    # directory components only: a file whose *name* starts with UER051_ is a
    # normal evidence artifact, not a WP storage directory
    return any(WP_DIRECT_RE.match(part) for part in p.split("/")[:-1])


def is_legacy_exception(path: str) -> bool:
    """Historical raw directories remain legal (section 4.1 exceptions)."""
    p = _norm(path).strip("/")
    if any(p == c or p.startswith(c + "/") for c in LEGACY_EXCEPTION_CATEGORIES):
        return True
    return any(p.startswith(prefix + "/") or p == prefix
               for prefix in HISTORICAL_EXCEPTION_PREFIXES)


def classify(path: str) -> dict:
    """Classify a workspace-relative path.

    Returns ``{path, category, domain, asset_type, valid, reason}``.
    """
    p = _norm(path).strip("/")
    parts = p.split("/") if p else []
    category = parts[0] if parts else ""
    result = {"path": p, "category": category, "domain": None,
              "asset_type": "evidence_report", "valid": True, "reason": ""}
    if category not in ASSET_CATEGORIES:
        result["valid"] = False
        result["reason"] = "unknown top-level category"
        return result
    if is_wp_directory(p) and not is_legacy_exception(p):
        result["valid"] = False
        result["reason"] = "WP-numbered production directory is forbidden"
        return result
    for part in parts:
        if part in DOMAINS:
            result["domain"] = part
            break
        for zh, dom in CHINESE_DOMAIN_HINTS.items():
            if zh in part:
                result["domain"] = dom
                break
        if result["domain"]:
            break
    name = parts[-1].lower() if parts else ""
    if name.startswith("evidence") or "report" in name or "audit" in name:
        result["asset_type"] = "evidence_report"
    elif "panel" in name:
        result["asset_type"] = "panel"
    elif name.endswith((".parquet", ".csv", ".jsonl", ".npz", ".h5")):
        result["asset_type"] = "dataset"
    elif name.endswith((".md", ".rst", ".txt")):
        result["asset_type"] = "specification"
    elif name.endswith((".png", ".pdf", ".svg", ".jpg")):
        result["asset_type"] = "figure"
    return result


def check_new_production_paths(paths: Iterable[str]) -> list:
    """Return list of invalid paths for a proposed new production batch."""
    return [p for p in (_norm(x) for x in paths) if not classify(p)["valid"]]


def validate_asset_record(record: dict) -> list:
    """Validate the mandatory asset-registry fields (section 5)."""
    required = [
        "asset_id", "asset_type", "scientific_domain", "canonical_path",
        "storage_scope", "content_sha256", "schema_version",
    ]
    errors = []
    for key in required:
        if key not in record or record[key] in (None, ""):
            errors.append(f"missing required field: {key}")
    if record.get("asset_type") and record["asset_type"] not in ASSET_TYPES:
        errors.append(f"unknown asset_type: {record['asset_type']}")
    if record.get("scientific_domain") and record["scientific_domain"] not in SCIENTIFIC_DOMAINS:
        errors.append(f"unknown scientific_domain: {record['scientific_domain']}")
    if record.get("evidence_level") and record["evidence_level"] not in EVIDENCE_LEVELS:
        errors.append(f"unknown evidence_level: {record['evidence_level']}")
    sha = str(record.get("content_sha256", ""))
    if sha and not re.fullmatch(r"[0-9a-f]{64}", sha):
        errors.append("content_sha256 must be 64 lowercase hex chars")
    return errors
