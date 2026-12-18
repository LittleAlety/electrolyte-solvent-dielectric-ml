"""Shared helpers for CROSS-REPO 1.0 (A side).

All CSVs are UTF-8 with LF line endings; empty fields are the null
representation; booleans are lowercase true/false; IDs are strings.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DOCS = REPO / "docs/cross_repo_v1"
OUT = REPO / "outputs/cross_repo_v1"
SCHEMA_PATH = DOCS / "schema/export_schema.json"
CONTRACT_PATH = DOCS / "CROSS_REPO_CONTRACT_v1.md"
def _env_path(name: str, default: Path) -> Path:
    import os
    override = os.environ.get(name)
    return Path(override).expanduser().resolve() if override else default


def _workspace_root() -> Path:
    try:
        from uer.paths import workspace
        return workspace()
    except Exception:
        return REPO.parents[1]


def _legacy_root(project: str) -> Path:
    try:
        from uer.paths import legacy_project_root
        return legacy_project_root(project)
    except Exception:
        return _workspace_root() / "05_code" / "worktrees" / project


def _default_a_root() -> Path:
    """A-side source root: the cross-repo-1.1a worktree when present (the
    frozen export was built from it), else the HB legacy worktree."""
    legacy = _legacy_root("HB")
    sibling = legacy.parent / (legacy.name + "-cross-repo-1.1a")
    return sibling if sibling.exists() else legacy


REPO_A = _env_path("UER_A_REPO", _default_a_root())
REPO_B = _env_path("UER_LEGACY_ROOT_ML", _legacy_root("ML"))

# A processed source tables (relative to REPO) and B source tables (relative to REPO_B).
SRC_UNION = "outputs/physics_completion/open_research_2_1/wp1_20261217/cross_repo_identity_union.csv"
SRC_CORE = "outputs/physics_completion/open_research_2_1/wp1_20261217/core239_microphysics.csv"
SRC_W21 = "outputs/physics_completion/open_research_2_1/wp1_20261217/w21_246_microphysics.csv"
SRC_CONFLICTS = "outputs/physics_completion/open_research_2_1/wp1_20261217/identity_conflicts.csv"
SRC_PROV = "outputs/physics_completion/open_research_2_1/wp1_20261217/descriptor_provenance.csv"
SRC_DOMAIN = "outputs/physics_completion/open_research_2_1/wp1_20261217/descriptor_applicability_domain.csv"
SRC_A23 = "outputs/physics_completion/open_research_2_0/wp6_20261217/microphysics_handoff_A23.csv"
SRC_HANDOFF246 = "outputs/physics_completion/open_research_2_0/wp6_20261217/microphysics_handoff_246.csv"
SRC_STRICT_LABELS = "outputs/physics_completion/ensembles/production_ensemble_labels.csv"
SRC_STRICT_STRUCT = "outputs/physics_completion/ensembles/production_ensemble_structures.csv"
B_W23 = "data/processed/w23_orbital_medium_layer.csv"
B_W24 = "data/processed/w24_condition_redox_layer.csv"
B_LI = "data/processed/w21_li_coordination_layer.csv"
B_LEGAL = "data/processed/redox_state_legality_registry.csv"
B_W21META = "data/processed/w21_chemical_space_metadata.csv"


def read_csv(path: Path) -> list[dict]:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def read_rows(path: Path):
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        return header, list(r)


def _cell(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        if math.isnan(v) or math.isinf(v):
            return ""
        return repr(v)
    return str(v)


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: _cell(r.get(k)) for k in fields})


def write_text(path: Path, text: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def fnum(v):
    if v is None:
        return None
    s = str(v).strip()
    if s == "":
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def is_true(v) -> bool:
    return str(v).strip().lower() == "true"


def is_false(v) -> bool:
    return str(v).strip().lower() == "false"


def load_schema() -> dict:
    return json.loads(Path(SCHEMA_PATH).read_text(encoding="utf-8"))


def contract_sha() -> str:
    return sha256_file(CONTRACT_PATH)


def src_path(key: str) -> Path:
    """Resolve a source path prefixed with A/ or B/."""
    if key.startswith("A/"):
        rel = key[2:]
        candidate = REPO / rel
        return candidate if candidate.exists() else REPO_A / rel
    if key.startswith("B/"):
        return REPO_B / key[2:]
    return REPO / key


def src_sha(key: str) -> str:
    p = src_path(key)
    return sha256_file(p) if p.exists() else ""


def sorted_json_list(items) -> str:
    return json.dumps(sorted(set(items)), ensure_ascii=False, separators=(",", ":"))
