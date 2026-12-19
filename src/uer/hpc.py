"""UER049: HPC job and cost management (submission dedupe + restart lineage).

A tiny, deterministic ledger helper used to avoid re-submitting an identical
calculation and to record restart parents.  It never submits jobs itself: it
is the bookkeeping layer around an external scheduler.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

REQUIRED_FIELDS = (
    "calculation_id", "input_sha256", "software_version", "method_id",
    "geometry_id", "job_id", "requested_resources", "actual_core_hours",
    "exit_status", "scientific_qc_status", "output_sha256", "restart_parent",
)


def input_sha256(input_text: str) -> str:
    return hashlib.sha256(input_text.encode("utf-8")).hexdigest()


@dataclass
class HpcJob:
    calculation_id: str
    input_sha256: str
    software_version: str = ""
    method_id: str = ""
    geometry_id: str = ""
    job_id: str = ""
    requested_resources: dict = field(default_factory=dict)
    actual_core_hours: float = 0.0
    exit_status: str = ""
    scientific_qc_status: str = ""
    output_sha256: str = ""
    restart_parent: str = ""

    def as_row(self) -> dict:
        return {k: getattr(self, k) for k in REQUIRED_FIELDS}


class HpcLedger:
    """In-memory ledger with duplicate-submission protection."""

    def __init__(self, rows: Iterable[dict] | None = None):
        self.jobs: list[dict] = [dict(r) for r in (rows or [])]

    def find_by_input(self, sha: str) -> list[dict]:
        return [j for j in self.jobs if j.get("input_sha256") == sha]

    def already_submitted(self, sha: str) -> bool:
        """True if an identical input has already been submitted (any status)."""
        return bool(self.find_by_input(sha))

    def can_submit(self, sha: str, *, allow_restart: bool = False,
                   restart_parent: str = "") -> bool:
        existing = self.find_by_input(sha)
        if not existing:
            return True
        if allow_restart and restart_parent:
            return True
        return False

    def record(self, job: HpcJob | dict) -> None:
        if isinstance(job, HpcJob):
            row = job.as_row()
        else:
            row = dict(job)
        missing = [k for k in REQUIRED_FIELDS if k not in row]
        if missing:
            raise ValueError(f"missing ledger fields: {missing}")
        self.jobs.append(row)

    def resume_chain(self, job_id: str) -> list[dict]:
        """Return the restart chain ending at ``job_id`` (oldest first)."""
        by_id = {j.get("job_id"): j for j in self.jobs}
        chain = []
        cur = by_id.get(job_id)
        seen = set()
        while cur is not None and cur.get("job_id") not in seen:
            seen.add(cur.get("job_id"))
            chain.append(cur)
            parent = cur.get("restart_parent") or ""
            cur = by_id.get(parent) if parent else None
        return list(reversed(chain))

    def save(self, path: Path) -> None:
        Path(path).write_text(json.dumps(self.jobs, indent=2, ensure_ascii=False) + "\n",
                              encoding="utf-8")
