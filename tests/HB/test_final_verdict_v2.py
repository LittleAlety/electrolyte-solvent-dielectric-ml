# -*- coding: utf-8 -*-
"""t35 验收测试：FINAL_VERDICT v2 与 v1 共存、T1 取代已落地、pin 可复核、零新增计算。"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
V1_SNAP = (REPO / "evidence/source_snapshots/snapshot_20261124/historical_reconciliation/"
                  "post_drift_reference/files/FINAL_VERDICT.json")
V1_LIVE = REPO / "work/evidence18_strict_closure_20261116_codex/FINAL_VERDICT.json"
V2_DIR = REPO / "outputs/physics_completion_v2/final_verdict_v2"
V2 = V2_DIR / "FINAL_VERDICT_v2.json"
BUILDER = V2_DIR / "build_final_verdict_v2.py"
V1_SHA = "f82896ff8a036d69"   # 前缀：完整 sha 由 v2.supersedes.sha256 持有

pytestmark = pytest.mark.skipif(not V2.is_file(), reason="FINAL_VERDICT_v2 not present")


def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def test_v1_is_not_modified_and_v2_records_the_same_sha():
    payload = _load(V2)
    v1_sha = hashlib.sha256(V1_SNAP.read_bytes()).hexdigest()
    assert payload["supersedes"]["sha256"] == v1_sha
    assert payload["supersedes"]["bytes"] == V1_SNAP.stat().st_size
    assert payload["supersedes"]["does_not_modify"] is True
    if V1_LIVE.is_file():
        assert hashlib.sha256(V1_LIVE.read_bytes()).hexdigest() == v1_sha
    assert V2.is_file() and V1_SNAP.is_file()   # v1 与 v2 共存


def test_t1_superseded_without_losing_the_old_wording():
    payload = _load(V2)
    t1 = payload["verdict"]["selection_conclusions"][0]
    assert t1["verdict"] == "TOP2_STABLE_THIRD_SEAT_NOT_ESTIMABLE_ON_METHOD_AXIS"
    assert t1["superseded_v1"]["verdict"] == "TOP2_STABLE_THIRD_UNRESOLVED"
    assert "2.906" in t1["superseded_v1"]["reason"]
    assert "3.851" in t1["superseded_v1"]["reason"]
    # active 字段不得再含被禁的不可比字面量
    assert "2.906 < 3.851" not in t1["reason"]
    assert payload["t1_correction"]["forbidden_literal_in_active_fields"] is False
    assert t1["correction_id"] == "T1-A13-20261201"


def test_not_claimable_reason_rewritten_and_old_kept():
    payload = _load(V2)
    item = payload["verdict"]["not_claimable"][1]
    assert "top-3 is a stable decision" in item["claim"]
    assert item["superseded_reason"]
    assert "2.906 < 3.851" not in item["reason"]
    assert "INCOMPARABLE_OPERANDS" in item["reason"]


def test_claims_register_and_gates_are_carried():
    payload = _load(V2)
    # claim_matrix 是 26 条 C01..C26 主张；T1 走 t1_correction（a02 的 T1 取代件）
    assert len(payload["corrections_register"]) == 26
    ids = {row["claim_id"] for row in payload["corrections_register"]}
    for cid in ("C09", "C12", "C16", "C19", "C25", "C26"):
        assert cid in ids
    assert payload["t1_correction"]["old"]["verdict"] == "TOP2_STABLE_THIRD_UNRESOLVED"
    assert payload["t1_correction"]["new"]["verdict"] == (
        "TOP2_STABLE_THIRD_SEAT_NOT_ESTIMABLE_ON_METHOD_AXIS")
    assert payload["gate_status"] == {
        "CHEMICAL_IDENTITY_AUDIT": "PASS",
        "EVIDENCE_RECORD_AUDIT": "HOLD",
        "Gate 1": "NOT CLOSABLE",
        "C26": "CLOSED",
    }


def test_zero_new_compute_is_recorded():
    payload = _load(V2)
    assert payload["new_compute"]["orca_jobs_submitted"] == 0
    assert payload["new_compute"]["core_hours_consumed"] == 0.0
    assert payload["new_compute"]["new_scientific_data"] is False


def test_sha256sums_pins_verify_and_builder_check_is_clean():
    pins = {}
    for line in (V2_DIR / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if line.strip():
            digest, rel = line.strip().split("  ", 1)
            pins[rel] = digest
    assert pins, "SHA256SUMS.txt is empty"
    bad = [rel for rel, digest in pins.items()
           if hashlib.sha256((V2_DIR / rel).read_bytes()).hexdigest() != digest]
    assert not bad, "SHA mismatch: %s" % bad

    result = subprocess.run([sys.executable, "-X", "utf8", str(BUILDER), "--check"],
                            capture_output=True, encoding="utf-8", errors="replace",
                            cwd=str(REPO))
    assert result.returncode == 0, (result.stdout or "") + (result.stderr or "")
    assert "CHECK OK" in result.stdout
