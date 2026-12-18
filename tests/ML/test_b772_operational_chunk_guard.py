"""Capacity must use expanded tasks and fail before any scheduler submission."""
import hashlib
import json
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
WRAPPER = ROOT / "outputs/b772_multiconformer_orca/historical_expansion_20261210_batch2_chunk1/guarded_submit.py"


def guard(tmp_path, monkeypatch, queue):
    calls = []

    def invoke(*args):
        calls.append(args)
        if args[0] == "run":
            return queue if args[1].startswith("squeue") else "2026-12-10T17:00:00+08:00\n"
        return "fake scheduler receipt"

    monkeypatch.setitem(sys.modules, "submit_live_followup_bridge",
                        SimpleNamespace(invoke=invoke, main=lambda: None))
    wrapper = tmp_path / "guarded_submit.py"
    wrapper.write_bytes(WRAPPER.read_bytes())
    monkeypatch.chdir(tmp_path)
    mod = runpy.run_path(str(wrapper))
    inputs = tmp_path / mod["INPUTS"]
    inputs.mkdir(parents=True)
    raw = json.dumps({"jobs": [{"run": f"run_{i}"} for i in range(4)]}).encode()
    (inputs / "manifest.json").write_bytes(raw)
    mod["guarded"].__globals__["EXPECTED"] = hashlib.sha256(raw).hexdigest()
    return mod["guarded"], calls


def test_exact_capacity_16_plus_4_delegates_once(tmp_path, monkeypatch):
    queue = "".join(f"100_{i}|other|PENDING\n" for i in range(16))
    invoke, calls = guard(tmp_path, monkeypatch, queue)
    assert invoke("submit", "reviewed.sbatch") == "fake scheduler receipt"
    assert [c for c in calls if c[0] == "submit"] == [("submit", "reviewed.sbatch")]
    evidence = json.loads((tmp_path / "final_capacity_guard.json").read_bytes())
    assert evidence["existing_tasks"] == 16 and evidence["capacity_ok"]


@pytest.mark.parametrize("queue", [
    "".join(f"100_{i}|other|PENDING\n" for i in range(17)),
    "100_[1-16%2]|other|PENDING\n",
    "100_1|other|PENDING\n100_1|other|PENDING\n",
    "warning: unavailable\n",
])
def test_capacity_or_unknown_queue_rejects_before_submit(tmp_path, monkeypatch, queue):
    invoke, calls = guard(tmp_path, monkeypatch, queue)
    with pytest.raises(RuntimeError):
        invoke("submit", "reviewed.sbatch")
    assert not [c for c in calls if c[0] == "submit"]


def test_changed_manifest_rejects_before_queue_or_submit(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    p = tmp_path / invoke.__globals__["INPUTS"] / "manifest.json"
    p.write_bytes(p.read_bytes() + b"\n")
    with pytest.raises(RuntimeError, match="manifest drift"):
        invoke("submit", "reviewed.sbatch")
    assert calls == []
