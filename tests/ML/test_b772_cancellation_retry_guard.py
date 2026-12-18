"""Retry guards count all account tasks before any submission."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
PATH = ROOT / "outputs/b772_multiconformer_orca/historical_cancellation_recovery_20261212/retry_guard.py"
spec = importlib.util.spec_from_file_location("retry_guard", PATH)
guard = importlib.util.module_from_spec(spec)
spec.loader.exec_module(guard)


def queue(count):
    return "".join(f"{i + 100}|other|RUNNING\n" for i in range(count))


def test_new_array_must_fit_full_account_capacity():
    with pytest.raises(ValueError, match="capacity"):
        guard.capacity(queue(19), 6, set())


@pytest.mark.parametrize("existing,new", [(3, 6), (9, 5), (15, 5), (14, 6)])
def test_allowed_capacity(existing, new):
    assert guard.capacity(queue(existing), new, set()) == existing


@pytest.mark.parametrize("text", ["1_[1-3]|other|RUNNING", "1|other|RUNNING\n1|other|RUNNING",
                                  "1|other", "1|other|UNRECOGNIZED", "1|b77_unknown|RUNNING"])
def test_bad_account_queue_refused(text):
    with pytest.raises(ValueError):
        guard.capacity(text, 6, {"5062035"})


@pytest.fixture
def scenario(tmp_path):
    plan = json.loads((PATH.parent / "retry_plan.json").read_bytes())
    for name, case in plan["attempts"].items():
        case["inputs"] = name + "_inputs"
        case["receipt"] = name + "_submission.json"
        inputs = tmp_path / case["inputs"]
        inputs.mkdir()
        original = json.loads((PATH.parent / f"retry{name}_inputs/manifest.json").read_bytes())
        original["source_hashes"] = {}
        for job in original["jobs"]:
            run = inputs / job["run"]
            run.mkdir()
            for file in ("geom.xyz", "job.inp"):
                (run / file).write_bytes((PATH.parent / f"retry{name}_inputs" / job["run"] / file).read_bytes())
        raw = json.dumps(original).encode()
        (inputs / "manifest.json").write_bytes(raw)
        (inputs / "joblist").write_bytes(("\n".join(j["run"] for j in original["jobs"]) + "\n").encode())
        case["manifest_sha256"] = guard.sha(raw)
    raw = json.dumps(plan).encode()
    (tmp_path / "retry_plan.json").write_bytes(raw)
    calls = []

    def bridge(*args):
        calls.append(args)
        if args[0] != "run":
            raise AssertionError("No submit/upload allowed in preflight")
        if args[1].startswith("ls "):
            return ""
        if args[1].startswith("squeue "):
            return queue(3)
        case = plan["attempts"]["batch1" if "5062035" in args[1] else "chunk2"]
        return f"{case['parent_job_id']}_[1-{case['parent_array_count']}%2]|CANCELLED by 59540|0:0\n"

    return tmp_path, plan, guard.sha(raw), bridge, calls


def check_scenario(scenario, **kwargs):
    root, _, digest, bridge, _ = scenario
    return guard.check("batch1", kwargs.pop("bridge", bridge), root=root, here=root, plan_sha=digest, **kwargs)


def test_cancelled_zero_exit_is_only_retry_eligible_not_success(scenario):
    assert check_scenario(scenario)["status"] == "PREFLIGHT_ONLY_NOT_SUBMITTED"
    assert all(call[0] == "run" for call in scenario[-1])


def test_manifest_drift_refuses_before_bridge(scenario):
    root, plan, _, _, calls = scenario
    (root / plan["attempts"]["batch1"]["inputs"] / "manifest.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="hash mismatch"):
        check_scenario(scenario)
    assert calls == []


def test_no_longer_cancelled_refuses(scenario):
    original = scenario[3]

    def bridge(*args):
        return original(*args).replace("CANCELLED by 59540", "RUNNING")

    with pytest.raises(ValueError, match="no longer CANCELLED"):
        check_scenario(scenario, bridge=bridge)


@pytest.mark.parametrize("file", ["batch1.submit.lock", "chunk2.submit.lock", "batch1_submission.json",
                                  "chunk2_submission.json", "retryunexpected_submission.json"])
def test_existing_attempt_evidence_requires_reconciliation(scenario, file):
    (scenario[0] / file).write_text("{}")
    with pytest.raises(ValueError):
        check_scenario(scenario)


def test_existing_remote_refuses(scenario):
    original = scenario[3]

    def bridge(*args):
        if args[1].startswith("ls "):
            return scenario[1]["attempts"]["batch1"]["remote_directory"].rsplit("/", 1)[1] + "\n"
        return original(*args)

    with pytest.raises(ValueError, match="remote directory exists"):
        check_scenario(scenario, bridge=bridge)


def test_input_drift_refuses_before_bridge(scenario):
    root, plan, _, _, calls = scenario
    inputs = root / plan["attempts"]["batch1"]["inputs"]
    next(inputs.glob("*/job.inp")).write_bytes(b"changed")
    with pytest.raises(ValueError, match="input drift"):
        check_scenario(scenario)
    assert calls == []


def test_other_retry_only_allowed_with_exact_receipt_acknowledgment(scenario):
    root, plan, _, _, _ = scenario
    case = plan["attempts"]["chunk2"]
    receipt = {"manifest_sha256": case["manifest_sha256"], "count": 5,
               "remote_directory": case["remote_directory"], "job_id": "88888",
               "array_index": {str(i): row["unique_run"] for i, row in enumerate(case["mapping"], 1)}}
    raw = json.dumps(receipt).encode()
    (root / case["receipt"]).write_bytes(raw)
    (root / "chunk2.submit.lock").write_bytes(b"previous owned attempt")
    assert check_scenario(scenario, acknowledged_other_receipt=guard.sha(raw))["new_tasks"] == 6
    with pytest.raises(ValueError, match="hash mismatch"):
        check_scenario(scenario, acknowledged_other_receipt="0" * 64)


def test_final_fresh_capacity_failure_keeps_lock_and_never_submits(scenario, monkeypatch):
    root, _, digest, original, calls = scenario
    queue_checks = 0

    def bridge(*args):
        nonlocal queue_checks
        if args[0] == "run" and args[1].startswith("squeue "):
            queue_checks += 1
            return queue(3 if queue_checks == 1 else 19)
        return original(*args)

    monkeypatch.setattr(guard, "ROOT", root)
    monkeypatch.setattr(guard, "HERE", root)
    monkeypatch.setattr(guard, "PLAN_SHA", digest)
    monkeypatch.setattr(guard, "HELPERS", {})
    real_check = guard.check
    monkeypatch.setattr(guard, "check", lambda *a, **kw: real_check(*a, root=root, here=root, plan_sha=digest, **kw))
    monkeypatch.setattr(guard.submitter, "invoke", bridge)
    monkeypatch.setattr(guard.submitter, "main", lambda: guard.submitter.invoke("submit", "script.sbatch"))
    monkeypatch.setattr(guard.sys, "argv", ["guard", "batch1", "--execute"])
    with pytest.raises(ValueError, match="capacity"):
        guard.main()
    assert (root / "batch1.submit.lock").exists()
    assert not (root / "batch1_submission.json").exists()
    assert all(call[0] == "run" for call in calls)
