"""Final fixed seven starts must bind their own scope and current predecessor."""
import hashlib
import json
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
WRAPPER = ROOT / "outputs/b772_multiconformer_orca/historical_expansion_20261213_final7/guarded_submit.py"


def guard(tmp_path, monkeypatch, queue):
    calls = []

    def invoke(*args):
        calls.append(args)
        if args[0] == "run":
            return queue if args[1].startswith("squeue") else "2026-12-12T01:00:00+08:00\n"
        return "fake scheduler receipt"

    helper = tmp_path / "helper.py"
    helper.write_bytes(b"pinned helper fixture")
    monkeypatch.setitem(sys.modules, "submit_live_followup_bridge",
                        SimpleNamespace(invoke=invoke, main=lambda: None, __file__=str(helper)))
    monkeypatch.chdir(tmp_path)
    mod = runpy.run_path(str(WRAPPER))
    inputs = tmp_path / "inputs"
    inputs.mkdir(parents=True)
    digest = lambda raw: hashlib.sha256(raw).hexdigest()
    jobs = []
    for i in range(7):
        run = inputs / f"run_{i}"
        run.mkdir()
        (run / "geom.xyz").write_bytes(b"geometry")
        (run / "job.inp").write_bytes(b"protocol")
        jobs.append({"run": run.name, "geometry_sha256": digest(b"geometry"), "input_sha256": digest(b"protocol"),
                     "original_chemistry_reference": {"local_copy": run.name + "/geom.xyz", "geometry_sha256": digest(b"geometry")}})
    source = tmp_path / "source.py"
    source.write_bytes(b"source")
    raw = json.dumps({"jobs": jobs, "source_hashes": {str(source): digest(b"source")}}).encode()
    (inputs / "manifest.json").write_bytes(raw)
    (inputs / "joblist").write_bytes(("\n".join(j["run"] for j in jobs) + "\n").encode())
    (inputs / "run.sbatch").write_bytes(b"reviewed script")
    lock = tmp_path / "final7.submit.lock"
    lock.write_bytes(b"owned attempt")
    pins = []
    base = tmp_path / "outputs/b772_multiconformer_orca/historical_cancellation_recovery_20261212"
    base.mkdir(parents=True)
    for name, job_id, count, _ in mod["RETRIES"]:
        retry = base / (name + "_inputs")
        retry.mkdir()
        manifest_raw = json.dumps({"jobs": [{"run": f"retry_{i}"} for i in range(count)]}).encode()
        (retry / "manifest.json").write_bytes(manifest_raw)
        receipt_raw = json.dumps({"job_id": job_id, "count": count, "manifest_sha256": digest(manifest_raw),
                                  "array_index": {str(i + 1): f"retry_{i}" for i in range(count)}}).encode()
        (base / (name + "_submission.json")).write_bytes(receipt_raw)
        pins.append((name, job_id, count, digest(receipt_raw)))
    previous = tmp_path / "outputs/b772_multiconformer_orca/historical_expansion_20261212_chunk4"
    prior_inputs = previous.with_name(previous.name + "_inputs")
    prior_inputs.mkdir()
    manifest_raw = json.dumps({"jobs": [{"run": f"previous_{i}"} for i in range(3)]}).encode()
    (prior_inputs / "manifest.json").write_bytes(manifest_raw)
    receipt_raw = json.dumps({"job_id": "5086920", "count": 3, "manifest_sha256": digest(manifest_raw),
                              "array_index": {str(i + 1): f"previous_{i}" for i in range(3)}}).encode()
    previous.with_name(previous.name + "_submission.json").write_bytes(receipt_raw)
    namespace = mod["guarded"].__globals__
    namespace.update(ROOT=tmp_path, HERE=tmp_path, INPUTS=inputs, RECEIPT=tmp_path / "submission.json",
                     LOCK=lock, SESSION_LOCK_SHA=digest(lock.read_bytes()), RETRIES=tuple(pins),
                     PRIOR_CHUNK_RECEIPT_SHA=digest(receipt_raw),
                     EXPECTED=digest(raw), SCRIPT_SHA=digest(b"reviewed script"), HELPER_SHA=digest(helper.read_bytes()))
    return mod["guarded"], calls


def submit_args(invoke):
    ns = invoke.__globals__
    return ("submit", str((ns["INPUTS"] / "run.sbatch").resolve()), "--cores", "4", "--time", "24:00:00",
            "--workdir", ns["REMOTE"])


def test_exact_capacity_thirteen_plus_seven_delegates_once(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "".join(f"100_{i}|other|PENDING\n" for i in range(13)))
    assert invoke(*submit_args(invoke)) == "fake scheduler receipt"
    assert [c for c in calls if c[0] == "submit"] == [submit_args(invoke)]
    evidence = json.loads((tmp_path / "final_capacity_guard.json").read_bytes())
    assert evidence["existing_tasks"] == 13 and evidence["new_tasks"] == 7 and evidence["capacity_ok"]
    assert any("squeue -r" in call[1] for call in calls)


@pytest.mark.parametrize("queue", [
    "".join(f"100_{i}|other|PENDING\n" for i in range(14)),
    "100_[1-15%2]|other|PENDING\n", "100_1|other|PENDING\n100_1|other|PENDING\n", "warning: unavailable\n",
])
def test_unknown_compressed_duplicate_or_overcapacity_queue_rejects(tmp_path, monkeypatch, queue):
    invoke, calls = guard(tmp_path, monkeypatch, queue)
    with pytest.raises(RuntimeError):
        invoke(*submit_args(invoke))
    assert not [c for c in calls if c[0] == "submit"]


def test_changed_manifest_rejects_before_queue_or_submit(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    path = tmp_path / invoke.__globals__["INPUTS"] / "manifest.json"
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(RuntimeError, match="manifest drift"):
        invoke(*submit_args(invoke))
    assert calls == []


def test_arbitrary_unreviewed_script_and_remote_refused(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    with pytest.raises(RuntimeError):
        invoke("submit", "UNREVIEWED_OTHER_SCRIPT.sbatch", "--cores", "4", "--time", "24:00:00",
               "--workdir", "/project/pengqihang/other")
    assert not [c for c in calls if c[0] == "submit"]


@pytest.mark.parametrize("position,value", [(1, "UNREVIEWED_OTHER_SCRIPT.sbatch"), (3, "8"),
                                          (5, "48:00:00"), (7, "/project/pengqihang/other")])
@pytest.mark.parametrize("dry", [False, True])
def test_every_submit_argument_bound_even_during_dry_run(tmp_path, monkeypatch, position, value, dry):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    args = list(submit_args(invoke))
    args[position] = value
    if dry:
        args.append("--dry-run")
    with pytest.raises(RuntimeError, match="Submit arguments differ"):
        invoke(*args)
    assert calls == []


@pytest.mark.parametrize("target", ["source.py", "helper.py", "inputs/run_2/job.inp",
                                   "inputs/run_2/geom.xyz", "inputs/run.sbatch", "inputs/joblist",
                                   "outputs/b772_multiconformer_orca/historical_expansion_20261212_chunk4_submission.json",
                                   "outputs/b772_multiconformer_orca/historical_cancellation_recovery_20261212/retrychunk2_submission.json"])
def test_source_input_script_code_or_retry_receipt_drift_rejects_before_bridge(tmp_path, monkeypatch, target):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    path = tmp_path / target
    path.write_bytes(path.read_bytes() + b"tamper")
    with pytest.raises(RuntimeError):
        invoke(*submit_args(invoke))
    assert calls == []


@pytest.mark.parametrize("queue", ["888_1|b77_unknown|PENDING\n", "5086321_1|b77_hist_final7_1213|PENDING\n"])
def test_unknown_or_duplicate_project_job_rejects(tmp_path, monkeypatch, queue):
    invoke, calls = guard(tmp_path, monkeypatch, queue)
    with pytest.raises(RuntimeError, match="unknown project job"):
        invoke(*submit_args(invoke))
    assert not [c for c in calls if c[0] == "submit"]


def test_reconciled_known_jobs_count_toward_full_capacity(tmp_path, monkeypatch):
    queue = "5068390_5|b77_histc2_1211|RUNNING\n"
    queue += "".join(f"5086321_{i}|b77_retry|PENDING\n" for i in range(1, 5))
    queue += "".join(f"5086354_{i}|b77_retry|PENDING\n" for i in range(1, 4))
    queue += "".join(f"5086634_{i}|b77_chunk3|PENDING\n" for i in range(1, 3))
    queue += "".join(f"5086920_{i}|b77_chunk4|PENDING\n" for i in range(1, 4))
    invoke, _ = guard(tmp_path, monkeypatch, queue)
    invoke(*submit_args(invoke))
    evidence = json.loads((tmp_path / "final_capacity_guard.json").read_bytes())
    assert evidence["existing_tasks"] == 13 and evidence["new_tasks"] == 7 and evidence["capacity_ok"]


def test_timeout_preserves_lock_and_blocks_blind_retry(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    ns = invoke.__globals__
    initial = ns["original"]

    def timeout(*args):
        if args[0] == "submit":
            raise TimeoutError("Scheduler receipt unknown")
        return initial(*args)

    ns["original"] = timeout
    with pytest.raises(TimeoutError):
        invoke(*submit_args(invoke))
    assert ns["LOCK"].exists()
    assert (tmp_path / "final_capacity_guard.json").exists()
    with pytest.raises(RuntimeError, match="Existing attempt lock"):
        ns["preflight"]()
    assert not ns["RECEIPT"].exists()
    assert not [c for c in calls if c[0] == "submit"]


def test_cli_refuses_arbitrary_helper_arguments_before_any_bridge(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    monkeypatch.setattr(sys, "argv", ["guard", "--execute", "--inputs", "other"])
    with pytest.raises(SystemExit):
        invoke.__globals__["main"]()
    assert calls == []


def test_capacity_is_checked_again_immediately_before_final_submit(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    ns = invoke.__globals__
    ns["LOCK"].unlink()
    ns["SESSION_LOCK_SHA"] = None
    initial = ns["original"]
    queues = 0

    def changing_queue(*args):
        nonlocal queues
        if args[0] == "run" and args[1].startswith("squeue"):
            queues += 1
            return "".join(f"100_{i}|other|PENDING\n" for i in range(13 if queues == 1 else 14))
        return initial(*args)

    ns["original"] = changing_queue
    ns["submitter"].main = lambda: ns["submitter"].invoke(*submit_args(invoke))
    monkeypatch.setattr(sys, "argv", ["guard", "--execute"])
    with pytest.raises(RuntimeError, match="Capacity exceeded"):
        ns["main"]()
    assert queues == 2 and ns["LOCK"].exists()
    assert not [c for c in calls if c[0] == "submit"]


def test_existing_receipt_refuses_before_any_bridge(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    invoke.__globals__["RECEIPT"].write_bytes(b"submitted")
    with pytest.raises(RuntimeError, match="receipt exists"):
        invoke(*submit_args(invoke))
    assert calls == []


def test_remote_attempt_directory_prevents_blind_repeat(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    ns = invoke.__globals__
    ns["LOCK"].unlink()
    initial = ns["original"]
    ns["original"] = lambda *args: ns["REMOTE"].rsplit("/", 1)[1] + "\n" if args[0] == "run" and args[1].startswith("ls -1") else initial(*args)
    with pytest.raises(RuntimeError, match="Remote attempt directory exists"):
        ns["preflight"]()
    assert not [c for c in calls if c[0] == "submit"]


def test_original_reference_drift_is_checked_separately(tmp_path, monkeypatch):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    ns = invoke.__globals__
    path = ns["INPUTS"] / "manifest.json"
    manifest = json.loads(path.read_bytes())
    ref = ns["INPUTS"] / "separate_reference.xyz"
    ref.write_bytes(b"reference")
    manifest["jobs"][0]["original_chemistry_reference"] = {"local_copy":ref.name, "geometry_sha256":hashlib.sha256(ref.read_bytes()).hexdigest()}
    raw = json.dumps(manifest).encode()
    path.write_bytes(raw)
    ns["EXPECTED"] = hashlib.sha256(raw).hexdigest()
    ref.write_bytes(b"tamper")
    with pytest.raises(RuntimeError, match="Reviewed source drift"):
        invoke(*submit_args(invoke))
    assert calls == []


@pytest.mark.parametrize("count", [3, 6, 8])
def test_fixed_seven_scope_rejects_other_counts(tmp_path, monkeypatch, count):
    invoke, calls = guard(tmp_path, monkeypatch, "")
    ns=invoke.__globals__
    path=ns["INPUTS"] / "manifest.json"
    manifest=json.loads(path.read_bytes())
    manifest["jobs"] = manifest["jobs"][:count] if count < 7 else manifest["jobs"] + [dict(manifest["jobs"][0],run="extra")]
    raw=json.dumps(manifest).encode(); path.write_bytes(raw)
    ns["EXPECTED"]=hashlib.sha256(raw).hexdigest()
    with pytest.raises(RuntimeError, match="Fixed seven-run scope differs"):
        invoke(*submit_args(invoke))
    assert calls == []
