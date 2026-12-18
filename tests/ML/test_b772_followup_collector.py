"""Followup collection verifies bytes and scheduler gates without scientific admission."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def module():
    spec = importlib.util.spec_from_file_location("followup_collector", ROOT / "scripts/b772_multiconformer_orca/collect_live_followup.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fixture(tmp_path):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    remote = "/project/pengqihang/b742/test_followup"
    files, jobs = {}, []
    for i in range(1, 13):
        run = f"salt_{i}"
        folder = inputs / run
        folder.mkdir()
        payloads = {"geom.xyz": b"3\ngeometry\nO 0 0 0\nH 0 0 1\nH 0 1 0\n", "job.inp": b"! r2SCAN-3c NumFreq\n"}
        for name, payload in payloads.items():
            (folder / name).write_bytes(payload)
            files[f"{remote}/{run}/{name}"] = payload
        jobs.append({"run": run, "inchikey": f"KEY{i}", "geometry_sha256": hashlib.sha256(payloads["geom.xyz"]).hexdigest(),
                     "input_sha256": hashlib.sha256(payloads["job.inp"]).hexdigest()})
        if i <= 6:
            log = "VIBRATIONAL FREQUENCIES\n" + "".join(f" {j}: {0 if j < 6 else 100} cm**-1\n" for j in range(9)) + "NORMAL MODES\nORCA TERMINATED NORMALLY\n"
            files[f"{remote}/{run}/job.out"] = log.encode()
            files[f"{remote}/{run}/job.hess"] = b"native hessian\n"
    payload = json.dumps({"jobs": jobs}).encode()
    (inputs / "manifest.json").write_bytes(payload)
    files[f"{remote}/manifest.json"] = payload
    receipt = {"job_id": "4910235", "count": 12, "remote_directory": remote,
               "manifest_sha256": hashlib.sha256(payload).hexdigest(), "array_index": {str(i): j["run"] for i, j in enumerate(jobs, 1)}}
    receipt_path = tmp_path / "receipt.json"
    receipt_path.write_text(json.dumps(receipt), encoding="utf8")
    return inputs, receipt_path, files


class Bridge:
    def __init__(self, files, corrupt=False, exit_code="0:0"):
        self.files, self.corrupt, self.exit_code, self.downloads = files, corrupt, exit_code, []

    def __call__(self, operation, command, *args):
        if operation == "get":
            self.downloads.append(command)
            Path(args[0]).write_bytes(self.files[command] + (b"corrupt" if self.corrupt else b""))
            return ""
        assert operation == "run"
        if command == "date -Is":
            return "2026-12-06T12:43:44+08:00\n"
        if command.startswith("sacct "):
            return "".join(f"4910235_{i}|COMPLETED|{self.exit_code}\n" for i in range(1, 7)) + "4910235_7|RUNNING|0:0\n4910235_8|RUNNING|0:0\n4910235_[9-12%2]|PENDING|0:0\n"
        if command.startswith("squeue "):
            return "4910235_[9-12%2]|PENDING|JobArrayTaskLimit\n"
        if command.startswith("sha256sum "):
            return "".join(f"{hashlib.sha256(self.files[p]).hexdigest()}  {p}\n" for p in command.split()[1:])
        if command.startswith("cd ") and command.endswith(" && ls -1"):
            prefix = command.split()[1] + "/"
            return "\n".join(p[len(prefix):] for p in self.files if p.startswith(prefix)) + "\n"
        raise AssertionError(command)


def test_six_terminal_screens_keep_all_twelve_and_no_synthetic_xyz(tmp_path):
    inputs, receipt, files = fixture(tmp_path)
    bridge = Bridge(files)
    result = module().collect(inputs, receipt, tmp_path / "recovery", bridge)
    assert len(result["runs"]) == 12
    assert result["local_input_files_verified"] == result["remote_input_files_verified"] == 24
    assert result["statuses"] == {"NUMERICAL_MINIMUM_SCREEN_PASS": 6, "AWAITING_TERMINAL_JOB": 6}
    assert len(bridge.downloads) == 24
    assert not list((tmp_path / "recovery").rglob("job.xyz"))
    assert all(r["scientific_admission"] == "NOT_EVALUATED" for r in result["runs"])


def test_remote_hash_and_download_must_match(tmp_path):
    inputs, receipt, files = fixture(tmp_path)
    with pytest.raises(ValueError, match="download.*hash"):
        module().collect(inputs, receipt, tmp_path / "recovery", Bridge(files, corrupt=True))


def test_nonzero_slurm_exit_never_passes_numerical_gate(tmp_path):
    inputs, receipt, files = fixture(tmp_path)
    result = module().collect(inputs, receipt, tmp_path / "recovery", Bridge(files, exit_code="1:0"))
    assert result["statuses"] == {"REVIEW_SCHEDULER_EXIT": 6, "AWAITING_TERMINAL_JOB": 6}


def test_existing_immutable_raw_cannot_be_overwritten(tmp_path):
    path = tmp_path / "raw.out"
    path.write_bytes(b"original")
    with pytest.raises(ValueError, match="immutable"):
        module().immutable_store(path, b"different")
    assert path.read_bytes() == b"original"


def test_changed_local_input_stops_before_bridge(tmp_path):
    inputs, receipt, files = fixture(tmp_path)
    (inputs / "salt_1/job.inp").write_bytes(b"changed")
    bridge = Bridge(files)
    with pytest.raises(ValueError, match="input.*hash"):
        module().collect(inputs, receipt, tmp_path / "recovery", bridge)
    assert bridge.downloads == []


@pytest.mark.parametrize(('accounting_kind', 'message', 'accepted'), [
    ('terminal', 'slurm_load_jobs error: Invalid job id specified\n', True),
    ('partial', 'slurm_load_jobs error: Invalid job id specified\n', False),
    ('missing', 'slurm_load_jobs error: Invalid job id specified\n', False),
    ('terminal', 'Connection timed out\n', False),
])
def test_queue_expiry_requires_complete_terminal_accounting(tmp_path, accounting_kind, message, accepted):
    inputs, receipt, files = fixture(tmp_path)
    original = Bridge(files)

    def bridge(operation, command, *args):
        if operation == 'run' and command.startswith('squeue '):
            raise RuntimeError(message)
        if operation == 'run' and command.startswith('sacct ') and accounting_kind != 'partial':
            count = 12 if accounting_kind == 'terminal' else 11
            return ''.join(f'4910235_{i}|COMPLETED|0:0\n' for i in range(1, count + 1))
        return original(operation, command, *args)

    output = tmp_path / 'recovery'
    if accepted:
        result = module().collect(inputs, receipt, output, bridge)
        assert len(result['runs']) == 12
        assert result['statuses'] == {'NUMERICAL_MINIMUM_SCREEN_PASS': 6, 'MISSING_TERMINAL_OUTPUT': 6}
        assert (output / 'queue_query_error.txt').read_text() == message
        assert (output / 'queue.txt').read_bytes() == b''
    else:
        with pytest.raises(RuntimeError, match=message.strip()):
            module().collect(inputs, receipt, output, bridge)
        assert original.downloads == []
