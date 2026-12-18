"""A runtime mismatch or stale review must stop before any model fit."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
BASE = ROOT / "outputs/b773_corrected_transfer/common_cohort_20261214_attempts"
WRAPPER = BASE / "guarded_evaluation.py"


def load_wrapper():
    spec = importlib.util.spec_from_file_location("runtime_guard_1214", WRAPPER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("mode", ["runtime", "review_hash", "wrapper_hash", "valid"])
def test_guard_stops_before_fit_and_keeps_matching_runtime_in_same_process(tmp_path, monkeypatch, mode):
    module = load_wrapper()
    prepared = tmp_path / "prepared_v1"
    prepared.mkdir()
    for name in ("protocol.json", "prepared.json"):
        (prepared / name).write_bytes((BASE / "prepared_v1" / name).read_bytes())
    validation = tmp_path / "pre_eval_validation.json"
    validation.write_bytes((BASE / "pre_eval_validation.json").read_bytes())
    protocol = json.loads((prepared / "protocol.json").read_bytes())
    if mode == "runtime":
        protocol["versions"]["numpy"] = "wrong-version-fixture"
        (prepared / "protocol.json").write_text(json.dumps(protocol), encoding="utf8")
    sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    review = {"verdict": "NO_CRITICAL_OR_IMPORTANT_FINDINGS",
              "authorized_protocol_sha256": sha(prepared / "protocol.json"),
              "prepared_sha256": sha(prepared / "prepared.json"),
              "pre_eval_validation_sha256": sha(validation),
              "code_hashes": {WRAPPER.relative_to(ROOT).as_posix(): sha(WRAPPER)}}
    if mode == "wrapper_hash":
        review["code_hashes"][WRAPPER.relative_to(ROOT).as_posix()] = "0" * 64
    path = tmp_path / "pre_eval_review.json"
    path.write_text(json.dumps(review), encoding="utf8")
    pin = "0" * 64 if mode == "review_hash" else sha(path)
    calls = []

    def fit_spy(*args):
        calls.append(args)
        return {"status": "TEST_SPY_NO_FIT"}

    monkeypatch.setattr(module.runner, "evaluate", fit_spy)
    if mode == "valid":
        assert module.fit(tmp_path, pin)["status"] == "TEST_SPY_NO_FIT"
        assert len(calls) == 1
        preflight = json.loads((tmp_path / "coordinator_validation/runtime_preflight.json").read_bytes())
        assert preflight["versions"] == module.versions() == protocol["versions"]
        assert preflight["pre_eval_review_sha256"] == pin
    else:
        with pytest.raises(ValueError, match="runtime|review|wrapper"):
            module.fit(tmp_path, pin)
        assert calls == []
        assert not (tmp_path / "coordinator_validation/runtime_preflight.json").exists()
    assert not (tmp_path / "results_v1").exists()
