"""Git attributes preserve raw evidence without relaxing ordinary text guards."""
import hashlib
import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def hygiene():
    spec = importlib.util.spec_from_file_location("hygiene_attributes", ROOT / "tests/test_repo_hygiene.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize(("relative", "expected"), [
    ("outputs/final/evidence_snapshots/444dd20e8f1503685a746da739a4136adea5007d956897b2abb0e4ca7f491121/branch_inventory.csv",
     "444dd20e8f1503685a746da739a4136adea5007d956897b2abb0e4ca7f491121"),
    ("outputs/b779_multiscale_evaluation/final/closure_20261206/remediation_round2/archive/B_FINAL_HASH_MANIFEST.json",
     "871440b4e70ed486a8622064e256aaaf3021682fc52446594e9254aabd7167ec"),
])
def test_git_clean_filter_preserves_exact_historical_bytes(relative, expected):
    payload = (ROOT / relative).read_bytes()
    assert hashlib.sha256(payload).hexdigest() == expected
    filtered = subprocess.check_output(["git", "hash-object", "--stdin", f"--path={relative}"], cwd=ROOT, input=payload)
    raw = subprocess.check_output(["git", "hash-object", "--no-filters", "--stdin"], cwd=ROOT, input=payload)
    assert filtered == raw


def repository(tmp_path, monkeypatch, raw=False, text_attribute="text"):
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True, capture_output=True)
    (tmp_path / ".gitattributes").write_text(f"raw.csv -text -eol\nregular.csv {text_attribute}\n", encoding="utf8")
    source = tmp_path / ("raw.csv" if raw else "regular.csv")
    source.write_bytes(b"name,value\r\nexample,1\r\n")
    sentinel = tmp_path / "sentinel.txt"
    sentinel.write_bytes(b"LF\n")
    probes = tmp_path / "probes"
    probes.mkdir()
    (probes / "pins.json").write_text(json.dumps({"input_path": source.name,
        "input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "sentinel_path": sentinel.name, "sentinel_sha256": hashlib.sha256(sentinel.read_bytes()).hexdigest()}), encoding="utf8")
    mod = hygiene()
    monkeypatch.setattr(mod, "REPOSITORY_ROOT", tmp_path)
    monkeypatch.setattr(mod, "_tracked_files", lambda: [source, sentinel])
    return mod, source


@pytest.mark.parametrize("guard", ["test_tracked_text_files_are_checked_out_with_lf_endings", "test_no_sha256_pin_is_satisfied_only_by_crlf_bytes"])
def test_only_explicit_unset_raw_evidence_is_exempt(tmp_path, monkeypatch, guard):
    mod, _ = repository(tmp_path, monkeypatch, raw=True)
    getattr(mod, guard)()


@pytest.mark.parametrize("attribute", ["text", "text=auto", "!text"])
@pytest.mark.parametrize("guard", ["test_tracked_text_files_are_checked_out_with_lf_endings", "test_no_sha256_pin_is_satisfied_only_by_crlf_bytes"])
def test_regular_text_crlf_and_crlf_only_pins_are_still_rejected(tmp_path, monkeypatch, attribute, guard):
    mod, _ = repository(tmp_path, monkeypatch, text_attribute=attribute)
    with pytest.raises(AssertionError, match="CRLF"):
        getattr(mod, guard)()


@pytest.mark.parametrize("response", [b"regular.csv\0text\0unset", b"regular.csv\0text\0unknown\0", b"other.csv\0text\0unset\0", b""])
def test_attribute_parse_failures_do_not_exempt_text(tmp_path, monkeypatch, response):
    mod, source = repository(tmp_path, monkeypatch)
    completed = subprocess.CompletedProcess([], 0, stdout=response, stderr=b"")
    monkeypatch.setattr(mod.subprocess, "run", lambda *args, **kwargs: completed)
    with pytest.raises(AssertionError):
        mod._text_attributes([source])


def test_attribute_command_failure_does_not_exempt_text(tmp_path, monkeypatch):
    mod, source = repository(tmp_path, monkeypatch)

    def failed(*args, **kwargs):
        raise subprocess.CalledProcessError(1, args[0], stderr=b"failed")

    monkeypatch.setattr(mod.subprocess, "run", failed)
    with pytest.raises(subprocess.CalledProcessError):
        mod._text_attributes([source])
