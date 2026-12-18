"""Normalization preserves historical evidence and rejects drift before writing."""
import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def case(tmp_path, monkeypatch):
    helpers = load("archive_tests", ROOT / "tests/test_b779_cache_byte_archive.py")
    archive_case = helpers.case.__wrapped__(tmp_path, monkeypatch)
    archive, root, census, catalog, pin, rows = archive_case
    archive.build(root, census, catalog, root / "archive", pin)
    module = load("normalizer", ROOT / "scripts/b779_multiscale_evaluation/normalize_reviewed_cache_20261210.py")
    monkeypatch.setattr(module, "COUNTS", archive.COUNTS)
    return module, root, catalog, pin, rows, archive.sha((root / "archive/manifest.json").read_bytes())


def check(case):
    m, root, catalog, pin, _, manifest_pin = case
    return m.check(root, root / "archive", catalog, manifest_pin, pin)


def apply(case, journal="run"):
    m, root, catalog, pin, _, manifest_pin = case
    return m.apply(root, root / "archive", catalog, root / journal, manifest_pin, pin)


def test_later_drift_rejects_before_first_source_write(case):
    _, root, _, _, rows, _ = case
    first = root / rows[0]["path"]
    original = first.read_bytes()
    (root / rows[-1]["path"]).write_bytes(b"{}")
    assert check(case)["states"] == {"OLD_RAW": 1, "DRIFT": 1}
    with pytest.raises(ValueError):
        apply(case)
    assert first.read_bytes() == original
    assert not (root / "run").exists()


def test_apply_is_lf_only_idempotent_and_archive_verifies_afterwards(case):
    _, root, _, _, rows, _ = case
    original = {r["path"]: (root / r["path"]).read_bytes() for r in rows}
    assert check(case)["states"] == {"OLD_RAW": 2}
    result = apply(case)
    assert result["states"] == {"LF_CANONICAL": 2}
    assert check(case)["archive_integrity"] == "PASS"
    stats = {(root / p).stat().st_mtime_ns for p in original}
    again = apply(case, "again")
    assert again["changed"] == 0
    assert stats == {(root / p).stat().st_mtime_ns for p in original}
    for p, raw in original.items():
        assert (root / p).read_bytes() == raw.replace(b"\r\n", b"\n")


@pytest.mark.parametrize("kind", ["object", "manifest", "index", "attribute", "missing"])
def test_preflight_rejects_changed_evidence_index_or_attributes(case, kind):
    _, root, _, _, rows, _ = case
    if kind == "object":
        p = next((root / "archive/objects").glob("*.gz"))
        p.write_bytes(p.read_bytes() + b"changed")
    elif kind == "manifest":
        p = root / "archive/manifest.json"
        p.write_bytes(p.read_bytes() + b" ")
    elif kind == "index":
        p = root / rows[0]["path"]
        raw = p.read_bytes()
        p.write_bytes(b"{}")
        subprocess.run(["git", "-C", str(root), "add", rows[0]["path"]], check=True)
        p.write_bytes(raw)
    elif kind == "attribute":
        (root / ".gitattributes").write_bytes(b"*.json -text\n")
    else:
        (root / rows[-1]["path"]).unlink()
    with pytest.raises(ValueError):
        apply(case)
    assert not (root / "run").exists()


def test_partial_failure_records_completed_and_intent_without_completion(case, monkeypatch):
    m, root, _, _, rows, _ = case
    replace = m.os.replace
    calls = []

    def fail_second(src, dst):
        calls.append(dst)
        if len(calls) == 2:
            raise OSError("simulated replacement failure")
        replace(src, dst)

    monkeypatch.setattr(m.os, "replace", fail_second)
    with pytest.raises(OSError, match="simulated"):
        apply(case)
    events = [json.loads(line) for line in (root / "run/journal.jsonl").read_text().splitlines()]
    assert [r["event"] for r in events] == ["INTENT", "DONE", "INTENT", "FAILED"]
    assert not (root / "run/completion.json").exists()
    assert check(case)["states"] == {"LF_CANONICAL": 1, "OLD_RAW": 1}
    assert check(case)["archive_integrity"] == "PASS"
    assert (root / rows[0]["path"]).read_bytes().find(b"\r\n") == -1
