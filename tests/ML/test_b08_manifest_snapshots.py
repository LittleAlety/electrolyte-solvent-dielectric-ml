"""B08 immutable evidence snapshots preserve historical branch bytes."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
HISTORICAL = "444dd20e8f1503685a746da739a4136adea5007d956897b2abb0e4ca7f491121"


def builder():
    spec = importlib.util.spec_from_file_location("b08_snapshot_builder", ROOT / "scripts/b08/build_final_package.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_source_is_read_once_and_later_live_changes_preserve_snapshot(tmp_path, monkeypatch):
    source = tmp_path / "outputs/b00/branch_inventory.csv"
    source.parent.mkdir(parents=True)
    source.write_bytes(b"branch,value\nmain,1\n")
    reads = []
    original = Path.read_bytes

    def counted(path):
        if path == source:
            reads.append(path)
        return original(path)

    monkeypatch.setattr(Path, "read_bytes", counted)
    key, meta = builder().snapshot_file(source, tmp_path)
    assert len(reads) == 1
    assert meta["source_path"] == "outputs/b00/branch_inventory.csv"
    assert meta["snapshot_kind"] == "content_addressed_raw_bytes"
    snapshot = tmp_path / key
    frozen = original(snapshot)
    assert hashlib.sha256(frozen).hexdigest() == meta["sha256"]
    source.write_bytes(b"branch,value\nmain,2\n")
    new_key, _ = builder().snapshot_file(source, tmp_path)
    assert new_key != key
    assert original(snapshot) == frozen


def test_existing_snapshot_is_never_overwritten_on_tampering(tmp_path):
    source = tmp_path / "outputs/b00/branch_inventory.csv"
    source.parent.mkdir(parents=True)
    source.write_bytes(b"fixed")
    mod = builder()
    key, _ = mod.snapshot_file(source, tmp_path)
    path = tmp_path / key
    path.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="snapshot"):
        mod.snapshot_file(source, tmp_path)
    assert path.read_bytes() == b"tampered"


def test_restored_historical_snapshot_matches_original_manifest_exactly():
    manifest = json.loads((ROOT / "outputs/final/B_FINAL_HASH_MANIFEST.json").read_text(encoding="utf8"))
    key = f"outputs/final/evidence_snapshots/{HISTORICAL}/branch_inventory.csv"
    meta = manifest["files"][key]
    payload = (ROOT / key).read_bytes()
    assert len(payload) == meta["bytes"] == 379
    assert hashlib.sha256(payload).hexdigest() == meta["sha256"] == HISTORICAL
    assert payload.count(b"\r\n") == 4
    assert meta["source_path"] == "outputs/b00/branch_inventory.csv"
    assert "outputs/b00/branch_inventory.csv" not in manifest["files"]
