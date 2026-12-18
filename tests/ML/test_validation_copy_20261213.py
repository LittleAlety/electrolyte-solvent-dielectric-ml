"""A validation copy must preserve dirty bytes without sharing mutable files."""
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
SCRIPT = ROOT / "outputs/b779_multiscale_evaluation/final/validation_isolation_20261213_copy_v1/prepare_copy.py"


def module():
    spec = importlib.util.spec_from_file_location("validation_copy", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def source(tmp_path):
    root = tmp_path / "source"
    root.mkdir()
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    (root / "data.csv").write_bytes(b"staged\r\n")
    subprocess.run(["git", "-C", str(root), "add", "data.csv"], check=True)
    (root / "data.csv").write_bytes(b"dirty\r\n")
    (root / "new.txt").write_bytes(b"untracked\n")
    return root


def test_preserves_dirty_bytes_actual_index_and_independent_files(tmp_path):
    root = source(tmp_path)
    target = tmp_path / "copy"
    report = module().prepare(root, target, [])
    assert (target / "data.csv").read_bytes() == b"dirty\r\n"
    assert (target / ".git/index").read_bytes() == (root / ".git/index").read_bytes()
    assert (target / "new.txt").read_bytes() == b"untracked\n"
    assert not (target / ".git/objects/info/alternates").exists()
    (target / "data.csv").write_bytes(b"test mutated copy")
    assert (root / "data.csv").read_bytes() == b"dirty\r\n"
    assert report["shared_file_identities"] == 0
    assert report["test_execution_authorized"] is False


@pytest.mark.parametrize("kind", ["inside_source", "existing", "external_pin"])
def test_unsafe_targets_and_external_pins_rejected_before_copy(tmp_path, kind):
    root = source(tmp_path)
    target = root / "nested" if kind == "inside_source" else tmp_path / "copy"
    extra = []
    if kind == "existing":
        target.mkdir()
    if kind == "external_pin":
        extra = [tmp_path / "outside"]
    with pytest.raises(ValueError):
        module().prepare(root, target, extra)
    assert not (target / "data.csv").exists()


def test_existing_hooks_and_object_alternates_rejected(tmp_path):
    root = source(tmp_path)
    alternate = root / ".git/objects/info/alternates"
    alternate.write_text(str(tmp_path / "external-objects"), encoding="utf8")
    with pytest.raises(ValueError, match="alternates"):
        module().prepare(root, tmp_path / "copy", [])


def test_dotdot_destination_cannot_hide_a_target_inside_source(tmp_path):
    root = source(tmp_path)
    (tmp_path / "outside").mkdir()
    with pytest.raises(ValueError):
        module().prepare(root, tmp_path / "outside/../source/nested", [])


def test_hooks_and_source_config_are_not_copied(tmp_path):
    root = source(tmp_path)
    (root / ".git/hooks/post-checkout").write_bytes(b"dangerous source hook")
    with (root / ".git/config").open("a", encoding="utf8") as handle:
        handle.write("\n[alias]\n external = !echo source-only\n")
    target = tmp_path / "copy"
    module().prepare(root, target, [])
    assert not (target / ".git/hooks/post-checkout").exists()
    assert b"source-only" not in (target / ".git/config").read_bytes()


def test_reparse_point_in_source_is_rejected_before_copy(tmp_path, monkeypatch):
    root = source(tmp_path)
    original = Path.is_junction
    monkeypatch.setattr(Path, "is_junction", lambda p: p == root / "data.csv" or original(p))
    target = tmp_path / "copy"
    with pytest.raises(ValueError, match="Linked path"):
        module().prepare(root, target, [])
    assert not target.exists()


def test_main_rejects_pin_changed_between_preflight_and_inventory(tmp_path, monkeypatch):
    root = source(tmp_path)
    target = tmp_path / "copy"
    manifest = tmp_path / "pins.json"
    pinned = root / "data.csv"
    manifest.write_text(json.dumps({"files": {str(pinned): hashlib.sha256(pinned.read_bytes()).hexdigest()}}), encoding="utf8")
    mod = module()
    original = mod.prepare

    def changed(*args, **kwargs):
        pinned.write_bytes(b"changed after initial pin preflight")
        return original(*args, **kwargs)

    monkeypatch.setattr(mod, "prepare", changed)
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), "--source", str(root), "--target", str(target),
                                     "--source-manifest", str(manifest), "--report", str(tmp_path / "report.json")])
    with pytest.raises(ValueError, match="Pinned source drift"):
        mod.main()
    assert not target.exists()


@pytest.mark.parametrize("tracked", [False, True])
def test_only_explicit_untracked_fixture_link_entries_may_be_excluded(tmp_path, monkeypatch, tracked):
    root = source(tmp_path)
    link, backup = root / "link", root / "backup"
    link.mkdir()
    backup.mkdir()
    (link / "fixture.txt").write_bytes(b"fixture")
    (backup / "fixture.txt").write_bytes(b"fixture")
    if tracked:
        subprocess.run(["git", "-C", str(root), "add", "link/fixture.txt"], check=True)
    original_junction, original_resolve = Path.is_junction, Path.resolve
    monkeypatch.setattr(Path, "is_junction", lambda p: p == link or original_junction(p))
    monkeypatch.setattr(Path, "resolve", lambda p, *a, **k: backup if p == link else original_resolve(p, *a, **k))
    target = tmp_path / "copy"
    if tracked:
        with pytest.raises(ValueError, match="Tracked or pinned"):
            module().prepare(root, target, [], link_exclusions={"link": "backup"})
        assert not target.exists()
    else:
        report = module().prepare(root, target, [], link_exclusions={"link": "backup"})
        assert not (target / "link").exists()
        assert (target / "backup/fixture.txt").read_bytes() == b"fixture"
        assert report["excluded_untracked_fixture_links"]["link"]["omitted_entries"] == ["link/fixture.txt"]
