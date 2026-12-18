"""Mode repair must preserve both staged blobs and unstaged source edits."""
import hashlib
import importlib.util
import os
import subprocess
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")


def module():
    spec = importlib.util.spec_from_file_location("mode_repair", ROOT / "scripts/b779_multiscale_evaluation/repair_index_modes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def git(root, *args, env=None):
    return subprocess.check_output(["git", "-C", str(root), *args], env=env)


def fixture(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q")
    git(repo, "config", "core.autocrlf", "false")
    source = repo / "scripts/demo.py"
    source.parent.mkdir()
    source.write_bytes(b"#!/usr/bin/env python\nprint('original')\n")
    git(repo, "add", "scripts/demo.py")
    git(repo, "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid", "commit", "-qm", "fixture")
    return repo, source


def test_candidate_and_apply_preserve_unstaged_content_and_index_blob(tmp_path):
    repo, source = fixture(tmp_path)
    original = git(repo, "show", ":scripts/demo.py")
    source.write_bytes(b"#!/usr/bin/env python\nprint('user unstaged edit')\n")
    before = (repo / ".git/index").read_bytes()
    mod = module()
    plan = mod.prepare(repo, tmp_path / "plan", 1)
    assert (repo / ".git/index").read_bytes() == before
    env = {**os.environ, "GIT_INDEX_FILE": plan["candidate_index"]}
    assert git(repo, "show", ":scripts/demo.py", env=env) == original
    assert git(repo, "ls-files", "-s", env=env).startswith(b"100755 ")
    mod.apply(repo, tmp_path / "plan")
    assert git(repo, "show", ":scripts/demo.py") == original
    assert b"user unstaged edit" in source.read_bytes()
    assert git(repo, "diff", "--cached", "--numstat").strip() == b"0\t0\tscripts/demo.py"
    assert b"mode change 100644 => 100755" in git(repo, "diff", "--cached", "--summary")
    assert hashlib.sha256((tmp_path / "plan/before.index").read_bytes()).hexdigest() == plan["before_index_sha256"]


def test_staged_content_on_target_is_not_replaced(tmp_path):
    repo, source = fixture(tmp_path)
    source.write_bytes(b"#!/usr/bin/env python\nprint('staged user edit')\n")
    git(repo, "add", "scripts/demo.py")
    before = (repo / ".git/index").read_bytes()
    with pytest.raises(ValueError, match="HEAD"):
        module().prepare(repo, tmp_path / "plan", 1)
    assert (repo / ".git/index").read_bytes() == before


def test_changed_index_after_plan_and_foreign_lock_are_rejected(tmp_path):
    repo, source = fixture(tmp_path)
    mod = module()
    mod.prepare(repo, tmp_path / "plan", 1)
    source.write_bytes(b"#!/usr/bin/env python\nprint('new staging')\n")
    git(repo, "add", "scripts/demo.py")
    changed = (repo / ".git/index").read_bytes()
    with pytest.raises(ValueError, match="index changed"):
        mod.apply(repo, tmp_path / "plan")
    assert (repo / ".git/index").read_bytes() == changed
    lock = repo / ".git/index.lock"
    lock.write_bytes(b"someone else's lock")
    with pytest.raises(FileExistsError):
        mod.apply(repo, tmp_path / "plan")
    assert lock.read_bytes() == b"someone else's lock"


def test_wrong_expected_count_rejects_without_touching_index(tmp_path):
    repo, _ = fixture(tmp_path)
    before = (repo / ".git/index").read_bytes()
    with pytest.raises(ValueError, match="count"):
        module().prepare(repo, tmp_path / "plan", 2)
    assert (repo / ".git/index").read_bytes() == before
