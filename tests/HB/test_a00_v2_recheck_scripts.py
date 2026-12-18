# -*- coding: utf-8 -*-
"""t37：A00-v2 recheck 生成器从 work/ 迁入 scripts/production/validation/ 的回归测试。

钉住四件事：
1. 迁移版脚本存在、已登记进 `scripts/production/registry.json`（category=validation、路径一致）；
2. registry 是**纯追加**：HEAD 的旧条目仍是当前条目的前缀，条目只增不减（t11/t37 同类改动都这么记）；
3. `--check` 能用既有 28/28 哈希复核产物，且退出码 0、不写盘；
4. 迁移脚本的 sha256 与测试里的 pin 一致（漂移必须显式更新 pin 才能通过）。

源文件留在 `work/`（gitignored，不删），因此这里只断言仓库内副本。
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPTS = REPO / "scripts" / "production" / "validation"
REGISTRY = REPO / "scripts" / "production" / "registry.json"
OUT = REPO / "outputs" / "physics_completion_v2" / "a00_v2_recheck_20261128_codex_v2"

#: 迁移时的脚本 pin；脚本内容变更必须同步更新这里（防止静默漂移）。
PINNED_SHA256 = {
    "build_a00_v2_recheck.py": "88713c2fd9cc654b37aac0d66a91beb07f1760175ec19cffb69a4dac32252e1e",
    "finalize_a00_v2_recheck.py": "82eb45c6c19a8f70a6394851b66632b8dd25f40e5815d5eeb377fc75383051d4",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_migrated_scripts_exist_and_registered() -> None:
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    by_name = {entry["name"]: entry for entry in registry["scripts"]}
    for name in PINNED_SHA256:
        path = SCRIPTS / name
        assert path.is_file(), name
        entry = by_name[name]
        assert entry["category"] == "validation"
        assert entry["new"] == "scripts/production/validation/%s" % name
        assert entry["old"] == ""
        assert entry["decision"] == "add"
        assert entry["shim"] == "no"


def test_registry_is_append_only_against_head() -> None:
    head = subprocess.run(
        ["git", "show", "HEAD:scripts/production/registry.json"],
        cwd=REPO, capture_output=True,
    )
    assert head.returncode == 0, head.stderr.decode("utf-8", "replace")
    old = json.loads(head.stdout.decode("utf-8"))["scripts"]
    current = json.loads(REGISTRY.read_text(encoding="utf-8"))["scripts"]
    assert current[: len(old)] == old, "existing registry entries must not be rewritten"
    assert len(current) >= len(old)


def test_pinned_sha256_matches_files() -> None:
    for name, expected in PINNED_SHA256.items():
        actual = _sha(SCRIPTS / name)
        assert actual == expected, "%s drifted: update PINNED_SHA256 explicitly" % name


@pytest.mark.parametrize("name", ["build_a00_v2_recheck.py", "finalize_a00_v2_recheck.py"])
def test_check_verifies_28_artifacts_and_writes_nothing(name: str) -> None:
    assert OUT.is_dir(), "recheck artefacts directory missing"
    before = sorted(p.name for p in OUT.iterdir())
    result = subprocess.run(
        [sys.executable, "-B", str(SCRIPTS / name), "--check"],
        cwd=REPO, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    payload = json.loads(result.stdout.strip().splitlines()[-1])
    assert payload["check"] == "OK"
    assert payload["artifacts_pinned"] == 28
    assert payload["artifacts_verified"] == 28
    assert payload["problems"] == []
    after = sorted(p.name for p in OUT.iterdir())
    assert before == after, "--check must not write to the immutable artefact directory"


def test_layout_doc_registers_both_scripts() -> None:
    doc = (REPO / "docs" / "65_repo_layout.md").read_text(encoding="utf-8")
    for name in PINNED_SHA256:
        assert "validation/%s" % name in doc
