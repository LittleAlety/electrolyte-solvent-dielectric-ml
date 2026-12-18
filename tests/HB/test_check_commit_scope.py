# -*- coding: utf-8 -*-
"""check_commit_scope 的回归测试：分类、判定、CLI 三态、账本复算。

纪律：测试**不碰共享索引**（不 git add / 不 commit）。涉及 git 的用例只读历史提交：
* 负例用事故提交 ``f2cd883``（37 路径 = 24 wp3 + 1 shared_docs + 12 外来）；
* 正例用修好后的 path-scoped 提交 ``4e76873``（5 路径全 wp3）。
"""

from __future__ import annotations

import importlib.util
import json
from collections import OrderedDict
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
SCRIPT = REPO / "scripts" / "production" / "validation" / "check_commit_scope.py"
REGISTRY = REPO / "scripts" / "production" / "validation" / "commit_scopes.json"


def _load():
    spec = importlib.util.spec_from_file_location("check_commit_scope", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def scope():
    return _load()


@pytest.fixture(scope="module")
def groups(scope):
    return OrderedDict(scope.load_scopes(REGISTRY)["groups"])


# ---------------------------------------------------------------------------
# 纯函数：分类与判定
# ---------------------------------------------------------------------------


def test_classification_takes_the_first_matching_group(scope, groups) -> None:
    assert scope.classify_path("outputs/physics_completion/production/wp3_manifest_v1.json", groups) == "wp3"
    assert scope.classify_path("scripts/production/wp3/build_wp3_manifest_v1.py", groups) == "wp3"
    assert scope.classify_path("docs/65_repo_layout.md", groups) == "shared_docs"
    assert scope.classify_path("outputs/week39/manifest.json", groups) == "wp2_labels"
    # 未登记路径不能被静默放行
    assert scope.classify_path("totally/unknown/path.txt", groups) == scope.UNCLASSIFIED


def test_group_order_is_semantic(scope) -> None:
    # 两个组都能匹配时，取先写的那个（先具体后宽泛是使用纪律）
    narrow_first = OrderedDict([
        ("narrow", ["outputs/week39/manifest.json"]),
        ("wide", ["outputs/week39/*"]),
    ])
    assert scope.classify_path("outputs/week39/manifest.json", narrow_first) == "narrow"
    wide_first = OrderedDict(reversed(list(narrow_first.items())))
    assert scope.classify_path("outputs/week39/manifest.json", wide_first) == "wide"


def test_judge_separates_allowed_and_foreign(scope, groups) -> None:
    paths = [
        "outputs/physics_completion/production/wp3_manifest_v1.json",
        "docs/65_repo_layout.md",
        "outputs/week39/manifest.json",
    ]
    result = scope.judge(paths, groups, {"wp3", "shared_docs"}, [])
    assert result["total"] == 3
    assert not result["clean"]
    assert [path for path, _ in result["allowed"]] == [
        "outputs/physics_completion/production/wp3_manifest_v1.json",
        "docs/65_repo_layout.md",
    ]
    assert [(path, group) for path, group in result["foreign"]] == [
        ("outputs/week39/manifest.json", "wp2_labels")
    ]
    assert result["counts"]["wp3"] == 1


def test_empty_path_list_is_clean(scope, groups) -> None:
    result = scope.judge([], groups, {"wp3"}, [])
    assert result["total"] == 0
    assert result["clean"] is True
    assert result["counts"] == {}


def test_unclassified_paths_cannot_be_allowed_by_group(scope, groups) -> None:
    # 即便显式把 unclassified 写进允许组，也不允许（防止"放行一切未知路径"）
    result = scope.judge(["mystery/file.xyz"], groups, {scope.UNCLASSIFIED}, [])
    assert result["clean"] is False
    assert result["foreign"][0][1] == scope.UNCLASSIFIED


def test_resolve_allowed_supports_three_syntaxes(scope, groups) -> None:
    allowed_groups, patterns = scope.resolve_allowed(["group=wp3,shared_docs"], groups)
    assert allowed_groups == {"wp3", "shared_docs"} and patterns == []

    # t16 示例写法：就地命名组
    allowed_groups, patterns = scope.resolve_allowed(
        ["wp3=outputs/physics_completion/production/wp3_*,scripts/production/wp3/*"], groups)
    assert allowed_groups == set()
    assert patterns == ["outputs/physics_completion/production/wp3_*", "scripts/production/wp3/*"]

    # 纯字面前缀
    allowed_groups, patterns = scope.resolve_allowed(["tests/test_wp3_*"], groups)
    assert allowed_groups == set() and patterns == ["tests/test_wp3_*"]


def test_resolve_allowed_rejects_unknown_group(scope, groups) -> None:
    with pytest.raises(scope.ScopeError):
        scope.resolve_allowed(["group=wp9_typo"], groups)


# ---------------------------------------------------------------------------
# CLI：负例 / 正例 / 账本复算
# ---------------------------------------------------------------------------


def _git_available() -> bool:
    import subprocess
    try:
        return subprocess.run(["git", "rev-parse", "--git-dir"], cwd=REPO,
                              capture_output=True).returncode == 0
    except FileNotFoundError:
        return False


pytestmark = pytest.mark.skipif(not _git_available(), reason="git metadata unavailable")


def test_negative_case_lists_the_twelve_foreign_paths(scope, capsys) -> None:
    """真实事后审计：f2cd883 应列出 12 个外来路径并非 0 退出。"""

    exit_code = scope.main(["--commit", "f2cd883", "--allow", "group=wp3,shared_docs"])
    out = capsys.readouterr().out
    assert exit_code == 1
    assert "37 paths" in out
    foreign_lines = [line for line in out.splitlines() if line.startswith("  FOREIGN")]
    assert len(foreign_lines) == 12
    assert any("outputs/week39/manifest.json" in line for line in foreign_lines)
    # 自己的骨架文档改动不是外来路径（属于 shared_docs，已放行）
    assert not any("docs/65_repo_layout.md" in line for line in foreign_lines)
    assert "FOREIGN=12" in out
    # Windows GBK 终端：控制台输出必须保持纯 ASCII（否则队友会以为脚本坏了）
    assert out.isascii(), "console output must be ASCII-only for GBK terminals"


def test_positive_case_is_clean(scope, capsys) -> None:
    """修好后的 path-scoped 提交只含 wp3，应 CLEAN 且退出 0。"""

    exit_code = scope.main(["--commit", "4e76873", "--allow", "group=wp3"])
    out = capsys.readouterr().out
    assert exit_code == 0
    assert "CLEAN" in out
    assert "FOREIGN" not in out
    assert out.isascii()


def test_same_commit_fails_when_scope_is_wrong(scope, capsys) -> None:
    exit_code = scope.main(["--commit", "4e76873", "--allow", "group=shared_docs"])
    out = capsys.readouterr().out
    assert exit_code == 1
    assert "FOREIGN=5" in out
    assert out.isascii()


def test_self_audit_recomputes_the_pinned_incident(scope, capsys) -> None:
    exit_code = scope.main(["--self-audit"])
    out = capsys.readouterr().out
    assert exit_code == 0
    assert "PASS f2cd883" in out
    assert "total=37" in out
    assert "foreign=12" in out
    assert out.isascii()


def test_registry_incident_is_internally_consistent() -> None:
    payload = json.loads(REGISTRY.read_text(encoding="utf-8"))
    incident = payload["incidents"][0]
    assert incident["commit"] == "f2cd883"
    assert incident["total"] == 37
    assert incident["owned"] == 25
    assert incident["foreign"] == 12
    assert incident["owned"] + incident["foreign"] == incident["total"]
    assert sum(incident["counts"].values()) == incident["total"]
    assert len(incident["foreign_paths"]) == incident["foreign"]
    assert "37 = 12 外来 + 25 自有" in incident["record"]


def test_missing_allow_spec_is_a_usage_error(scope, capsys) -> None:
    exit_code = scope.main(["--commit", "4e76873"])
    assert exit_code == 2
    assert "at least one --allow" in capsys.readouterr().err


def test_requires_exactly_one_mode(scope) -> None:
    assert scope.main(["--staged", "--commit", "4e76873", "--allow", "group=wp3"]) == 2
    assert scope.main(["--allow", "group=wp3"]) == 2


# ---------------------------------------------------------------------------
# 并发纪律：HEAD 会漂，核验自己的提交要用显式 sha
# ---------------------------------------------------------------------------


def test_head_gets_a_stderr_warning(scope, capsys) -> None:
    exit_code = scope.main(["--commit", "HEAD", "--allow", "group=wp3"])
    captured = capsys.readouterr()
    assert exit_code in (0, 1)  # 只看提醒，不对 HEAD 内容做断言
    assert "is racy in a shared working tree" in captured.err
    assert "prefer an explicit sha" in captured.err
    assert "HEAD now resolves to" in captured.err
    assert captured.err.isascii()
    # stdout 仍是机器可读的纯 ASCII 报告
    assert captured.out.isascii()


def test_explicit_sha_does_not_warn(scope, capsys) -> None:
    scope.main(["--commit", "4e76873", "--allow", "group=wp3"])
    captured = capsys.readouterr()
    assert "is racy" not in captured.err
    assert captured.out.isascii()


def test_resolved_sha_appears_in_the_report_label(scope, capsys) -> None:
    """HEAD 被解析后用 sha 作报告标签，便于把结论钉到具体提交。"""

    import subprocess
    head_sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO,
                              capture_output=True, text=True, encoding="utf-8").stdout.strip()
    scope.main(["--commit", "HEAD", "--allow", "group=wp3"])
    out = capsys.readouterr().out
    assert head_sha[:7] in out


# ---------------------------------------------------------------------------
# --allow 的目录写法（WP2 实测陷阱：dir/ 用 fnmatch 不匹配子路径）
# ---------------------------------------------------------------------------


def test_plain_fnmatch_would_miss_a_directory_slash(scope, groups) -> None:
    """先钉住陷阱本身：'dir/' 当作 fnmatch 模式匹配不到 dir/x.csv。"""

    paths = [
        "outputs/physics_completion/candidates/README.md",
        "outputs/physics_completion/candidates/wp2_pool_manifest.json",
    ]
    trap = scope.judge(paths, groups, set(), ["outputs/physics_completion/candidates/"])
    assert trap["clean"] is False
    assert len(trap["foreign"]) == 2


def test_trailing_slash_is_normalised_to_a_glob(scope) -> None:
    notes: list[tuple[str, str]] = []
    normalized = scope.normalize_allow_pattern(
        "outputs/physics_completion/candidates/", notes=notes)
    assert normalized == "outputs/physics_completion/candidates/*"
    assert any(level == "note" and "normalised" in message for level, message in notes)


def test_existing_directory_without_slash_is_normalised(scope) -> None:
    notes: list[tuple[str, str]] = []
    normalized = scope.normalize_allow_pattern("outputs/physics_completion/candidates", notes=notes)
    assert normalized == "outputs/physics_completion/candidates/*"
    assert any("existing directory" in message for level, message in notes)


def test_missing_literal_path_warns_instead_of_silently_foreign(scope) -> None:
    notes: list[tuple[str, str]] = []
    normalized = scope.normalize_allow_pattern("no/such/dir", notes=notes)
    assert normalized == "no/such/dir"  # 不改写用户输入
    assert any(level == "WARNING" and "write" in message for level, message in notes)


def test_glob_and_file_patterns_are_left_untouched(scope) -> None:
    assert scope.normalize_allow_pattern("scripts/production/wp3/*") == "scripts/production/wp3/*"
    assert scope.normalize_allow_pattern("scripts/build_wp2_pool.py") == "scripts/build_wp2_pool.py"


def test_wp2_commit_passes_with_the_trailing_slash_form(scope, capsys) -> None:
    """真实回归：fec4d8d（WP2 提交）用 'dir/' 写法也必须 CLEAN。"""

    exit_code = scope.main([
        "--commit", "fec4d8d",
        "--allow", "outputs/physics_completion/candidates/",
        "--allow", "scripts/build_wp2_pool.py,scripts/run_wp2_pool_p0.py,"
                   "tests/test_build_wp2_pool.py,tests/test_run_wp2_pool_p0.py",
    ])
    captured = capsys.readouterr()
    assert exit_code == 0
    assert "CLEAN" in captured.out
    assert captured.out.isascii()
    assert "normalised to" in captured.err  # 归一化在 stderr 里可见
    assert captured.err.isascii()


def test_list_groups_documents_the_directory_rule(scope, capsys) -> None:
    assert scope.main(["--list-groups"]) == 0
    out = capsys.readouterr().out
    assert "directory rule" in out
    assert "dir/*" in out
    assert out.isascii()


# ---------------------------------------------------------------------------
# scope registry 自身的归属（config_shared）与「单组假 FOREIGN」的指路
# ---------------------------------------------------------------------------


def test_scope_registry_belongs_to_the_shared_config_group(scope, groups) -> None:
    registry = "scripts/production/validation/commit_scopes.json"
    assert scope.classify_path(registry, groups) == "config_shared"


def test_registry_change_with_business_group_only_gets_a_hint(scope, capsys) -> None:
    """只声明业务组时如实报 1 条 FOREIGN，但在 stderr 指路补 config_shared。"""

    exit_code = scope.main(["--commit", "147ccdf", "--allow", "group=wp3f_geometry_backfill"])
    captured = capsys.readouterr()
    assert exit_code == 1
    assert "FOREIGN=1" in captured.out
    assert "HINT" in captured.err and "config_shared" in captured.err
    assert captured.err.isascii()


def test_registry_change_is_clean_with_both_groups(scope, capsys) -> None:
    exit_code = scope.main([
        "--commit", "147ccdf",
        "--allow", "group=wp3f_geometry_backfill,config_shared",
    ])
    captured = capsys.readouterr()
    assert exit_code == 0
    assert "CLEAN" in captured.out
