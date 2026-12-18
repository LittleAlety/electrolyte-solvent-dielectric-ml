"""交叉校验：`.gitattributes` 的字节 pin 规则 ⇄ LF 测试白名单（双向）。

Lead 2026-11-26 裁决 (a) 的附带要求：白名单不能只是硬编码，否则
* 将来新加一个 `outputs/** -text` 目录会被 LF 测试静默放过；
* 或者有人白名单一个其实没有 `-text` 的目录，白名单就成了空头承诺。

本测试两个方向都查，并额外确认白名单里的目录确实存在且确实被 git 当作
非文本（`-text`）处理。
"""
from __future__ import annotations

from pathlib import Path

import pin_whitelist as pw

REPO = pw.REPO


def test_every_gitattributes_text_unset_dir_is_whitelisted() -> None:
    declared = set(pw.gitattributes_pinned_dirs())
    listed = set(pw.pinned_dir_prefixes())
    missing = declared - listed
    assert not missing, (
        ".gitattributes 声明了 -text，但 LF 测试白名单里没有对应条目（会被静默放过）：%s"
        % sorted(missing))


def test_every_whitelisted_dir_has_a_text_unset_rule() -> None:
    declared = set(pw.gitattributes_pinned_dirs())
    listed = set(pw.pinned_dir_prefixes())
    extra = listed - declared
    assert not extra, (
        "白名单里的目录在 .gitattributes 里没有 -text 规则（成了空头承诺）：%s"
        % sorted(extra))


def test_whitelisted_dirs_exist() -> None:
    missing = [d for d in pw.pinned_dir_prefixes() if not (REPO / d).is_dir()]
    assert not missing, "白名单目录不存在：%s" % missing


def test_whitelisted_dirs_are_not_text_normalised() -> None:
    """白名单目录里的文件必须被 git 当作非文本，否则字节 pin 无从谈起。"""
    import subprocess

    for d in pw.pinned_dir_prefixes():
        files = sorted(p for p in (REPO / d).rglob("*") if p.is_file())
        assert files, "白名单目录是空的：%s" % d
        f = files[0]
        proc = subprocess.run(["git", "check-attr", "text", str(f.relative_to(REPO))],
                              cwd=str(REPO), capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        assert proc.stdout.strip().endswith("text: unset"), (
            "%s 没有被 -text 覆盖：%s" % (f.relative_to(REPO), proc.stdout.strip()))
