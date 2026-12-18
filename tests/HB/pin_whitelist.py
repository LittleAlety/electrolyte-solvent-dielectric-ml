"""字节 pin 白名单：唯一来源。

Lead 2026-11-26 裁决 (a)：**LF 政策让位于字节 pin** —— 生成物"一律 LF"的规则
对已被 sha256 pin 的证据目录不适用，因为把 CRLF 转成 LF 会同时改动判据、pin
记录与全部派生哈希，等于为一条文本风格规则重建一条已验证的证据链。

白名单不能是硬编码：`tests/test_pin_whitelist_consistency.py` 交叉校验
「`.gitattributes` 里的 `outputs/** -text` 规则」与「本白名单」双向一致，
这样既不会将来新加 `-text` 目录被静默放过，也不会有人白名单一个并没有
`-text` 的目录。

消费方（`tests/test_generated_artefacts_lf.py`）只需：

    from pin_whitelist import pinned_dir_prefixes
    ... if any(rel.startswith(p) for p in pinned_dir_prefixes()): continue
"""
from __future__ import annotations

import re
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
GITATTRIBUTES = REPO / ".gitattributes"

#: 字节 pin 的证据目录（相对于仓库根，以 "/" 结尾）。每加一个 `-text` 规则，
#: 这里必须同步加一行，反之亦然 —— 由交叉校验测试强制。
PINNED_DIRS = (
    # WP4 判据/payload（本任务）
    "outputs/physics_completion/li_coordination/",
    # WP3 pilot 的字节 pin（同一类证据目录，交叉校验第一次跑就发现它在
    # .gitattributes 里已声明 -text 但没进白名单 —— 正是 Lead 担心的"静默放过"）
    "outputs/physics_completion/production/wp3_pilot_v1/",
)


def pinned_dir_prefixes() -> tuple[str, ...]:
    return PINNED_DIRS


def gitattributes_pinned_dirs() -> tuple[str, ...]:
    """从 .gitattributes 抽出 `outputs/** ... -text` 的目录前缀。"""
    if not GITATTRIBUTES.is_file():
        return ()
    found = []
    for raw in GITATTRIBUTES.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line or "-text" not in line:
            continue
        pattern = line.split()[0]
        if not pattern.startswith("outputs/"):
            continue
        if pattern.endswith("/**"):
            found.append(pattern[:-3] + "/")
        else:
            m = re.match(r"^(.*/)[^/]+$", pattern)
            if m:
                found.append(m.group(1))
    return tuple(sorted(set(found)))
