# -*- coding: utf-8 -*-
"""提交范围校验（非阻塞）：**只回答「这次提交有没有带走别人的东西」，不改索引**。

为什么存在
----------
共享工作树里，任何一次不带路径的 `git commit` 提交的都是**整个索引**。2026-11-26 的
`f2cd883` 就是这样把 wp0 已 `git add` 未 commit 的 t4 文件一起带走了：实测
**37 个路径 = 12 个外来（t4/t2）+ 25 个自有（24 含 wp3 + 1 仓库骨架文档）**。
Lead 裁决：不做 rebase，改为 path-scoped 提交；先把「可检查」做出来，**默认不装钩子**
（钩子不随仓库分发，且默认拦截可能卡住队友的无关提交）。

两种模式
--------
* ``--staged``：提交前自检暂存区（``git diff --cached --name-only``）；
* ``--commit <sha>``：事后审计某次提交（``git show --name-only``）。

判定口径
--------
``commit_scopes.json`` 把路径分成白名单组（fnmatch，按书写顺序取第一个命中）。
用 ``--allow group=wp3,shared_docs`` 声明"这次只该动这些组"；不匹配任何组的路径记
``unclassified``，同样算 foreign。存在 foreign 时退出码 **1**（干净 = 0，用法/环境错误 = 2）。

不确定性纪律
------------
* 只读：不 ``git add``、不改索引、不改工作树；
* 不装钩子：本脚本是**非阻塞**工具，是否在流程里用它由成员自己决定；
* 合并提交没有 name-only 差异，脚本会明确报 ``merge_commit_no_paths`` 而不是假装干净。

用法
----
::

    # 提交前（只该动 wp3 与骨架文档）
    python scripts/production/validation/check_commit_scope.py --staged --allow group=wp3,shared_docs

    # 事后审计 f2cd883（应列出 12 个外来路径并退出 1）
    python scripts/production/validation/check_commit_scope.py \
        --commit f2cd883 --allow group=wp3,shared_docs

    # 账本复算：把登记的事故计数/外来清单重新算一遍
    python scripts/production/validation/check_commit_scope.py --self-audit

    # 看分组（也会打印 --allow 语法与目录规则）
    python scripts/production/validation/check_commit_scope.py --list-groups

目录写法（WP2 实测陷阱）
------------------------
``--allow some/dir/`` 在 fnmatch 语义下只匹配字符串本身，**不匹配** ``some/dir/x.csv``，
会让自家路径全被报 FOREIGN。本脚本因此把目录写法归一成 glob：

* ``dir/``               -> ``dir/*``（note 提示已归一）；
* 已存在的 ``dir``        -> ``dir/*``（note 提示已归一）；
* 带通配符（``dir/*.py``）-> 原样使用；
* 不存在且无通配符的路径  -> 保留字面值 + **WARNING** 提示「若想指目录请写 ``dir/*``」，
  不静默猜测。

核验自己的提交请用**显式 sha**（``--commit <sha>``）：共享工作树里 ``HEAD`` 会被队友的
提交顶掉（2026-11-26 实测）。用 ``HEAD`` 时脚本会在 stderr 打一行提醒并解析出当前 sha。
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import os
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
DEFAULT_SCOPES = Path(__file__).resolve().parent / "commit_scopes.json"
UNCLASSIFIED = "unclassified"


class ScopeError(RuntimeError):
    """用法或环境问题（退出码 2），不是"发现外来路径"（退出码 1）。"""


# ---------------------------------------------------------------------------
# 纯函数：分组与判定（可离线单测，不依赖 git）
# ---------------------------------------------------------------------------


def load_scopes(path: Path = DEFAULT_SCOPES) -> dict:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise ScopeError("scope registry not found: %s" % path) from exc
    if "groups" not in payload:
        raise ScopeError("scope registry has no 'groups': %s" % path)
    return payload


def classify_path(path: str, groups: "OrderedDict[str, list[str]]") -> str:
    """返回该路径所属组名；未匹配任何组 -> ``unclassified``。

    按 ``groups`` 的书写顺序取第一个命中，所以分组顺序是有语义的（先具体后宽泛）。
    """

    normalized = path.replace("\\", "/").strip()
    for group, patterns in groups.items():
        for pattern in patterns:
            if fnmatch.fnmatch(normalized, pattern):
                return group
    return UNCLASSIFIED


def classify_paths(paths: list[str], groups) -> OrderedDict:
    """逐路径分类，返回 {path: group}（保持输入顺序）。"""

    return OrderedDict(
        (path.replace("\\", "/").strip(), classify_path(path, groups)) for path in paths
    )


_WILDCARD_CHARS = ("*", "?", "[")


def normalize_allow_pattern(
    pattern: str,
    *,
    repo: Path = REPO,
    notes: list[tuple[str, str]] | None = None,
) -> str:
    """把「目录写法」归一成 fnmatch 能匹配子路径的 glob。

    这条规则的存在理由（WP2 实测踩到）：``--allow some/dir/`` 用 fnmatch 只匹配字符串
    ``some/dir/`` 本身，**不会**匹配 ``some/dir/x.csv``，于是自家路径全被报 FOREIGN。
    一次误报就足以让人以为提交越界，所以：

    * 带通配符 -> 原样返回；
    * 以 ``/`` 结尾 -> 补 ``*``（``dir/`` -> ``dir/*``），并记一条 note；
    * 无通配符且**在仓库里是已存在的目录** -> 补 ``/*``，并记一条 note；
    * 无通配符、不是目录、也不存在 -> 保留字面值并记一条 WARNING（提示写 ``dir/*``），
      不静默"帮你猜"，也不改写用户的输入。
    """

    text = pattern.replace("\\", "/").strip()
    if any(marker in text for marker in _WILDCARD_CHARS):
        return text
    if text.endswith("/"):
        normalized = text + "*"
        if notes is not None:
            notes.append(("note", "directory prefix %r normalised to %r" % (text, normalized)))
        return normalized
    candidate = repo / text
    if candidate.is_dir():
        normalized = text + "/*"
        if notes is not None:
            notes.append(("note", "existing directory %r normalised to %r" % (text, normalized)))
        return normalized
    if not candidate.exists() and notes is not None:
        notes.append(("WARNING",
                      "allow pattern %r has no wildcard, is not an existing path in the repo, "
                      "and matches paths literally only; if it is meant as a directory prefix "
                      "write %r" % (text, text + "/*")))
    return text


def resolve_allowed(specs: list[str], groups,
                    notes: list[tuple[str, str]] | None = None) -> tuple[set[str], list[str]]:
    """把 ``--allow`` 说明解析成 (允许的组集合, 允许的字面前缀)。

    支持三种写法（都在一个 spec 内用逗号续写）：

    * ``group=wp3,shared_docs`` —— 引用 ``commit_scopes.json`` 里的组；组名拼错直接报错，
      避免"以为放行了、其实没放行"；
    * ``wp3=outputs/.../wp3_*,scripts/production/wp3/*`` —— 就地定义命名组（t16 里的示例写法），
      名字只用于人读，语义等同字面前缀；
    * ``outputs/.../wp3_*`` —— 纯字面前缀/glob。

    目录写法一律经 :func:`normalize_allow_pattern`：``dir/`` 与已存在的 ``dir`` 都会被
    归一成 ``dir/*``（WP2 曾写 ``dir/`` 导致自家路径全报 FOREIGN）。
    """

    allowed_groups: set[str] = set()
    allowed_patterns: list[str] = []
    for spec in specs:
        items = [item.strip() for item in spec.split(",") if item.strip()]
        if not items:
            continue
        first = items[0]
        if first.startswith("group="):
            # group=NAME[,NAME...]：整串都是组名
            for name in [first[len("group="):].strip()] + items[1:]:
                if name not in groups:
                    raise ScopeError("unknown scope group %r (known: %s)"
                                     % (name, ", ".join(groups)))
                allowed_groups.add(name)
        elif "=" in first:
            # NAME=prefix[,prefix...]：就地命名组，后面各项都是前缀
            _, first_prefix = first.split("=", 1)
            for pattern in [first_prefix.strip()] + items[1:]:
                allowed_patterns.append(normalize_allow_pattern(pattern, notes=notes))
        else:
            for pattern in items:
                allowed_patterns.append(normalize_allow_pattern(pattern, notes=notes))
    return allowed_groups, allowed_patterns


def judge(paths: list[str], groups, allowed_groups: set[str],
          allowed_patterns: list[str]) -> dict:
    """判定一组路径，返回计数与 allowed/foreign 明细（纯函数，供 CLI 与测试共用）。"""

    classified = classify_paths(paths, groups)
    allowed: list[tuple[str, str]] = []
    foreign: list[tuple[str, str]] = []
    for path, group in classified.items():
        is_allowed = group in allowed_groups if group != UNCLASSIFIED else False
        if not is_allowed and allowed_patterns:
            is_allowed = any(fnmatch.fnmatch(path, pattern) for pattern in allowed_patterns)
        (allowed if is_allowed else foreign).append((path, group))
    counts: dict[str, int] = {}
    for group in classified.values():
        counts[group] = counts.get(group, 0) + 1
    return OrderedDict([
        ("total", len(classified)),
        ("allowed", allowed),
        ("foreign", foreign),
        ("counts", dict(sorted(counts.items()))),
        ("clean", not foreign),
    ])


# ---------------------------------------------------------------------------
# git 只读查询
# ---------------------------------------------------------------------------


def _run_git(args: list[str]) -> str:
    try:
        completed = subprocess.run(
            ["git", *args], cwd=REPO, capture_output=True, text=True, encoding="utf-8",
        )
    except FileNotFoundError as exc:
        raise ScopeError("git not available") from exc
    if completed.returncode != 0:
        raise ScopeError("git %s failed: %s" % (" ".join(args), completed.stderr.strip()))
    return completed.stdout


def staged_paths() -> list[str]:
    return [line for line in _run_git(["diff", "--cached", "--name-only", "--no-renames"]).splitlines()
            if line.strip()]


def commit_paths(sha: str) -> tuple[list[str], bool]:
    """返回 (paths, is_merge)。合并提交没有 name-only 差异，调用方要显式处理。"""

    parents = [line for line in _run_git(["rev-list", "--parents", "-n", "1", sha]).split()]
    is_merge = len(parents) > 2
    output = _run_git(["show", "--name-only", "--format=", "--no-renames", sha])
    paths = [line for line in output.splitlines() if line.strip()]
    return paths, is_merge


def resolve_sha(ref: str) -> str:
    """把 ref 解析成完整 sha（用于提示与留证）。"""

    return _run_git(["rev-parse", ref]).strip()


def warn_if_head(ref: str) -> str | None:
    """``--commit HEAD`` 在并发工作树里是**会漂**的：HEAD 可能已被别人的提交顶掉。

    Lead 2026-11-26 约定：核验自己的提交一律用显式 sha。这里把约定做成工具级提醒，
    写到 stderr（不污染 stdout 的机器可读输出），返回解析到的 sha 供调用方复用。
    """

    if ref.strip().upper() != "HEAD":
        return None
    sha = resolve_sha("HEAD")
    print("WARNING: '--commit HEAD' is racy in a shared working tree (HEAD moves when a "
          "teammate commits); prefer an explicit sha. HEAD now resolves to %s" % sha,
          file=sys.stderr)
    return sha


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _emit_json(payload: dict) -> None:
    """控制台 JSON 用 ASCII 转义，Windows GBK 终端不会乱码（文件仍写 UTF-8）。"""

    print(json.dumps(payload, ensure_ascii=True, indent=2))


def _ascii_safe_streams() -> None:
    """把控制台流设成 errors=replace，避免非 ASCII 数据直接抛 UnicodeEncodeError。"""

    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(errors="replace")
            except (ValueError, OSError):  # pragma: no cover - 极端环境下忽略
                pass


def _print_report(label: str, result: dict, *, as_json: bool) -> None:
    if as_json:
        _emit_json(OrderedDict([
            ("mode", label),
            ("total", result["total"]),
            ("counts", result["counts"]),
            ("clean", result["clean"]),
            ("allowed", [path for path, _ in result["allowed"]]),
            ("foreign", [{"path": path, "group": group} for path, group in result["foreign"]]),
        ]))
        return
    print("%s: %d paths (%s)" % (
        label, result["total"],
        ", ".join("%s=%d" % (group, count) for group, count in result["counts"].items()) or "empty",
    ))
    for path, group in result["allowed"]:
        print("  ALLOWED  [%s] %s" % (group, path))
    for path, group in result["foreign"]:
        print("  FOREIGN  [%s] %s" % (group, path))
    print("VERDICT: %s" % ("CLEAN (no foreign paths)" if result["clean"]
                           else "FOREIGN=%d (paths outside the declared scope)" % len(result["foreign"])))


def self_audit(scopes: dict, *, as_json: bool = False) -> int:
    """把登记的事故重新算一遍：计数与外来清单必须逐条复现。"""

    groups = OrderedDict(scopes["groups"])
    incidents = scopes.get("incidents") or []
    if not incidents:
        raise ScopeError("scope registry has no 'incidents' to audit")
    failures: list[str] = []
    records = []
    for incident in incidents:
        sha = incident["commit"]
        paths, is_merge = commit_paths(sha)
        if is_merge:
            failures.append("%s: merge commit has no name-only paths" % sha)
            continue
        allowed_groups = set(incident["allowed_groups"])
        result = judge(paths, groups, allowed_groups, [])
        expected_counts = incident.get("counts") or {}
        actual_counts = {group: count for group, count in result["counts"].items()}
        ok = True
        if result["total"] != incident["total"]:
            ok = False
            failures.append("%s: total %d != pinned %d" % (sha, result["total"], incident["total"]))
        if actual_counts != dict(sorted(expected_counts.items())):
            ok = False
            failures.append("%s: counts %s != pinned %s" % (sha, actual_counts, expected_counts))
        foreign_now = [path for path, _ in result["foreign"]]
        if sorted(foreign_now) != sorted(incident.get("foreign_paths") or []):
            ok = False
            failures.append("%s: foreign path list differs from the pinned list" % sha)
        records.append(OrderedDict([
            ("commit", sha),
            ("subject", incident.get("subject")),
            ("total", result["total"]),
            ("counts", actual_counts),
            ("foreign", len(result["foreign"])),
            ("record", incident.get("record")),
            ("match", ok),
        ]))
    if as_json:
        _emit_json(OrderedDict([("incidents", records), ("failures", failures)]))
    else:
        for record in records:
            print("%s %s  total=%d %s foreign=%d" % (
                "PASS" if record["match"] else "FAIL", record["commit"], record["total"],
                record["counts"], record["foreign"]))
        for failure in failures:
            print("FAILURE %s" % failure)
        print("VERDICT: %s" % ("PASS (ledger recomputes)" if not failures else "FAIL"))
    return 0 if not failures else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staged", action="store_true",
                        help="check the index (run this right before committing)")
    parser.add_argument("--commit", metavar="SHA", help="audit one existing commit")
    parser.add_argument("--allow", action="append", default=[],
                        metavar="SPEC", help="group=<name>[,<name>] or literal glob; repeatable")
    parser.add_argument("--scopes", default=str(DEFAULT_SCOPES), help="scope registry JSON")
    parser.add_argument("--list-groups", action="store_true", help="print the whitelist groups")
    parser.add_argument("--self-audit", action="store_true", help="recompute the pinned incidents")
    parser.add_argument("--json", action="store_true", help="machine-readable output")
    args = parser.parse_args(argv)
    _ascii_safe_streams()

    try:
        scopes = load_scopes(Path(args.scopes))
        groups = OrderedDict(scopes["groups"])
        if args.list_groups:
            for group, patterns in groups.items():
                print("%s: %s" % (group, ", ".join(patterns)))
            print("allow spec: group=NAME[,NAME] | NAME=prefix1,prefix2 | PATH_GLOB")
            print("directory rule: write 'dir/*'; 'dir/' and an existing 'dir' are normalised "
                  "to 'dir/*' (fnmatch alone would not match sub-paths)")
            return 0
        if args.self_audit:
            return self_audit(scopes, as_json=args.json)
        if bool(args.staged) == bool(args.commit):
            raise ScopeError("exactly one of --staged / --commit is required")
        if not args.allow:
            raise ScopeError("at least one --allow SPEC is required (use --list-groups to see groups)")

        allow_notes: list[tuple[str, str]] = []
        allowed_groups, allowed_patterns = resolve_allowed(args.allow, groups, notes=allow_notes)
        for level, message in allow_notes:
            print("%s: %s" % (level, message), file=sys.stderr)
        if args.staged:
            paths = staged_paths()
            if not paths:
                print("staged: 0 paths (index is empty)")
                print("VERDICT: CLEAN (no foreign paths)")
                return 0
            result = judge(paths, groups, allowed_groups, allowed_patterns)
            _print_report("staged", result, as_json=args.json)
            _hint_scope_registry(args.scopes, result)
            return 0 if result["clean"] else 1

        paths, is_merge = commit_paths(args.commit)
        if is_merge:
            print("commit %s is a merge commit: no name-only diff (merge_commit_no_paths)"
                  % args.commit)
            return 2
        resolved = warn_if_head(args.commit)
        result = judge(paths, groups, allowed_groups, allowed_patterns)
        _print_report("commit %s" % (resolved or args.commit), result, as_json=args.json)
        _hint_scope_registry(args.scopes, result)
        return 0 if result["clean"] else 1
    except ScopeError as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        return 2


def _hint_scope_registry(scopes_path: str, result: dict) -> None:
    """改动白名单注册表本身时给出可执行提示，避免「单组自证」看到假 FOREIGN。

    `commit_scopes.json` 属 `config_shared` 组（共享配置语义）。一个只声明自己业务组的
    提交若同时改了注册表，会被如实报 FOREIGN —— 那是对的（fail-closed），但容易误读。
    这里在 stderr 明确说要补 `group=config_shared`，把「假 FOREIGN」变成可执行的下一步。
    """

    registry = os.path.relpath(scopes_path, REPO).replace("\\", "/")
    if any(path == registry for path, _ in result["foreign"]):
        print("HINT: this change touches the scope registry (%s); add "
              "--allow group=config_shared to self-check it cleanly." % registry,
              file=sys.stderr)


if __name__ == "__main__":
    raise SystemExit(main())
