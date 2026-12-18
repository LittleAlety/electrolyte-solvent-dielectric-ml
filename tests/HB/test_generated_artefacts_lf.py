# -*- coding: utf-8 -*-
"""仓库级文本产物回归：**生成物一律 LF，字节 pin 的证据目录例外**。

背景（Lead 2026-11-26 第三次发现同类问题）：CRLF 已经踩过三次——
t2 的 72 个源文件（blob 被归一化成 LF）、WP3 pilot 的 `start.xyz`、wp3f 的 CSV/JSON。
`.gitattributes` 是 `* text=auto eol=lf`，所以工作树里的 CRLF 与 git blob 的 LF
会让下游对文件做 sha256 永远对不上；而 `git status` 又因为归一化而看不到差异。

**优先级（Lead 2026-11-26 裁决）**：生成文本默认 LF；**字节 pin 的证据目录例外**，
用 `.gitattributes` 的 `-text` + 本文件的白名单。例外不能靠"顺手加一条 -text"：
白名单与 `.gitattributes` 必须**双向一致**，任一侧单独变化即 FAIL。

规则（同时写进 docs/65_repo_layout.md §3.2）：
1. 生成的文本产物一律 LF；
2. `--check`/`--verify` 必须**逐字节**，给行号、非 0 退出，不允许人工忽略字段；
3. 易变字段（时间戳）用 `SOURCE_DATE_EPOCH` 或代码内占位符排除；
4. 生成物**不得写裸 float repr**，必须固定精度格式化（跨解释器 1 ULP 差异会被固定精度吸收）；
5. 「复算用生成时的解释器」只作兜底；
6. `-text` 例外目录必须同时出现在白名单里，且白名单条目必须有对应 `-text` 规则。

历史债：`outputs/` 下有 291 个文本产物**工作树**是 CRLF，但 **git blob 全是 LF**
（干净克隆不受影响，只是本地字节与克隆不同）；另有 37 个 CRLF blob **只在字节 pin 的 `-text`
目录内**（那是被 pin 的原始字节，豁免口径必须写出来，否则 `grep -c i/crlf` 会得到 37）。它们登记在
`scripts/production/validation/lf_legacy_debt.txt`，测试按「只许缩小」的口径盯住：
新生成物不得再新增 CRLF，盘点到旧债时不再报警。

本测试只做只读断言，不修改任何被检产物。
"""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PRODUCTION = REPO / "outputs" / "physics_completion" / "production"
VENV_PY = REPO / ".venv" / "Scripts" / "python.exe"
GITATTRIBUTES = REPO / ".gitattributes"
LF_DEBT = REPO / "scripts" / "production" / "validation" / "lf_legacy_debt.txt"

#: LF 白名单（= 字节 pin 的证据目录，基底路径，不带通配符）。
#: 必须与 `.gitattributes` 里 `outputs/** -text` 的规则**双向一致**（见下方交叉测试）。
LF_EXEMPT_DIRS = (
    "outputs/physics_completion/production/wp3_pilot_v1",
    "outputs/physics_completion/li_coordination",
)

WP3_ARTEFACTS = (
    PRODUCTION / "wp3_manifest_v1.json",
    PRODUCTION / "wp3_manifest_v1.md",
    PRODUCTION / "wp3_status_audit_v1.json",
    PRODUCTION / "wp3_status_audit_v1.md",
    PRODUCTION / "wp3_authorization_v1.json",
    PRODUCTION / "wp3_authorization_v1.md",
)

MANIFEST_BUILDER = REPO / "scripts" / "production" / "wp3" / "build_wp3_manifest_v1.py"
WP3F_BUILDER = REPO / "scripts" / "production" / "validation" / "build_wp3f_geometry_backfill.py"


def _load_manifest_builder():
    spec = importlib.util.spec_from_file_location("wp3_manifest_builder", MANIFEST_BUILDER)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _canonical_python() -> str:
    return str(VENV_PY) if VENV_PY.is_file() else "python"


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True,
                          encoding="utf-8", errors="replace").stdout


def _gitattributes_outputs_minus_text() -> set[str]:
    """`.gitattributes` 里 `outputs/** -text` 规则的基底目录集合。"""

    bases: set[str] = set()
    for line in GITATTRIBUTES.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#") or not stripped.startswith("outputs/"):
            continue
        parts = stripped.split()
        if len(parts) < 2 or parts[1] != "-text":
            continue
        bases.add(parts[0].rstrip("/").removesuffix("**").rstrip("/").removesuffix("*").rstrip("/"))
    return bases


def _eol_rows() -> list[tuple[str, str, str, str]]:
    """[(index_state, worktree_state, attr, path)]，来自 `git ls-files --eol -- outputs/`。"""

    rows = []
    for line in _git("ls-files", "--eol", "--", "outputs/").splitlines():
        if "\t" not in line:
            continue
        meta, path = line.split("\t", 1)
        parts = meta.split()
        if len(parts) < 2:
            continue
        rows.append((parts[0], parts[1], " ".join(parts[2:]), path))
    return rows


def _is_exempt(path: str) -> bool:
    return any(path == base or path.startswith(base + "/") for base in LF_EXEMPT_DIRS)


# ---------------------------------------------------------------------------
# 白名单 ↔ .gitattributes 双向一致（任一侧单独变化即 FAIL）
# ---------------------------------------------------------------------------


def test_lf_whitelist_matches_gitattributes_bidirectional() -> None:
    git_side = _gitattributes_outputs_minus_text()
    whitelist = set(LF_EXEMPT_DIRS)
    missing_in_whitelist = sorted(git_side - whitelist)
    missing_in_gitattributes = sorted(whitelist - git_side)
    assert not missing_in_whitelist, (
        ".gitattributes 里这些 outputs/** -text 规则不在 LF 白名单里（不得静默豁免）：%s"
        % missing_in_whitelist)
    assert not missing_in_gitattributes, (
        "LF 白名单里这些目录在 .gitattributes 中没有 -text 规则（白名单不得凭空豁免）：%s"
        % missing_in_gitattributes)


def test_each_lf_exempt_dir_has_tracked_files() -> None:
    tracked = _git("ls-files", "--", "outputs/").splitlines()
    for base in LF_EXEMPT_DIRS:
        assert any(path == base or path.startswith(base + "/") for path in tracked), (
            "LF 白名单里的目录在仓库里没有已跟踪文件：%s" % base)


# ---------------------------------------------------------------------------
# 规则 1：outputs 下的文本产物
#   (a) blob 必须是 LF（干净克隆的要求，当前应为 0 违例）
#   (b) 工作树 CRLF 只允许出现在历史债清单里（只许缩小）
# ---------------------------------------------------------------------------


def test_outputs_blobs_are_lf_outside_pinned_dirs() -> None:
    """blob 级（干净克隆契约）：**非 `-text` 目录内** blob CRLF 必须为 0。

    口径必须自带豁免：全仓 `i/crlf` 的总数**不是 0**——字节 pin 目录（`-text`）里
    本来就有 37 个 CRLF blob（那是被 pin 的原始字节）。所以这里断言的是
    「pinned 目录之外 = 0」，并在输出里同时报两个数，避免后来人用
    `git ls-files --eol | grep -c i/crlf` 拿到 37 就以为结论被证伪。
    """

    rows = _eol_rows()
    if not rows:
        pytest.skip("no tracked files under outputs/")
    pinned_crlf = [path for index_state, _, attr, path in rows
                   if "attr/-text" in attr and index_state == "i/crlf"]
    offenders = [path for index_state, _, attr, path in rows
                 if "attr/-text" not in attr and index_state == "i/crlf"]
    print("blob_crlf_outside_pinned=%d blob_crlf_pinned=%d tracked=%d"
          % (len(offenders), len(pinned_crlf), len(rows)))
    assert not offenders, (
        "outputs 下这些文件的 git blob 含 CRLF（干净克隆会拿到 CRLF，pin 会失效；"
        "pinned 目录内的 %d 个不算）：%s" % (len(pinned_crlf), offenders[:10]))


def test_outputs_worktree_crlf_is_only_known_legacy_debt() -> None:
    rows = _eol_rows()
    if not rows:
        pytest.skip("no tracked files under outputs/")
    # debt 表格式：added_month <TAB> path（首列是来源类别的代理，便于将来判断能否清）
    debt = set()
    for line in LF_DEBT.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("	")
        debt.add(parts[-1].strip())
    current = {path for _, worktree_state, attr, path in rows
               if "attr/-text" not in attr and worktree_state == "w/crlf"}
    new = sorted(current - debt)
    assert not new, (
        "新生成物不得再出现工作树 CRLF（若确属字节 pin 目录，请同时加 .gitattributes -text 与本文件白名单）；"
        "新增违例：%s" % new[:10])
    # 只许缩小：报告剩余债与已清条目，便于定期清理
    cleared = sorted(debt - current)
    print("legacy_debt_remaining=%d cleared=%d pinned_dirs=%d"
          % (len(current & debt), len(cleared), len(LF_EXEMPT_DIRS)))


# ---------------------------------------------------------------------------
# 规则 1（我方产物）：WP3 主线生成的文本必须是 LF
# ---------------------------------------------------------------------------


def test_wp3_generated_artefacts_contain_no_crlf() -> None:
    existing = [path for path in WP3_ARTEFACTS if path.is_file()]
    if not existing:
        pytest.skip("WP3 artefacts not generated in this checkout")
    offenders = [str(path.relative_to(REPO)) for path in existing if b"\r\n" in path.read_bytes()]
    assert not offenders, "生成的文本产物必须是 LF，以下文件含 CRLF：%s" % offenders


# ---------------------------------------------------------------------------
# 规则 2/3：逐字节复算 + 篡改必红 + 易变字段占位符
# ---------------------------------------------------------------------------


def test_verify_bytes_flags_tamper_and_crlf() -> None:
    builder = _load_manifest_builder()
    expected = b'{\n  "schema": "x",\n  "value": 1\n}\n'
    assert builder.verify_bytes(expected, expected) == []
    tampered = expected.replace(b'"value": 1', b'"value": 2')
    problems = builder.verify_bytes(expected, tampered)
    assert problems and "differ" in problems[0] and "line 3" in problems[0]
    crlf = expected.replace(b"\n", b"\r\n")
    assert any("CRLF" in problem for problem in builder.verify_bytes(expected, crlf))


def test_manifest_verify_is_green_with_the_canonical_interpreter() -> None:
    if not MANIFEST_BUILDER.is_file():
        pytest.skip("manifest builder missing")
    completed = subprocess.run(
        [_canonical_python(), "-B", str(MANIFEST_BUILDER), "--verify"],
        cwd=REPO, capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "byte_identical           PASS" in completed.stdout
    assert "file_lines_crlf=0" in completed.stdout


# ---------------------------------------------------------------------------
# 规则 4：跨解释器可复算（不得依赖某个解释器的 float repr）
# ---------------------------------------------------------------------------


def test_manifest_verify_is_green_under_both_interpreters() -> None:
    if not MANIFEST_BUILDER.is_file():
        pytest.skip("manifest builder missing")
    interpreters = ([str(VENV_PY)] if VENV_PY.is_file() else []) + [sys.executable]
    for interpreter in dict.fromkeys(interpreters):
        completed = subprocess.run(
            [interpreter, "-B", str(MANIFEST_BUILDER), "--verify"],
            cwd=REPO, capture_output=True, text=True, encoding="utf-8", errors="replace",
        )
        assert completed.returncode == 0, (
            "%s failed:\n%s%s" % (interpreter, completed.stdout, completed.stderr))
        assert "byte_identical           PASS" in completed.stdout


# ---------------------------------------------------------------------------
# wp3f 的 --check 是同一规则的另一个实例：只读跑一次，必须绿
# （owner = wp0-evidence；这里只当消费者，不写它的产物）
# ---------------------------------------------------------------------------


def test_wp3f_check_is_green_read_only() -> None:
    if not WP3F_BUILDER.is_file() or not VENV_PY.is_file():
        pytest.skip("wp3f builder or canonical interpreter missing")
    completed = subprocess.run(
        [str(VENV_PY), "-B", str(WP3F_BUILDER), "--check"],
        cwd=REPO, capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "CHECK OK" in completed.stdout
