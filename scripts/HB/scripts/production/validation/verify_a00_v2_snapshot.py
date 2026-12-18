# -*- coding: utf-8 -*-
"""WP0-A 自检：72 源快照 + 冻结后被写文件账本，是否还站得住。

这一个命令回答五个问题，任何一项不达标就非零退出：
1. **快照还在不在**：`SHA256SUMS_source.txt` 的 72 行逐条重算，必须 72 OK / 0 FAILED；
   `source_manifest.csv` 的 72 行 `sha_match` 必须全为 MATCH。
2. **入库的字节对不对**：`git cat-file -p HEAD:<快照路径>` 的 sha256 必须等于记录的
   `snapshot_sha256`（72/72）。这条防的是换行符归一化把证据改掉——
   工作树哈希对得上、提交的 blob 对不上，克隆后 `sha256sum -c` 就会失败。
3. **账本还准不准**：`HISTORICAL_REWRITE_LEDGER.csv` 每行记的 `current_sha256`
   必须等于现场字节。不等 = **冻结后又被写了一次**（账本要更新，风险要上报）。
4. **claim pin 记录对不对**：`CLAIM_PIN_STATUS.csv` 每行的 `current_sha256`
   必须等于现场字节；仓外/伪引用行跳过。
5. **参考基线之后有没有再被写**（t12）：`historical_reconciliation/post_drift_reference/`
   保存了 2026-11-26 那 20 个文件的现状字节（**不是冻结前字节**，见其 README 的
   `NO_PRE_FREEZE_BYTES`）。`work/` 现状与它逐文件比对，差异列入
   `drifted_since_reference`，与第 3 项的 `rewritten_again` 并列。

设计要点：本命令**不修**任何东西，也不判"主张对不对"——它只证明
"我们记下的字节，就是现在盘上的字节"。所以它可以反复跑，且答案会随工作树变化。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/verify_a00_v2_snapshot.py
    ... --json <path>      # 另外落一份机器可读报告
"""
import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timezone

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
SNAP = os.path.join(REPO, "evidence", "source_snapshots", "snapshot_20261124")
HIST = os.path.join(SNAP, "historical_reconciliation")
SUMS = os.path.join(SNAP, "SHA256SUMS_source.txt")
MANIFEST = os.path.join(SNAP, "source_manifest.csv")
LEDGER = os.path.join(HIST, "HISTORICAL_REWRITE_LEDGER.csv")
PINS = os.path.join(HIST, "CLAIM_PIN_STATUS.csv")
POST_DRIFT = os.path.join(HIST, "post_drift_reference")
POST_DRIFT_FILES = os.path.join(POST_DRIFT, "files")
POST_DRIFT_SUMS = os.path.join(POST_DRIFT, "SHA256SUMS")
POST_DRIFT_README = os.path.join(POST_DRIFT, "README.md")
POST_DRIFT_MARKER = "NO_PRE_FREEZE_BYTES"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_sums():
    ok = bad = miss = 0
    problems = []
    with open(SUMS, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                problems.append("MALFORMED: " + line)
                bad += 1
                continue
            want, rel = parts[0].lower(), parts[1].strip()
            path = os.path.join(SNAP, rel)
            if not os.path.exists(path):
                miss += 1
                problems.append("MISSING: " + rel)
                continue
            got = sha256(path)
            if got == want:
                ok += 1
            else:
                bad += 1
                problems.append("SHA_MISMATCH: %s want=%s got=%s" % (rel, want[:16], got[:16]))
    return {"lines_ok": ok, "bad": bad, "missing": miss, "problems": problems,
            "pass": (ok == 72 and bad == 0 and miss == 0)}


def check_manifest():
    rows = list(csv.DictReader(open(MANIFEST, encoding="utf-8")))
    match = sum(1 for r in rows if r["sha_match"] == "MATCH")
    return {"rows": len(rows), "sha_match": match,
            "non_match": [r["position_id"] + ":" + r["sha_match"]
                          for r in rows if r["sha_match"] != "MATCH"],
            "pass": (len(rows) == 72 and match == 72)}


def check_ledger():
    if not os.path.exists(LEDGER):
        return {"pass": False, "rows": 0, "problems": ["ledger missing: " + LEDGER]}
    rows = list(csv.DictReader(open(LEDGER, encoding="utf-8")))
    stable, drift, gone = [], [], []
    for r in rows:
        path = os.path.join(REPO, r["rel_path"].replace("/", os.sep))
        if not os.path.exists(path):
            gone.append(r["basename"])
            continue
        if sha256(path) == r["current_sha256"]:
            stable.append(r["basename"])
        else:
            drift.append(r["basename"])
    return {"rows": len(rows), "stable": len(stable), "rewritten_again": drift,
            "vanished": gone,
            "pass": (len(rows) == 20 and not drift and not gone)}


def check_pins():
    if not os.path.exists(PINS):
        return {"pass": False, "rows": 0, "problems": ["claim pin status missing"]}
    rows = list(csv.DictReader(open(PINS, encoding="utf-8")))
    stable = drift = skipped = 0
    drift_rows = []
    for r in rows:
        raw = r["cited_file"]
        if ":" in raw.split("/")[0] or "/" not in raw or not r["current_sha256"]:
            skipped += 1
            continue
        path = os.path.join(REPO, raw.replace("/", os.sep))
        if not os.path.exists(path):
            drift += 1
            drift_rows.append("GONE " + raw)
            continue
        if sha256(path) == r["current_sha256"]:
            stable += 1
        else:
            drift += 1
            drift_rows.append("CHANGED " + raw)
    return {"rows": len(rows), "stable": stable, "skipped_external_or_pseudo": skipped,
            "changed": drift_rows, "pass": (len(rows) == 51 and drift == 0)}


def check_post_drift_reference():
    """t12：参考基线之后，`work/` 里那 20 个文件有没有**再被写**。

    这条检查回答的是"之后有没有再被写"，**不是**"冻结前字节被找回来了"：
    `post_drift_reference/files/` 存的是 2026-11-26 的现状字节（账本
    `current_sha256` 那一版），其 `README.md` 顶部明写 `NO_PRE_FREEZE_BYTES`。

    三种失败必须区分开，不能合并成一句：
    * 参考目录/`SHA256SUMS` 缺失 —— **没有基线**（不等于没有漂移）；
    * `SHA256SUMS` 与 `files/` 不符 —— 基线自身被改过；
    * `work/` 现状与 `files/` 不符 —— **基线之后又被写了**，列入
      `drifted_since_reference`，与 `check_ledger()` 的 `rewritten_again` 并列。
    """
    empty = {"reference_files": 0, "sums_ok": 0, "sums_bad": 0,
             "reference_matches_ledger": 0,
             "readme_has_no_pre_freeze_bytes": False,
             "compared_against_work": 0,
             "drifted_since_reference": [], "vanished_from_work": []}
    if not os.path.isdir(POST_DRIFT):
        out = dict(empty)
        out["reason"] = "post_drift_reference missing: " + POST_DRIFT
        out["pass"] = False
        return out
    if not os.path.exists(POST_DRIFT_SUMS):
        out = dict(empty)
        out["reason"] = "SHA256SUMS missing: " + POST_DRIFT_SUMS
        out["pass"] = False
        return out

    ok = bad = 0
    problems = []
    declared = {}
    with open(POST_DRIFT_SUMS, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                bad += 1
                problems.append("MALFORMED: " + line)
                continue
            want, rel = parts[0].lower(), parts[1].strip()
            path = os.path.join(POST_DRIFT, rel.replace("/", os.sep))
            if not os.path.exists(path):
                bad += 1
                problems.append("MISSING: " + rel)
                continue
            got = sha256(path)
            if got == want:
                ok += 1
                declared[os.path.basename(rel)] = want
            else:
                bad += 1
                problems.append("SHA_MISMATCH: " + rel)

    marker = False
    if os.path.exists(POST_DRIFT_README):
        with open(POST_DRIFT_README, encoding="utf-8", errors="replace") as f:
            marker = POST_DRIFT_MARKER in f.read()

    ledger_rows = (list(csv.DictReader(open(LEDGER, encoding="utf-8")))
                   if os.path.exists(LEDGER) else [])
    locked = sum(1 for r in ledger_rows
                 if declared.get(r["basename"]) == r["current_sha256"])
    drift, gone = [], []
    for r in ledger_rows:
        name = r["basename"]
        ref = os.path.join(POST_DRIFT_FILES, name)
        cur = os.path.join(REPO, r["rel_path"].replace("/", os.sep))
        if not os.path.exists(cur):
            gone.append(name)
            continue
        if not os.path.exists(ref):
            drift.append(name + " (reference copy missing)")
            continue
        if sha256(cur) != sha256(ref):
            drift.append(name)
    return {
        "reference_files": len(declared),
        "sums_ok": ok, "sums_bad": bad, "sums_problems": problems[:6],
        "reference_matches_ledger": locked,
        "readme_has_no_pre_freeze_bytes": marker,
        "compared_against_work": len(ledger_rows),
        "drifted_since_reference": drift,
        "vanished_from_work": gone,
        "pass": (ok == 20 and bad == 0 and locked == 20 and marker
                 and not drift and not gone and len(ledger_rows) == 20),
    }


def require_git():
    import subprocess
    try:
        r = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=REPO,
                           capture_output=True)   # bytes：仓库路径含中文，别让 gbk 解码炸掉
        return (r.returncode == 0, r.stdout.decode("utf-8", "replace").strip())
    except OSError:
        return (False, "")


def check_committed_blobs():
    """入库的字节必须等于记录的字节。

    这条检查是 2026-11-26 实测缺陷的守卫：`.gitattributes` 的 `* text=auto eol=lf`
    会把 ORCA 日志的 CRLF 改写成 LF，于是**工作树哈希对得上、提交的 blob 对不上**，
    克隆到新机器后 `sha256sum -c` 会有 15/72 失败。`evidence/** -text` 修好之后，
    本检查必须恒为 72/72。
    """
    import subprocess
    ok, top = require_git()
    if not ok:
        return {"pass": False, "reason": "not a git work tree", "checked": 0}
    rows = list(csv.DictReader(open(MANIFEST, encoding="utf-8")))
    same = diff = 0
    bad = []
    for r in rows:
        rel = r["snapshot_relative_path"].replace("\\", "/")
        want = r["snapshot_sha256"]
        got = subprocess.run(["git", "cat-file", "-p", "HEAD:" + rel], cwd=REPO,
                             capture_output=True)
        if got.returncode != 0:
            diff += 1
            bad.append("NOT_IN_HEAD " + rel)
            continue
        h = hashlib.sha256(got.stdout).hexdigest()
        if h == want:
            same += 1
        else:
            diff += 1
            bad.append("BLOB_REWRITTEN " + os.path.basename(rel) + " " + h[:16])
    return {"checked": len(rows), "blob_matches_pin": same, "blob_differs": diff,
            "problems": bad[:8],
            "pass": (len(rows) == 72 and same == 72 and diff == 0)}


def main():
    report = {
        "schema": "wp0a_snapshot_ledger_verify/v1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "repo": REPO,
        "checks": {
            "snapshot_sums_72": check_sums(),
            "snapshot_manifest_72": check_manifest(),
            "committed_snapshot_blobs_72": check_committed_blobs(),
            "historical_ledger_stability": check_ledger(),
            "claim_pin_record_stability": check_pins(),
            "post_drift_reference_drift": check_post_drift_reference(),
        },
    }
    ok = all(v["pass"] for v in report["checks"].values())
    report["VERDICT"] = "PASS" if ok else "FAIL"
    report["reading"] = ("PASS = 72 源快照逐字节仍在 + 账本记的字节未被再次改动 + "
                         "work/ 与 post_drift_reference 基线一致；"
                         "FAIL 表示有人又写了 work/evidence18…（须更新账本并上报）"
                         "或 post_drift_reference 基线缺失/被改")

    print("=" * 66)
    for k, v in report["checks"].items():
        print("%-34s %s" % (k, "PASS" if v["pass"] else "FAIL"))
        for key, val in v.items():
            if key == "pass":
                continue
            if isinstance(val, list) and val:
                print("    %-24s %s" % (key, val[:6]))
            elif not isinstance(val, list):
                print("    %-24s %s" % (key, val))
    print("=" * 66)
    print("VERDICT:", report["VERDICT"])

    if "--json" in sys.argv:
        out = sys.argv[sys.argv.index("--json") + 1]
        with open(out, "w", encoding="utf-8") as f:
            json.dump(report, f, ensure_ascii=False, indent=2)
        print("wrote:", out)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
