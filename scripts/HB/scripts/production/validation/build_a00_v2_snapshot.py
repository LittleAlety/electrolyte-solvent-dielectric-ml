# -*- coding: utf-8 -*-
"""A00-v2 第 8/9 项：72 个源文件的不可变快照 + 历史版本对账。

依据 owner 裁决 2026-11-24：「72 个源文件全部进入版本控制，建立专用不可变证据目录。」
「不能直接把现在的文件复制进去然后宣布历史证据恢复。」

## 口径（本版已修正三处首版错误）
1. **源 = 矩阵的 `source_path` 列**，不是注册表的 `source_file`（那是派生矩阵自身）。
2. **pin = 矩阵的 per-position `source_sha256`**（72 个不同值），
   不是注册表的 `source_sha256`（72 行都是矩阵文件自身的哈希，唯一值数 = 1）。
3. **根按 `../` 前缀判定**：`../` 开头 = parent_root（13 个），否则 repo_root（59 个）。
   不能用 `os.path.join` 解析后看存在性，那会把父目录路径算成 repo 内。
4. **查找失败必须报错**，不得静默回退（首版因此把矩阵复制了 36 次，伪造出 36 个 MATCH）。
"""
import csv
import hashlib
import json
import os
import shutil
import sys
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
PARENT = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB"
OUT = os.path.join(REPO, "evidence", "source_snapshots", "snapshot_20261124")
RAW = os.path.join(OUT, "raw")
A00V13 = os.path.join(REPO, "outputs", "physics_completion_v2", "a00_v1_3")
MATRIX = os.path.join(REPO, "work", "evidence18_strict_closure_20261116_codex", "EVIDENCE_MATRIX_18x4.csv")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve(src):
    """`../` 开头 = 父目录根；否则仓库根。返回 (绝对路径, 根名)。"""
    s = src.replace("\\", "/").strip()
    if s.startswith("../"):
        return os.path.normpath(os.path.join(PARENT, s[3:])), "parent_root"
    return os.path.normpath(os.path.join(REPO, s)), "repo_root"


def safe_name(pid):
    return pid.replace("|", "__").replace("/", "_")


def main():
    reg = list(csv.DictReader(open(os.path.join(A00V13, "core18_v2_state_registry.csv"),
                                  encoding="utf-8-sig")))
    mx = list(csv.DictReader(open(MATRIX, encoding="utf-8-sig")))

    # 以矩阵为唯一源口径。矩阵的位置键与注册表**不一致**（已实测）：
    #   主集 M 态：矩阵用 `C0x|M_tzvpd`，注册表用 `C0x|M`
    #   扩展分子：矩阵用分子名 `FEC|M`，注册表用 mol_id `C06|M`
    # 因此建立多重索引，按 (mol_id,state) / (name,state) / 矩阵原键 三种方式查找。
    src_map = {}
    for m in mx:
        pid = (m.get("position_id") or "").strip()
        sp = (m.get("source_path") or "").strip()
        sh = (m.get("source_sha256") or "").strip()
        if not pid or not sp:
            continue
        src_map[pid] = (sp, sh)
        if "|" in pid:
            left, st = pid.split("|", 1)
            # 矩阵主集 M 态键是 M_tzvpd，补一个别名
            st_alias = st
            if st == "M_tzvpd":
                st_alias = "M"
            src_map.setdefault("%s|%s" % (left, st_alias), (sp, sh))

    # 注册表给的 mol_id/name 也补进映射，覆盖扩展分子用名 vs 用 id 的差异
    for r in reg:
        pid = r["position_id"].strip()
        if pid in src_map:
            continue
        st = r.get("state_id", "").strip()
        for key in ("%s|%s" % (r.get("name", "").strip(), st),
                    "%s|%s" % (r.get("mol_id", "").strip(), st)):
            if key in src_map:
                src_map[pid] = src_map[key]
                break
    if len(src_map) < 72:
        raise SystemExit("矩阵映射不足 72: %d" % len(src_map))

    os.makedirs(RAW, exist_ok=True)
    rows = []
    miss = []
    for r in reg:
        pid = r["position_id"].strip()
        if pid not in src_map:
            miss.append(pid)
            continue
        sp, pin = src_map[pid]
        abs_path, root = resolve(sp)
        if not os.path.exists(abs_path):
            rows.append({"position_id": pid, "mol_id": r.get("mol_id", ""), "name": r.get("name", ""),
                         "state": r.get("state_id", ""), "set": r.get("set", ""),
                         "resolved_root": root, "source_relative_path": sp,
                         "source_sha256_pinned": pin, "snapshot_relative_path": "",
                         "snapshot_sha256": "", "snapshot_bytes": "", "sha_match": "NO_FILE"})
            continue

        dst_name = "%s__%s" % (safe_name(pid), os.path.basename(abs_path))
        dst = os.path.join(RAW, dst_name)
        shutil.copyfile(abs_path, dst)
        live = sha256(abs_path)
        copy_sha = sha256(dst)
        if copy_sha != live:
            raise SystemExit("复制损坏: %s" % pid)
        rows.append({
            "position_id": pid, "mol_id": r.get("mol_id", ""), "name": r.get("name", ""),
            "state": r.get("state_id", ""), "set": r.get("set", ""),
            "resolved_root": root, "source_relative_path": sp,
            "source_sha256_pinned": pin,
            "snapshot_relative_path": "evidence/source_snapshots/snapshot_20261124/raw/" + dst_name,
            "snapshot_sha256": copy_sha, "snapshot_bytes": os.path.getsize(dst),
            "sha_match": ("MATCH" if pin and copy_sha == pin else ("MISMATCH" if pin else "NO_PIN")),
        })

    if miss:
        raise SystemExit("注册表中有位置在矩阵里找不到源: %s" % miss)

    cols = ["position_id", "mol_id", "name", "state", "set", "resolved_root",
            "source_relative_path", "source_sha256_pinned", "snapshot_relative_path",
            "snapshot_sha256", "snapshot_bytes", "sha_match"]
    with open(os.path.join(OUT, "source_manifest.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})

    with open(os.path.join(OUT, "SHA256SUMS_source.txt"), "w", encoding="utf-8", newline="\n") as f:
        for r in sorted(rows, key=lambda x: x["snapshot_relative_path"]):
            if r["snapshot_sha256"]:
                f.write("%s  raw/%s\n" % (r["snapshot_sha256"],
                                          os.path.basename(r["snapshot_relative_path"])))

    n_repo = sum(1 for r in rows if r["resolved_root"] == "repo_root")
    n_parent = sum(1 for r in rows if r["resolved_root"] == "parent_root")
    total = sum(int(r["snapshot_bytes"]) for r in rows if r["snapshot_bytes"])

    prov = {
        "schema": "a00_v2_source_snapshot/v1",
        "generated_utc": "2026-11-24",
        "baseline_commit": "93a09e9ab3f941599f5babeb4d6ffbb57d381110",
        "branch": "codex/coverage-v4-freeze-20261107",
        "owner_decision": ("2026-11-24: all 72 source files enter version control under an immutable evidence "
                           "directory; 48.1 MB is not a capacity obstacle worth sacrificing reproducibility."),
        "source_of_truth": "EVIDENCE_MATRIX_18x4.csv columns source_path + source_sha256 (72 distinct pins)",
        "not_the_source": ("core18_v2_state_registry.csv source_file/source_sha256 point at the DERIVED MATRIX "
                           "itself (one sha for all 72 rows) and must not be used to identify per-position sources."),
        "root_rule": "a source_path starting with '../' resolves against the parent directory (not a git repo)",
        "positions": len(rows),
        "resolved_by_root": {"repo_root": n_repo, "parent_root": n_parent},
        "total_bytes": total,
        "total_mb": round(total / 1024 / 1024, 2),
        "sha_match_counts": dict(Counter(r["sha_match"] for r in rows)),
    }
    json.dump(prov, open(os.path.join(OUT, "provenance.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)

    print("repo_root=%d parent_root=%d total=%.2f MB" % (n_repo, n_parent, total / 1024 / 1024))
    print("sha_match:", dict(Counter(r["sha_match"] for r in rows)))
    bad = [r["position_id"] for r in rows if r["sha_match"] != "MATCH"]
    print("非 MATCH:", bad if bad else "(none)")
    return 0 if not bad else 4


if __name__ == "__main__":
    raise SystemExit(main())
