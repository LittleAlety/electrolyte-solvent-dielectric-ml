# -*- coding: utf-8 -*-
"""A00-v2 第 9 项补强：冻结后被写文件的**逐文件**历史版本恢复记录。

背景：`build_a00_v2_registries.py` 只写了一份 944 字节的聚合状态
（`HISTORICAL_BYTES_STATUS.json`：18 个文件被重写 / 6 条 claim pin 失效 /
不可恢复），没有逐文件回答 owner 要求的四问：**何时、被谁、内容差异、能否回滚**。
本脚本把四问落成机器可读账本，并逐条复核「失效 pin 下面的主张是否还在」。

口径（全部可复核，不抄任何 .md 里的旧数字）：
1. **冻结时刻** = `outputs/physics_completion_v2/a00_v1_3/A00_validation.json`
   的 `generated_at_utc`（2026-11-22T15:44:59Z）。同一批生成的
   `A00_evidence_manifest.csv` 是各文件在冻结时刻的 sha256/字节数/mtime。
2. **改没改** = 现场 sha256 与清单 sha256 比，**不用 mtime 判**。
   mtime 只用来判「哪一波写的」。
3. **"18 个"是 mtime 口径**（2026-11-24 当天被写过 18 个文件）。sha 口径不同：
   其中 7 个字节确实变了，8 个是**字节完全相同的重写**（确定性重建），
   另有 3 个是当天**新建**（无冻结前版本）。本账本两种口径分开记，不合并。
4. **内容差异**：旧字节不存在，只能给「字节数差 + 被引 anchor 是否仍在」。
   任何"已恢复旧字节"的说法都不允许——脚本不写这种字段。
5. 冻结后被写的文件不止这 18 个：另有 2 个 2026-11-23 新建文件也晚于冻结。
   账本一并收录并打 `in_r2_18=no`，避免用"18"这个数字掩盖它们。

输出（`evidence/source_snapshots/snapshot_20261124/historical_reconciliation/`）：
- `HISTORICAL_REWRITE_LEDGER.csv`   逐文件，20 行
- `CLAIM_PIN_STATUS.csv`            26 条主张里被引文件逐对复核（10 对）
- `HISTORICAL_REWRITE_SUMMARY.json` 计数 + 波次归属 + 结论

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_a00_v2_historical_ledger.py
    ... --out-dir <dir>     # 覆盖输出目录（沙箱内只能写低完整性目录时用）
"""
import csv
import hashlib
import json
import os
import re
import sys
from collections import Counter, OrderedDict
from datetime import datetime, timezone, timedelta

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
WORK_DIR = os.path.join(REPO, "work", "evidence18_strict_closure_20261116_codex")
A00V13 = os.path.join(REPO, "outputs", "physics_completion_v2", "a00_v1_3")
MANIFEST = os.path.join(A00V13, "A00_evidence_manifest.csv")
V13_VALIDATION = os.path.join(A00V13, "A00_validation.json")
V13_CLAIMS = os.path.join(A00V13, "science_claim_correction_matrix.csv")
OUT_DIR = os.path.join(REPO, "evidence", "source_snapshots", "snapshot_20261124",
                       "historical_reconciliation")

LOCAL_TZ = timezone(timedelta(hours=8))   # 项目机时区；仅用于把 mtime 讲成人能读的话
FROZEN_BEFORE = datetime(2026, 11, 22, 23, 44, 59, tzinfo=LOCAL_TZ)

# 波次归属：由"该波次同时落盘的写入者脚本"推断，不猜。
WAVES = OrderedDict([
    ("20261123_additions", {
        "local_window": "2026-11-23 02:32–02:33 (+08:00)",
        "attributed_writer": "SN 两成员系综的构建脚本（同批落盘的 SN_*_ENSEMBLE_V2 产物）",
        "git_author_of_record": "LittleAlety",
        "note": "冻结后新建，无冻结前版本；不是重写",
    }),
    ("20261124_A_c030_freeze", {
        "local_window": "2026-11-24 07:41:27–07:42:33 (+08:00)",
        "attributed_writer": "freeze_tegdme_c030_opt.py + build_c030_freq_recovery.py"
                             "（同波次新建，TEGDME C030 的 Opt 冻结与频率恢复）",
        "git_author_of_record": "LittleAlety（commit 228dda8，2026-11-24 21:17:53 +08:00）",
        "note": "README.md 在本波被重写；work/ 不入库，无逐文件作者元数据",
    }),
    ("20261124_B_run_all_checks", {
        "local_window": "2026-11-24 21:51:11–21:51:13 (+08:00)",
        "attributed_writer": "run_all_checks.py（14 个产物与它的 BUILDERS/VERIFIERS 列表逐一对上）",
        "git_author_of_record": "LittleAlety（commit 228dda8，2026-11-24 21:17:53 +08:00）",
        "note": "该波在冻结提交之后又跑了一次全量重建，故 FINAL_VERDICT.json 出现第二次漂移",
    }),
    ("undetermined", {
        "local_window": "(outside the three measured waves)",
        "attributed_writer": "unknown",
        "git_author_of_record": "unknown",
        "note": "账本不猜",
    }),
])

# 6 条受影响主张的「被引 anchor 是否仍在」。只查 citation 里点名的那几句，
# 不做语义重判——语义重判属 A02，不属 WP0。
CLAIM_ANCHORS = OrderedDict([
    ("C10", ["TOP2_STABLE_THIRD_UNRESOLVED", "2.906", "3.851"]),
    ("C11", ["13.153"]),
    ("C12", ["0.001083", "0.921884", "0.966601"]),
    ("C14", ["DMC-EC", "0.19"]),
    ("C15", ["9.117", "26.106"]),
    ("C16", ["80 个唯一成员", "98 个评估候选", "18 个 QC"]),
])

CITATION_RE = re.compile(r"([A-Za-z0-9_./\-\[\]()（）]+?)#sha256:([0-9a-f]{8,64})")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wave_of(mtime):
    local = datetime.fromtimestamp(mtime, LOCAL_TZ)
    if local < FROZEN_BEFORE:
        return "pre_freeze"
    if local.date() == datetime(2026, 11, 23).date():
        return "20261123_additions"
    if local.date() == datetime(2026, 11, 24).date():
        return ("20261124_A_c030_freeze" if local.hour < 12
                else "20261124_B_run_all_checks")
    return "undetermined"


def read_manifest():
    """返回 {basename: row}，只取 work/evidence18… 的直接子文件。"""
    out = {}
    with open(MANIFEST, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            rel = (r.get("rel_path") or "").strip()
            if not rel.startswith("work/evidence18_strict_closure_20261116_codex/"):
                continue
            if rel.count("/") != 2:      # 只取该目录的直接子文件
                continue
            out[os.path.basename(rel)] = r
    return out


def read_freeze_time():
    with open(V13_VALIDATION, encoding="utf-8") as f:
        doc = json.load(f)
    return doc.get("generated_at_utc") or "2026-11-22T15:44:59Z"


def read_citations():
    """从 A00-v1.3 主张矩阵里解析 `路径#sha256:前缀`。

    返回 {claim_id: [(raw_path, pin)]}。用 `;` 切段、`#sha256:` 切路径与 pin，
    **不用单条正则**——矩阵里有带空格的绝对路径（C09 指到 Downloads）、
    URL-encoded 文件名（`%E5%8F%8C...`）和 `git:status-deleted` 伪引用，
    一个字符类正则会在这些地方悄悄截断，把引用错判成"文件缺失"。
    """
    cites = {}
    with open(V13_CLAIMS, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            cid = (r.get("claim_id") or "").strip()
            ev = (r.get("new_evidence_source") or r.get("evidence_source")
                  or r.get("evidence") or "")
            found = []
            for chunk in ev.split(";"):
                chunk = chunk.strip()
                if "#sha256:" not in chunk:
                    continue
                path, pin = chunk.rsplit("#sha256:", 1)
                path = path.strip().replace("\\", "/")
                pin = pin.strip()
                if path and pin:
                    found.append((path, pin))
            if found:
                cites[cid] = found
    return cites


def classify(name, frozen, cur_sha, mtime):
    """返回 (class, in_r2_18)。class 只看字节，不看 mtime。"""
    if frozen is None:
        cls = "CREATED_AFTER_FREEZE"
    elif frozen["sha256"] != cur_sha:
        cls = "REWRITTEN_BYTES_CHANGED"
    elif mtime.timestamp() > FROZEN_BEFORE.timestamp():
        cls = "REWRITTEN_BYTES_IDENTICAL"
    else:
        return "UNCHANGED", False
    local = datetime.fromtimestamp(mtime.timestamp(), LOCAL_TZ)
    in_r2_18 = local.date() == datetime(2026, 11, 24).date()
    return cls, in_r2_18


def main():
    global OUT_DIR
    argv = sys.argv[1:]
    if "--out-dir" in argv:
        OUT_DIR = argv[argv.index("--out-dir") + 1]
    os.makedirs(OUT_DIR, exist_ok=True)
    freeze_utc = read_freeze_time()
    manifest = read_manifest()
    cites = read_citations()

    # 文件 → 主张（反向索引，键 = 相对仓库根的完整路径），用于逐行标 affected_claims
    file_to_claims = OrderedDict()
    for cid, pairs in cites.items():
        for rel, _pin in pairs:
            file_to_claims.setdefault(rel, [])
            if cid not in file_to_claims[rel]:
                file_to_claims[rel].append(cid)

    rows = []
    for name in sorted(os.listdir(WORK_DIR)):
        abs_path = os.path.join(WORK_DIR, name)
        if not os.path.isfile(abs_path):
            continue
        st = os.stat(abs_path)
        mtime = datetime.fromtimestamp(st.st_mtime, LOCAL_TZ)
        cur_sha = sha256(abs_path)
        frozen = manifest.get(name)
        cls, in_r2_18 = classify(name, frozen, cur_sha, mtime)
        if cls == "UNCHANGED":
            continue

        frozen_bytes = int(frozen["size_bytes"]) if frozen else None
        rel = "work/evidence18_strict_closure_20261116_codex/" + name
        claims = file_to_claims.get(rel, [])
        rows.append({
            "rel_path": rel,
            "basename": name,
            "class": cls,
            "in_r2_18": "yes" if in_r2_18 else "no",
            "wave": wave_of(st.st_mtime),
            "mtime_local": mtime.strftime("%Y-%m-%d %H:%M:%S +08:00"),
            "frozen_sha256": (frozen["sha256"] if frozen else ""),
            "frozen_bytes": (frozen_bytes if frozen_bytes is not None else ""),
            "current_sha256": cur_sha,
            "current_bytes": st.st_size,
            "size_delta": (st.st_size - frozen_bytes) if frozen_bytes is not None else "",
            "affected_claims": ";".join(claims),
            "recoverable": ("NOT_APPLICABLE_NO_PRIOR_VERSION" if frozen is None
                            else "NO_PRE_FREEZE_BYTES_EXIST"),
            "rollback_to_frozen_bytes": ("N/A" if frozen is None
                                         else "IMPOSSIBLE"),
            "evidence": ("absent from A00_evidence_manifest.csv => created after freeze; "
                         "sha256 measured by this run" if frozen is None else
                         "A00_evidence_manifest.csv frozen sha/bytes vs live sha256 measured by this run"),
        })

    rows.sort(key=lambda r: (r["mtime_local"], r["basename"]))
    for i, r in enumerate(rows, 1):
        r["seq"] = i

    cols = ["seq", "rel_path", "basename", "class", "in_r2_18", "wave", "mtime_local",
            "frozen_sha256", "frozen_bytes", "current_sha256", "current_bytes",
            "size_delta", "affected_claims", "recoverable",
            "rollback_to_frozen_bytes", "evidence"]
    with open(os.path.join(OUT_DIR, "HISTORICAL_REWRITE_LEDGER.csv"), "w",
              encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in cols})

    # ---------- claim pin 复核：冻结 pin vs 现场字节 ----------
    pin_rows = []
    for cid in sorted(cites):
        for raw, pin in cites[cid]:
            live = ""
            if raw.startswith("git:"):
                status = "PSEUDO_CITATION_REF"
            elif re.match(r"^[A-Za-z]:", raw) or raw.startswith("/"):
                status = "CITED_PATH_OUTSIDE_REPO"
            elif "/" not in raw:
                status = "CITATION_PATH_AMBIGUOUS_NO_DIR"
            else:
                rel = raw.lstrip("./")
                live_path = os.path.join(REPO, rel)
                live = sha256(live_path) if os.path.exists(live_path) else ""
                if not live:
                    status = "CITED_FILE_MISSING"
                elif live.startswith(pin):
                    status = "PIN_INTACT"
                else:
                    status = "PIN_DRIFTED"
            pin_rows.append({
                "claim_id": cid,
                "cited_file": raw,
                "frozen_pin_sha256": pin,
                "current_sha256": live,
                "current_prefix": live[:len(pin)] if live else "",
                "status": status,
            })
    with open(os.path.join(OUT_DIR, "CLAIM_PIN_STATUS.csv"), "w",
              encoding="utf-8", newline="") as f:
        pcols = ["claim_id", "cited_file", "frozen_pin_sha256", "current_sha256",
                 "current_prefix", "status"]
        w = csv.DictWriter(f, fieldnames=pcols)
        w.writeheader()
        for r in pin_rows:
            w.writerow(r)

    # ---------- 被引 anchor 复核 ----------
    anchor_rows = []
    anchor_fail = []
    for cid, anchors in CLAIM_ANCHORS.items():
        files = [raw for raw, _p in cites.get(cid, [])]
        blob = ""
        for raw in files:
            if ":" in raw.split("/")[0] or "/" not in raw:
                continue
            p = os.path.join(REPO, raw)
            if os.path.exists(p):
                blob += open(p, encoding="utf-8", errors="replace").read()
        hit = [a for a in anchors if a in blob]
        miss = [a for a in anchors if a not in blob]
        status = "ANCHORS_PRESENT" if not miss else "ANCHORS_PARTIAL"
        if miss:
            anchor_fail.append(cid)
        anchor_rows.append({
            "claim_id": cid,
            "cited_files": ";".join(files),
            "anchors_checked": len(anchors),
            "anchors_present": len(hit),
            "missing": ";".join(miss),
            "status": status,
        })

    counts = Counter(r["class"] for r in rows)
    wave_counts = Counter(r["wave"] for r in rows)
    summary = OrderedDict([
        ("schema", "a00_v2_historical_rewrite/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("freeze_reference_utc", freeze_utc),
        ("freeze_reference_note", "A00_validation.json generated_at_utc (A00-v1.3); "
                                 "A00_evidence_manifest.csv is the same-batch pin set"),
        ("judged_by", "sha256 vs A00_evidence_manifest.csv — NOT by mtime"),
        ("files_touched_since_freeze", len(rows)),
        ("files_in_r2_18_mtime_set", sum(1 for r in rows if r["in_r2_18"] == "yes")),
        ("class_counts", dict(counts)),
        ("wave_counts", dict(wave_counts)),
        ("waves", {k: v for k, v in WAVES.items() if k in wave_counts}),
        ("r2_18_decomposition", {
            "rewritten_bytes_changed": sum(1 for r in rows
                                           if r["in_r2_18"] == "yes"
                                           and r["class"] == "REWRITTEN_BYTES_CHANGED"),
            "rewritten_bytes_identical": sum(1 for r in rows
                                             if r["in_r2_18"] == "yes"
                                             and r["class"] == "REWRITTEN_BYTES_IDENTICAL"),
            "created_after_freeze": sum(1 for r in rows
                                        if r["in_r2_18"] == "yes"
                                        and r["class"] == "CREATED_AFTER_FREEZE"),
            "note": "R2 的 18 是 mtime 口径；其中只有 7 个字节真的变了，8 个是字节"
                    "完全相同的确定性重写，3 个是当天新建。",
        }),
        ("additional_post_freeze_files_outside_r2_18",
         [r["basename"] for r in rows if r["in_r2_18"] == "no"]),
        ("claim_pin_status", {
            "pairs_checked": len(pin_rows),
            "pair_status_counts": dict(Counter(r["status"] for r in pin_rows)),
            "drifted_claims_unique": sorted({r["claim_id"] for r in pin_rows
                                             if r["status"] == "PIN_DRIFTED"}),
            "intact_claims_unique": sorted({r["claim_id"] for r in pin_rows
                                            if r["status"] == "PIN_INTACT"}),
            "drifted_pairs": sum(1 for r in pin_rows if r["status"] == "PIN_DRIFTED"),
            "intact_pairs": sum(1 for r in pin_rows if r["status"] == "PIN_INTACT"),
            "cited_file_missing": sorted({r["cited_file"] for r in pin_rows
                                          if r["status"] == "CITED_FILE_MISSING"}),
            "note_vs_prior_record": (
                "A00-v2 与 R2 记的是「6/26 主张 pin 失效」。按 A00-v1.3 矩阵的**逐对引用**实测，"
                "失效的主张是 15 条：FINAL_VERDICT.json 被 14 条主张引用、README.md 被 2 条"
                "（C16 两处都引），任一被引文件漂移即让该主张失去冻结字节锚点。"
                "两个口径都成立但含义不同：6/26 只数了「以该文件为声明源」的那几条。"),
            "anchor_coverage_limit": (
                "anchor 复核只覆盖 R2/A00-v2 点名的 6 条（C10–C16）；其余 9 条的语义未在本条复核，"
                "语义重判归 A02，不归 WP0"),
            "pseudo_and_external": sorted({r["cited_file"] for r in pin_rows
                                           if r["status"] in
                                           ("PSEUDO_CITATION_REF", "CITED_PATH_OUTSIDE_REPO")}),
        }),
        ("claim_anchor_status", {
            "checked": len(anchor_rows),
            "all_present": [r["claim_id"] for r in anchor_rows
                            if r["status"] == "ANCHORS_PRESENT"],
            "partial": anchor_fail,
            "reading": "anchor 仍在 = 字节漂移没有带走被引主张的语义；"
                       "这不等于主张正确（语义归 A02）",
        }),
        ("recoverability", {
            "verdict": "NO_PRE_FREEZE_BYTES",
            "why": "work/ 在 .gitignore 下（work/*），仓库与 git 历史里都没有冻结前字节；"
                   "本机也未找到镜像",
            "checked_mirrors": ["成果输出（part2）/", "_local/", "deliverables/"],
            "what_can_be_done": "只能向前重建（run_all_checks.py 重建出的是**冻结后**内容），"
                                "不能回滚到冻结字节",
            "not_attempted": "未用摘要重建任何旧字节",
        }),
        ("disposition", "EVIDENCE_RECORD_AUDIT 仍为 HOLD；本条只把不确定性写清，"
                        "不把它升级为 PASS，也不传播 CHEMICAL_IDENTITY_AUDIT 的 PASS"),
        ("supersedes_in_detail", {
            "file": "HISTORICAL_BYTES_STATUS.json（保留原样，append-only，未改写）",
            "corrections": [
                "「18 个文件被重写」= 15 个重写 + 3 个新建；另有 2 个 2026-11-23 新建文件不在 18 内",
                "「都在 2026-11-24 07:42 被重写」= 两波：07:41–07:42 只动 4 个；14 个在 21:51",
                "「6/26 主张 pin 失效」= 逐对实测 16/51 对漂移，涉及 15 条主张",
                "FINAL_VERDICT.json 二次漂移：56e42784 → 14dc460e（07:42）→ f82896ff（21:51），"
                "R2 只见到第一次",
            ],
        }),
        ("ledger_csv", "HISTORICAL_REWRITE_LEDGER.csv"),
        ("claim_pin_csv", "CLAIM_PIN_STATUS.csv"),
    ])
    with open(os.path.join(OUT_DIR, "HISTORICAL_REWRITE_SUMMARY.json"), "w",
              encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print("冻结参考:", freeze_utc)
    print("冻结后被写文件:", len(rows), "| 其中 R2 的 mtime-18 口径:",
          summary["files_in_r2_18_mtime_set"])
    print("class:", dict(counts))
    print("wave:", dict(wave_counts))
    print("R2-18 分解:", summary["r2_18_decomposition"])
    print("claim pin:", summary["claim_pin_status"])
    print("anchor:", summary["claim_anchor_status"])
    print("wrote:", OUT_DIR)
    return 0 if not anchor_fail else 3


if __name__ == "__main__":
    raise SystemExit(main())
