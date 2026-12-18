# -*- coding: utf-8 -*-
"""归档可重新解析性核验：用归档里的**原始日志**按仓库口径重算登记值，再与交付物比对。

为什么需要它
------------
* `archive_raw_outputs.py --check` 只证明「归档里的字节 == 索引登记的 sha256」；
* 派生 CSV 的 `--check` 只证明「内部一致」。
方案第 5 步要求审阅者**能取得并重新解析**原始日志，本脚本就是那条路径：

1. `manifest`（默认）：解压归档后逐作业重算 方法回显 / 能量 / 频率 / QC，与
   `outputs/physics_completion/provenance/job_archive_manifest.csv` 的登记值比对；
2. `--ledger`：再用同一份归档日志重算**交付账本**
   `outputs/physics_completion/free_states/production_ledger.csv` 的数值列并比对。

口径（刻意复用仓库生成这些数值时用的同一套正则）
------------------------------------------------
* `wp2_production`：热化学段的 `Electronic energy`（不是首个 `FINAL SINGLE POINT ENERGY`）、
  `Final Gibbs free energy`、`VIBRATIONAL FREQUENCIES` 块；取不到热化学段时退回最后一个
  `FINAL SINGLE POINT ENERGY`（只发生于未跑完的作业）；
* `wp1_method_audit` / `wp1_geometry_prep` / `wp3_recheck`：`FINAL SINGLE POINT ENERGY`
  （`wp3_recheck` 是方案 11 的冻结第二泛函单点）；
* `wp2_sampling`：`xtbopt.log` 里的 `energy: ... gnorm: ... xtb: <版本>` 行；
* 方法回显取归档的 `*.inp` 里的 `!` 行；引擎版本取 `Program Version`。

因此它证明的是「登记值可由归档日志按本仓库口径复现」，**不是**独立第三方复算；
它也不判断数值本身的物理正确性，只判断「交付物里写的数 == 归档日志里的数」。

用法
----
    .venv\\Scripts\\python.exe -X utf8 scripts\\wp_production\\verify_archive.py --archive <zip-or-dir>
    .venv\\Scripts\\python.exe -X utf8 scripts\\wp_production\\verify_archive.py --archive <zip> --ledger
    .venv\\Scripts\\python.exe -X utf8 scripts\\wp_production\\verify_archive.py --archive <zip> --strict
    .venv\\Scripts\\python.exe -X utf8 scripts\\wp_production\\verify_archive.py --latest --ledger
    .venv\\Scripts\\python.exe -X utf8 scripts\\wp_production\\verify_archive.py --gate-when-complete

退出码：0 = 无「不符」也无「归档缺条目」；1 = 有（`--strict` 下「不可复算」也算失败）。

注意：生产在跑期间**归档一定落后于 manifest**——新作业是在归档建好之后才登记的，
这时报的是「归档缺条目（登记晚于归档）」，是预期漂移；队列停掉后重建归档
（`archive_raw_outputs.py --build`）再跑本脚本，才应该回到 0。

归档是否「同版」不靠猜：zip 里内嵌了建它时的 `_manifest/job_archive_manifest.csv`，
与仓库当前那份逐字节比较即可判定（`--latest` 自动取最新一份归档并报出结论）。
`--gate-when-complete` 是**结题门禁**：只在队列 20/20 全 computed 时才动手——
先重建归档，再要求它与当前登记表同版且逐字段核验为 0 不符；队列没跑完时只提示、不算失败，
因为生产在跑期间归档必然落后于 manifest。这条门禁针对的正是「拿着过期归档声称可复核」。
"""



from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import argparse
import csv
import hashlib
import re
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = _paths.REPO_ROOT
sys.path.insert(0, str(HERE))

import run_wp2_production as prod  # noqa: E402
import opt_converged_qc  # noqa: E402  (WP0-B：三态 QC 的唯一实现)

MANIFEST = REPO / "outputs" / "physics_completion" / "provenance" / "job_archive_manifest.csv"
LEDGER = REPO / "outputs" / "physics_completion" / "free_states" / "production_ledger.csv"
ARCHIVE_DIR = REPO.parent / "_compute_archive"
#: 归档里内嵌的登记表副本（由 archive_raw_outputs.py 写入）。
EMBEDDED_MANIFEST = "_manifest/job_archive_manifest.csv"

RE_VERSION = re.compile(r"Program Version\s+(\S+)")
RE_TERMINATED = re.compile(r"ORCA TERMINATED NORMALLY")
RE_CONVERGED = re.compile(r"THE OPTIMIZATION HAS CONVERGED")
RE_ORCA_SP = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
RE_XTB_STEP = re.compile(r"^\s*energy:\s*(-?[0-9]+\.[0-9]+)\s+gnorm:\s*[0-9.]+\s+xtb:\s*(\S+)", re.M)

#: (manifest 里的路径列, 对应 sha256 列)；归档内条目名 = "<job_id>/<原始文件名>"
PATH_COLUMNS = (("input_path", "input_sha256"),
                ("start_geometry_path", "start_geometry_sha256"),
                ("final_geometry_path", "final_geometry_sha256"),
                ("raw_output_path", "raw_output_sha256"))

#: 每个 cohort 能从归档日志复算的字段；其余登记字段记为「本 cohort 设计上不从日志登记」。
FIELD_RULES = {
    "wp2_production": ("orca_keyword", "orca_version", "final_sp_eh", "g_single_eh", "n_freq",
                       "imaginary_modes", "lowest_freq_cm1", "opt_converged", "terminated"),
    "wp1_method_audit": ("orca_keyword", "orca_version", "final_sp_eh", "opt_converged", "terminated"),
    "wp1_geometry_prep": ("orca_keyword", "orca_version", "final_sp_eh", "opt_converged", "terminated"),
    "wp2_sampling": ("engine_version", "final_sp_eh"),
    "wp3_recheck": ("orca_keyword", "orca_version", "final_sp_eh", "terminated"),
}
REGISTERED_FIELDS = ("orca_keyword", "orca_version", "engine_version", "final_sp_eh", "g_single_eh",
                     "n_freq", "imaginary_modes", "lowest_freq_cm1", "opt_converged", "terminated")

#: (交付账本列, 从归档日志重算出来的字段名) —— 生产腿一个作业一支行
LEDGER_RULES = (("e_sp_eh", "final_sp_eh"), ("g_single_eh", "g_single_eh"), ("n_freq", "n_freq"),
                ("imaginary_modes", "imaginary_modes"), ("lowest_freq_cm1", "lowest_freq_cm1"))


class DirSource:
    """已解压的归档目录。"""

    def __init__(self, root):
        self.root = Path(root)

    def names(self):
        return {path.relative_to(self.root).as_posix()
                for path in self.root.rglob("*") if path.is_file()}

    def read(self, arcname):
        path = self.root / arcname
        return path.read_bytes() if path.is_file() else None


class ZipSource:
    """原始 zip 归档。"""

    def __init__(self, target):
        self.handle = zipfile.ZipFile(target)

    def names(self):
        return set(self.handle.namelist())

    def read(self, arcname):
        try:
            return self.handle.read(arcname)
        except KeyError:
            return None


def load_csv(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_jobs(path=None):
    return load_csv(MANIFEST if path is None else path)


def load_ledger(path=None):
    return load_csv(LEDGER if path is None else path)


def arcname_of(job_id, rel):
    """归档条目名 = <job_id>/<原始文件名>（与 archive_raw_outputs.py 的规则一致）。"""
    return "%s/%s" % (job_id, Path(rel).name)


def sha256_of(data):
    return hashlib.sha256(data).hexdigest()


def manifest_sha256(path=None):
    """仓库当前那份登记表的 sha256（不存在就给空串）。"""
    path = MANIFEST if path is None else Path(path)
    return sha256_of(path.read_bytes()) if path.is_file() else ""


def latest_archive(directory=None):
    """取归档目录里最新的一份 raw_jobs_*.zip；没有就返回 None。"""
    directory = ARCHIVE_DIR if directory is None else Path(directory)
    candidates = sorted(directory.glob("raw_jobs_*.zip"),
                        key=lambda path: (path.stat().st_mtime, path.name))
    return candidates[-1] if candidates else None


def check_freshness(source, manifest_path=None):
    """这份归档是否与仓库当前的登记表同版：靠 zip 内嵌的登记表副本自证。

    返回 dict：embedded_present（归档里有没有内嵌登记表，旧版归档没有）、
    verifiable（能不能判定）、fresh（判定结果）。
    """
    current = manifest_sha256(manifest_path)
    embedded = source.read(EMBEDDED_MANIFEST)
    report = {"current": current,
              "embedded": sha256_of(embedded) if embedded is not None else "",
              "embedded_present": embedded is not None}
    report["verifiable"] = embedded is not None
    report["fresh"] = bool(embedded is not None and current and report["embedded"] == current)
    return report


def render_freshness(report):
    if not report["verifiable"]:
        print("[freshness] 归档内没有内嵌登记表：无法判定它与哪一版 manifest 同版（旧版归档）")
        return
    print("[freshness] 内嵌登记表 %s... | 仓库当前 %s... | %s"
          % (report["embedded"][:12] or "(none)", report["current"][:12] or "(none)",
             "同版（新鲜）" if report["fresh"] else "过期"))


def queue_is_complete():
    """按队列自己的口径判断 20 条腿是否全部 computed；返回 (是否全齐, 总条数)。"""
    sys.path.insert(0, str(HERE))
    import run_wp2_queue as queue
    rows = queue.inventory()
    return (bool(rows) and all(row["status"] == "computed" for row in rows)), len(rows)


def first_keyword(inp_text):
    for line in inp_text.splitlines():
        if line.strip().startswith("!"):
            return line.strip()
    return ""


def derive(row, files):
    """按 cohort 的口径从归档文本重算字段；files 是 列名 -> 原始 bytes（缺失为 None）。"""
    cohort = row["cohort"]
    log = files.get("raw_output_path")
    if log is None:
        return {}
    text = log.decode("utf-8", errors="replace")
    inp = files.get("input_path")

    derived = {}
    if cohort == "wp2_sampling":
        steps = RE_XTB_STEP.findall(text)
        if steps:
            derived["final_sp_eh"] = steps[-1][0]
            derived["engine_version"] = steps[-1][1]
        return derived

    version = RE_VERSION.search(text)
    derived["orca_version"] = version.group(1) if version else ""
    derived["terminated"] = "true" if RE_TERMINATED.search(text) else "false"
    # WP0-B：收敛必须是三态。旧写法 `"true" if 匹配 else "false"` 会把"没有 Opt 段"
    # 说成"验过且失败"，与把空值说成"真"是同一类错误的方向相反。
    derived["opt_converged"] = opt_converged_qc.classify(text)["status"]
    if inp is not None:
        derived["orca_keyword"] = first_keyword(inp.decode("utf-8", errors="replace"))
    if cohort == "wp2_production":
        freqs = prod.freq_block(text)
        if freqs:
            positive = [value for value in freqs if value > 1.0]
            derived["n_freq"] = str(len(freqs))
            derived["imaginary_modes"] = str(len([value for value in freqs if value < -1.0]))
            derived["lowest_freq_cm1"] = ("%.2f" % min(positive)) if positive else ""
        electronic = prod.RE_ELEC.search(text)
        gibbs = prod.RE_GIBBS.search(text)
        single_points = RE_ORCA_SP.findall(text)
        if electronic:
            derived["final_sp_eh"] = electronic.group(1)
        elif single_points:
            derived["final_sp_eh"] = single_points[-1]
        if gibbs:
            derived["g_single_eh"] = gibbs.group(1)
    else:
        single_points = RE_ORCA_SP.findall(text)
        if single_points:
            derived["final_sp_eh"] = single_points[-1]
    return derived


def same_value(left, right, field=None):
    """登记值 vs 重算值是否一致。

    `opt_converged` 有额外一层迁移：登记列是 legacy 布尔，重算列是 WP0-B 的三态。
    legacy ``true``（写入端当年当场搜到收敛声明才写的）与三态 ``PASS`` 指同一件事，
    所以判为一致；``false`` 与 ``FAIL`` 同理。其余按字面/数值比较。
    """
    if field == "opt_converged":
        legacy = str(left).strip().lower()
        tri = str(right).strip().upper()
        if (legacy, tri) in (("true", "PASS"), ("false", "FAIL")):
            return True
    try:
        a, b = float(left), float(right)
    except (TypeError, ValueError):
        return str(left).strip() == str(right).strip()
    return abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))


def empty_report(label):
    return {"label": label, "rows": 0, "checked": 0, "compared": 0, "mismatched": 0,
            "sha_mismatched": 0, "missing": 0, "not_reparsable": 0, "out_of_scope": 0,
            "problems": [], "unparsable_fields": {}}


def verify(source, limit=None, rows=None):
    """逐作业把归档日志重算值与该作业在 manifest 里的登记值比对。"""
    jobs = load_jobs() if rows is None else rows
    report = empty_report("manifest")
    report["rows"] = len(jobs)

    for row in jobs:
        if limit is not None and report["checked"] >= limit:
            break
        report["checked"] += 1
        job_id = row["job_id"]
        files = {}
        for column, _sha_col in PATH_COLUMNS:
            rel = (row.get(column) or "").strip()
            if not rel:
                continue
            arcname = arcname_of(job_id, rel)
            data = source.read(arcname)
            files[column] = data
            if data is None:
                report["missing"] += 1
                report["problems"].append((job_id, column, "归档缺条目（登记晚于归档？）", arcname))
            else:
                expected = (row.get(column.replace("_path", "_sha256")) or "").strip()
                if expected and sha256_of(data) != expected:
                    report["sha_mismatched"] += 1
                    report["problems"].append((job_id, column, "sha256 不符", expected[:12]))

        if files.get("raw_output_path") is None:
            continue
        derived = derive(row, files)
        allowed = FIELD_RULES.get(row["cohort"], ())
        for field in REGISTERED_FIELDS:
            registered = (row.get(field) or "").strip()
            if not registered:
                continue
            if field not in allowed:
                report["out_of_scope"] += 1
                continue
            if field not in derived:
                report["not_reparsable"] += 1
                key = (row["cohort"], field)
                report["unparsable_fields"][key] = report["unparsable_fields"].get(key, 0) + 1
                continue
            report["compared"] += 1
            if not same_value(registered, derived[field], field):
                report["mismatched"] += 1
                report["problems"].append((job_id, field, "登记 %s" % registered,
                                           "重算 %s" % derived[field]))
    return report


def verify_ledger(source, jobs=None, ledger_rows=None):
    """用同一份归档日志重算**交付账本**的数值列（比 manifest 更强的一条主张）。"""
    by_job = {row["job_id"]: row for row in (load_jobs() if jobs is None else jobs)}
    report = empty_report("ledger")
    for entry in (load_ledger() if ledger_rows is None else ledger_rows):
        job_id = "wp2prod/%s/%s" % (entry.get("name", ""), entry.get("state", ""))
        job = by_job.get(job_id)
        if job is None:
            report["not_reparsable"] += 1
            report["problems"].append((job_id, "job_id", "manifest 里没有这条作业", ""))
            continue
        rel = (job.get("raw_output_path") or "").strip()
        if not rel:
            report["not_reparsable"] += 1
            report["problems"].append((job_id, "raw_output_path", "manifest 未登记原始日志", ""))
            continue
        data = source.read(arcname_of(job_id, rel))
        if data is None:
            report["missing"] += 1
            report["problems"].append((job_id, "raw_output_path", "归档缺条目", rel))
            continue
        report["checked"] += 1
        derived = derive(job, {"raw_output_path": data})
        for ledger_field, derived_field in LEDGER_RULES:
            registered = (entry.get(ledger_field) or "").strip()
            if not registered:
                continue
            report["compared"] += 1
            value = derived.get(derived_field, "")
            if not value or not same_value(registered, value):
                report["mismatched"] += 1
                report["problems"].append((job_id, "账本 %s" % ledger_field,
                                           "登记 %s" % registered, "重算 %s" % (value or "（取不到）")))
    return report


def render(report, strict=False):
    print("[%s] 作业行数：%d（本次核验 %d）" % (report["label"], report["rows"], report["checked"]))
    print("[%s] 逐字段比对：%d 处；不符：%d 处；sha256 不符：%d 处；归档缺条目：%d 处"
          % (report["label"], report["compared"], report["mismatched"],
             report["sha_mismatched"], report["missing"]))
    if report["unparsable_fields"]:
        print("[%s] 登记了但归档日志无法复算（是边界，不是错）：" % report["label"])
        for (cohort, field), count in sorted(report["unparsable_fields"].items()):
            print("  %-18s %-18s %d 处" % (cohort, field, count))
    if report["out_of_scope"]:
        print("[%s] 本 cohort 不从日志登记的字段：%d 处（设计如此）" % (report["label"], report["out_of_scope"]))
    for job_id, field, left, right in report["problems"][:40]:
        print("  ! %s %s: %s | %s" % (job_id, field, left, right))
    if len(report["problems"]) > 40:
        print("  ... 其余 %d 处省略" % (len(report["problems"]) - 40))
    failed = bool(report["missing"] or report["mismatched"] or report["sha_mismatched"]) or (
        strict and bool(report["not_reparsable"]))
    print("[%s] VERDICT: %s" % (report["label"], "FAIL" if failed else "OK"))
    return 1 if failed else 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Re-parse an archived job set and compare with the shipped provenance/ledger.")
    parser.add_argument("--archive", default=None, help="zip 归档或已解压的目录")
    parser.add_argument("--latest", action="store_true", help="自动取归档目录里最新的一份")
    parser.add_argument("--archive-dir", default=str(ARCHIVE_DIR), help="配合 --latest 的归档目录")
    parser.add_argument("--limit", type=int, default=None, help="只核验前 N 个作业（调试用）")
    parser.add_argument("--ledger", action="store_true", help="额外用同一份归档核验交付账本")
    parser.add_argument("--strict", action="store_true",
                        help="把「登记了但归档日志无法复算」也视为失败")
    parser.add_argument("--gate-when-complete", action="store_true",
                        help="结题门禁：只在队列 20/20 全 computed 时先重建归档、再要求它与当前登记表同版"
                             "且逐字段核验为 0 不符；队列没跑完时只提示、不算失败")
    args = parser.parse_args(argv)

    if args.gate_when_complete:
        complete, total = queue_is_complete()
        if not complete:
            print("[gate] 生产未完成（共 %d 条腿）：归档新鲜度**非门禁**——生产在跑期间归档必然落后于"
                  " manifest，跳过。" % total)
            return 0
        print("[gate] 生产已 %d/%d 全 computed：先重建归档，再核验。" % (total, total))
        build = subprocess.run([sys.executable, "-X", "utf8",
                                str(_paths.script_path("archive_raw_outputs.py")), "--build"], cwd=str(REPO))
        if build.returncode != 0:
            print("[gate] 归档重建失败（exit %d）：登记的文件与 manifest 的 sha256 不符，"
                  "交付层不能声称原始日志可复核。" % build.returncode)
            return 1
        args.latest = True

    if args.latest:
        target = latest_archive(args.archive_dir)
        if target is None:
            print("未在 %s 找到 raw_jobs_*.zip；先跑 archive_raw_outputs.py --build" % args.archive_dir)
            return 1
    elif args.archive:
        target = Path(args.archive)
    else:
        parser.error("需要 --archive / --latest / --gate-when-complete 之一")
        return 2
    if not target.exists():
        print("archive not found: %s" % target)
        return 1
    source = ZipSource(target) if target.is_file() else DirSource(target)
    freshness = check_freshness(source)
    render_freshness(freshness)
    jobs = load_jobs()
    code = render(verify(source, args.limit, jobs), args.strict)
    if args.ledger:
        code = max(code, render(verify_ledger(source, jobs), args.strict))
    if args.gate_when_complete and not freshness["fresh"]:
        print("[gate] 归档与当前登记表**不同版**：即便逐字段核验通过，也不能据此说「交付物里的数可由"
              "归档复现」。重建后再核验。")
        code = max(code, 1)
    return code


if __name__ == "__main__":
    raise SystemExit(main())