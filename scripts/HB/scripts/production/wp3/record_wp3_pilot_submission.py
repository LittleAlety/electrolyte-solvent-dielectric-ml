# -*- coding: utf-8 -*-
"""把 WP3 pilot 的**提交事实**落成入库证据（输入包副本 + 提交记录）。

为什么需要它
------------
pilot 包本身在 `work/`（按 t12 裁决 work/=scratch，不权威）。但已提交到集群的作业输入
必须可追溯：`job.inp` / `geom.xyz` / `start.xyz` / `inputs.sha256` 是这条腿的全部"初始条件"。
本脚本把包**导出到 `outputs/physics_completion/production/wp3_pilot_v1/`**（入库），
并把提交事实（作业号、依赖关系、提交时占用、集群校验结果）写进 `wp3_pilot_submission_v1.json`。

用法::

    python scripts/production/wp3/record_wp3_pilot_submission.py \
        --job-id 4624847 --array 1-4 --dependency afterany:4592091:4592244
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PACKAGE = REPO / "work" / "wp3_production_20261126" / "pilot_package"
EXPORT = REPO / "outputs" / "physics_completion" / "production" / "wp3_pilot_v1"

#: 提交时的集群占用快照（提交命令同一次 ssh 里取到，见会话记录）。
OCCUPANCY_AT_SUBMIT = [
    "4592244_[5-9] b742_opt PENDING (QOSMaxCpuPerUserLimit)",
    "4592244_2 b742_opt RUNNING 4:39:56 n0375",
    "4592244_3 b742_opt RUNNING 4:39:56 n0375",
    "4592244_4 b742_opt RUNNING 4:39:56 n0360",
    "4592091_1 b742_opt RUNNING 4:43:24 n0356",
    "QOS GrpTRES cpu=16",
]

CLUSTER_VERIFICATION = "jobs/*/inputs.sha256 全部 sha256sum -c 通过（12/12 行 OK，含 start.xyz）"


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def export_package() -> list[dict]:
    if EXPORT.exists():
        shutil.rmtree(EXPORT)
    EXPORT.mkdir(parents=True)
    records = []
    for source in sorted(PACKAGE.rglob("*")):
        if not source.is_file():
            continue
        relative = source.relative_to(PACKAGE)
        target = EXPORT / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        raw = source.read_bytes()
        if source.suffix in (".json", ".md", ".txt", ".sha256", ".inp", ".xyz", ".sbatch"):
            text = raw.decode("utf-8")
            target.write_text(text, encoding="utf-8", newline="\n")
        else:
            target.write_bytes(raw)
        written = target.read_bytes()
        records.append(OrderedDict([
            ("path", str(relative).replace("\\", "/")),
            ("bytes", len(written)),
            ("sha256", sha256_bytes(written)),
            ("crlf_lines", written.count(b"\r\n")),
        ]))
    return records


def build(job_id: str, array: str, dependency: str) -> dict:
    exported = export_package()
    manifest = json.loads((EXPORT / "pilot_manifest.json").read_text(encoding="utf-8"))
    payload = OrderedDict([
        ("schema", "wp3.pilot_submission/v1"),
        ("recorded_at_utc", datetime.now(timezone.utc).isoformat()),
        ("batch_id", manifest["batch_id"]),
        ("authorization", "outputs/physics_completion/production/wp3_authorization_v1.json"),
        ("purpose", "授权分段 pilot 8 腿的 wave A（4 腿）；wave B 依赖 wave A 末几何，尚未提交"),
        ("submission", OrderedDict([
            ("job_id", job_id),
            ("job_name", "wp3_pilot_a"),
            ("array_tasks", array),
            ("partition", "hpxg"),
            ("ntasks_per_leg", 4),
            ("dependency", dependency),
            ("dependency_reason", "Lead 裁决：排在 b742 之后，不抢占/不取消/不共享其 slot"),
            ("submit_state", "PENDING (Dependency)"),
            ("working_dir_on_cluster", "/project/pengqihang/wp3/pilot_package_v1"),
            ("sbatch_command", "sbatch --array=1-4 --dependency=afterany:4592091:4592244 run_wave_a.sbatch"),
            ("occupancy_at_submit", OCCUPANCY_AT_SUBMIT),
            ("cluster_input_verification", CLUSTER_VERIFICATION),
        ])),
        ("wave_a_legs", [
            OrderedDict([("leg_id", leg["leg_id"]), ("job", leg["job"]), ("state", leg["state"]),
                         ("expected_core_hours", leg["expected_core_hours"])])
            for leg in manifest["legs"] if leg["wave"] == "A"
        ]),
        ("wave_b_pending", [
            order for order in (
                OrderedDict([("leg_id", leg["leg_id"]), ("depends_on",
                                                       "wave A 的 %s 末几何（*.xyz）" % leg["name"])])
                for leg in manifest["legs"] if leg["wave"] == "B"
            )
        ]),
        ("gate", manifest["gate"]),
        ("exported_files", exported),
        ("next_steps", [
            "等 4624847_[1-4] 从 PENDING(Dependency) 变为 COMPLETED（b742 全数组结束之后）",
            "用 sacct -j 4624847 --format=JobID,JobName,State,Elapsed,AllocCPUS 逐腿取实测核时",
            "取各腿 *.xyz 末几何，生成 4 条气相单点输入（M+ / M− at 气相 M 几何）并提交 wave B",
            "汇总 8 腿实测核时 vs 模型（34.73 core-h），判定 +25% 门槛后回报 Lead",
        ]),
    ])
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job-id", required=True)
    parser.add_argument("--array", default="1-4")
    parser.add_argument("--dependency", default="afterany:4592091:4592244")
    args = parser.parse_args(argv)

    payload = build(args.job_id, args.array, args.dependency)
    path = EXPORT / "wp3_pilot_submission_v1.json"
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8", newline="\n")
    print("exported %d files to %s" % (len(payload["exported_files"]), EXPORT.relative_to(REPO)))
    print("wrote %s" % path.relative_to(REPO))
    print("job=%s dependency=%s" % (payload["submission"]["job_id"],
                                    payload["submission"]["dependency"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
