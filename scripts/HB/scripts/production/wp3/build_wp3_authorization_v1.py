# -*- coding: utf-8 -*-
"""WP3 授权记录 v1：把 Lead 2026-11-26 的裁决落成可机读、可复算的入库文件。

为什么需要它
------------
Lead 的裁决同时约束了**额度**（Tier 1 + 20% 救援 = 1177.8 core-h）、**执行分段**（先 pilot 8 腿，
实测超模型 +25% 就停下回报）、**采样协议**（不装 CREST，沿用已登记 GFN2-xTB 多种子协议）、
**配额纪律**（排在 b742 之后、≤4 并发腿）、**阴离子结论的有界表述**与**回填任务边界**（t13）。
这些都不能只留在聊天记录里，否则下一次提交就没人能复算「批了多少、条件是什么」。

同时它承担 pin 职责（Lead 发现的 CRLF/LF 陷阱）：

* manifest 的**规范内容哈希**（与换行无关）在 manifest 里自报；
* manifest 的**文件字节 sha256** 无法写在 manifest 自己里面（自指），所以登记在这里；
* builder 一律以 LF 写盘，使工作树字节 = git blob 字节，`--verify` 才能在任何干净克隆复算。

输出::

    outputs/physics_completion/production/wp3_authorization_v1.json
    outputs/physics_completion/production/wp3_authorization_v1.md

用法::

    python scripts/production/wp3/build_wp3_authorization_v1.py
    python scripts/production/wp3/build_wp3_authorization_v1.py --check
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT_DIR = REPO / "outputs" / "physics_completion" / "production"
MANIFEST = OUT_DIR / "wp3_manifest_v1.json"
AUDIT = OUT_DIR / "wp3_status_audit_v1.json"
CONTRACT = REPO / "src" / "electrolyte_ranking" / "wp3_production.py"

import build_wp3_manifest_v1 as manifest_builder  # noqa: E402

#: Lead 核验过的 manifest 规范内容哈希（授权前版本）。
APPROVED_MANIFEST_CANONICAL = (
    "ebe881094173af51d92f6f6148c035aade9ea6ae8ea7a5fc8e87be690f6980d2"
)
#: 同一版本的腿清单规范哈希；本次补元数据后必须逐位不变（证明范围未动）。
APPROVED_LEGS_CANONICAL = (
    "5ebdc9e60e17b6b95c57755aa6f05413406d14ec10c96896ee45ab5aa5c52cee"
)

DECISION = OrderedDict([
    ("status", "approved_with_conditions"),
    ("approver", "lead"),
    ("approved_on", "2026-11-26"),
    ("task", "t8"),
    ("batch_id", "wp3_redox_production_v1"),
    ("quota_core_hours", 1177.8),
    ("quota_breakdown", OrderedDict([
        ("tier1_core_hours", 981.5),
        ("rescue_reserve_core_hours", 196.3),
        ("note", "上限 = Tier 1 + 20% 救援预留；Tier 2（327.2）与 Tier 3（431.7）本轮不批"),
    ])),
    ("tiers_approved", ["Tier 1", "rescue_reserve"]),
    ("tiers_not_approved", ["Tier 2", "Tier 3"]),
    ("staging", OrderedDict([
        ("pilot_molecules", ["C01", "C08"]),
        ("pilot_molecule_names", ["DMC", "DME"]),
        ("pilot_legs", [
            "气相 M opt_freq",
            "SMD M_minus opt_freq",
            "气相 M+ 单点（在气相 M 几何上）",
            "气相 M− 单点（在气相 M 几何上）",
        ]),
        ("pilot_n_legs", 8),
        ("pilot_estimated_core_hours", 35.0),
        ("continue_gate", "pilot 实测单腿核时在模型 +25% 内才继续其余 Tier 1"),
        ("overrun_rule", "超出 +25% 则回报重估，不得自行续投"),
        ("rationale", "气相 ×0.85 与单点 0.5 core-h 都是假设；144 条阴离子腿用的是 fallback 全局均值，必须先用 pilot 校准"),
    ])),
    ("quota_rules", OrderedDict([
        ("ordering", "排在 b742 之后；不抢占、不取消、不共享它的 slot"),
        ("pre_submit_check", "提交前用 squeue / sacctmgr 核对实际占用"),
        ("max_concurrent_legs", 4),
        ("cpu_top", "4 腿 × 4 核 = 16 CPU 正好顶格"),
        ("submission_shape", "分批提交，不把 180 腿一次推进队列"),
    ])),
    ("t8_status", "in_progress（验收标准尚未满足，不得提前 complete）"),
])

ANSWERS = [
    OrderedDict([
        ("request_id", "1"),
        ("topic", "CREST 缺失"),
        ("ruling", "批准 (b)：沿用已登记协议（RDKit ETKDG 多种子 + GFN2-xTB + 6 kcal/mol 窗 + "
                   "RMSD 0.35 Å / 10° 去重），不装 CREST"),
        ("requirements", [
            "manifest 与 status audit 显式写 crest_available=false，并记为采样协议限制",
            "CREST 复算审计不属本批；将来若做须作为版本化协议变更，且只在小分子集上执行",
            "CREST 复算结果不得与本次数据混池",
        ]),
    ]),
    OrderedDict([
        ("request_id", "2"),
        ("topic", "配额"),
        ("ruling", "排在 b742 之后，不抢占/不取消/不共享其 slot"),
        ("requirements", [
            "提交前用 squeue / sacctmgr 核对实际占用",
            "≤4 并发腿（4×4 核 = 16 CPU 顶格）",
            "分批投，不一次把 180 腿全推入队列",
        ]),
    ]),
    OrderedDict([
        ("request_id", "3"),
        ("topic", "气相阴离子"),
        ("ruling", "接受 P1a_red=None 作为**有界**结论：「在 wB97X-D4/def2-TZVPD、垂直/尝试绝热定义下"
                   "未得到束缚阴离子」"),
        ("requirements", [
            "必须留证据：E(M−)−E(M) 的符号与数值、<S**2>、阴离子轨道/几何来源",
            "按 unbound_anion 逐分子登记，汇总为「0/12 eligible at this method/protocol」",
            "禁止表述为「这些分子不能还原」或「没有还原化学」",
            "Tier 3 门控保持：任一分子复算显示束缚就跑",
        ]),
    ]),
    OrderedDict([
        ("request_id", "4"),
        ("topic", "既有 SMD 腿五项数值回填"),
        ("ruling", "批准，但另立 t13（只读、不改 acceptance 标签）"),
        ("requirements", [
            "输出 strict_geometry_backfill_v1.csv（t13 交付物）",
            "与 t3 协调：t3 负责三态 QC 逻辑，t13 只供数值",
            "WP3 不重复实现解析器",
        ]),
    ]),
]

#: Lead 授权前要求补的 pin（本条即落实）。
PIN_REQUIREMENTS = OrderedDict([
    ("requirement", "manifest 同时记录规范内容哈希与提交 blob 的字节 sha256；builder 加 --verify；"
                    "授权落成 wp3_authorization_v1.{json,md}"),
    ("why", "工作树 CRLF 与 git blob LF 的差异会让下游对文件 sha256 与声明对不上（同 t2 陷阱）"),
    ("implementation", [
        "manifest 自报 manifest_hash = 规范内容哈希（排除自指字段，sort_keys，与换行无关）",
        "builder 以 newline='\\n' 写盘 -> 工作树字节 = git blob 字节",
        "字节 sha256 登记在本授权记录的 pins.manifest.file_sha256（自指无法写在 manifest 内）",
        "builder --verify 重建后比对规范哈希/腿哈希并打印字节 sha256 与 CRLF 计数",
    ]),
])


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def file_pin(path: Path) -> dict:
    raw = path.read_bytes()
    return OrderedDict([
        ("path", str(path.relative_to(REPO)).replace("\\", "/")),
        ("bytes", len(raw)),
        ("file_sha256", sha256_bytes(raw)),
        ("lines_crlf", raw.count(b"\r\n")),
    ])


def merge_pin(pin: dict, extra: list[tuple[str, object]]) -> OrderedDict:
    """把额外字段并进 pin（Python 3.10 的 list 字面量不能用 `**` 解包）。"""

    merged = OrderedDict(pin)
    for key, value in extra:
        merged[key] = value
    return merged


def build() -> dict:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    audit = json.loads(AUDIT.read_text(encoding="utf-8"))
    rebuilt = manifest_builder.build_manifest()

    if manifest.get("manifest_hash") != manifest_builder.canonical_hash(manifest):
        raise SystemExit("manifest 自报哈希与重算不一致，先跑 build_wp3_manifest_v1.py")
    if rebuilt["manifest_hash"] != manifest["manifest_hash"]:
        raise SystemExit("磁盘 manifest 与当前 builder 重建结果不一致，先重新生成")
    current_legs = manifest_builder.legs_hash(manifest)
    if current_legs != APPROVED_LEGS_CANONICAL:
        raise SystemExit(
            "腿清单哈希 %s 与授权版本的 %s 不一致：授权后不得改动范围"
            % (current_legs, APPROVED_LEGS_CANONICAL)
        )
    if manifest.get("crest_available") is not False:
        raise SystemExit("manifest 必须显式登记 crest_available=false")

    payload = OrderedDict([
        ("schema", "wp3.authorization/v1"),
        ("issued_at_utc", datetime.now(timezone.utc).isoformat()),
        ("decision", DECISION),
        ("answers_to_requests", ANSWERS),
        ("pin_requirements", PIN_REQUIREMENTS),
        ("pins", OrderedDict([
            ("manifest", merge_pin(file_pin(MANIFEST), [
                ("schema", manifest.get("schema")),
                ("canonical_content_hash", manifest["manifest_hash"]),
                ("legs_canonical_hash", current_legs),
                ("crest_available", manifest.get("crest_available")),
                ("note", "canonical hash 是授权/复算的主键；file_sha256 是提交字节（LF）指纹"),
            ])),
            ("manifest_approved_version", OrderedDict([
                ("canonical_content_hash", APPROVED_MANIFEST_CANONICAL),
                ("legs_canonical_hash", APPROVED_LEGS_CANONICAL),
                ("verified_by", "lead 独立重算，逐位一致"),
                ("amendment", OrderedDict([
                    ("kind", "metadata_only"),
                    ("added", ["crest_available=false", "sampling_protocol 限制块", "hash_policy 块",
                               "authorization 状态/分段条件"]),
                    ("scope_unchanged", True),
                    ("proof", "腿清单规范哈希 %s == 授权版本 %s"
                              % (current_legs, APPROVED_LEGS_CANONICAL)),
                    ("quantities_unchanged", "Tier1 180 腿/981.5 core-h、Tier2 60/327.2、Tier3 48/431.7、"
                                             "救援 196.3、合计 1177.8 与授权时一致"),
                ])),
            ])),
            ("status_audit", merge_pin(file_pin(AUDIT), [
                ("schema", audit.get("schema")),
                ("crest_available", audit.get("crest_available")),
                ("n_legs", audit.get("leg_ledger_summary", {}).get("n_legs")),
            ])),
            ("contract_module", file_pin(CONTRACT)),
            ("tests", [
                file_pin(REPO / "tests" / "test_wp3_production.py"),
                file_pin(REPO / "tests" / "test_wp3_production_builders.py"),
            ]),
        ])),
        ("reproduction", OrderedDict([
            ("verify_command", "python scripts/production/wp3/build_wp3_manifest_v1.py --verify"),
            ("expected_canonical_hash", manifest["manifest_hash"]),
            ("expected_legs_hash", current_legs),
            ("expected_file_sha256", file_pin(MANIFEST)["file_sha256"]),
            ("pytest", "python -m pytest tests/test_wp3_production.py "
                       "tests/test_wp3_production_builders.py -q"),
        ])),
        ("constraints_echo", [
            "同一 redox 差两腿必须同方法/同基组/同溶剂/同热化学（wp3_production.pair_contract 强制）",
            "未束缚阴离子标 unbound_anion，不强行给 adiabatic EA（quantity_gate 强制）",
            "Slurm COMPLETED / ORCA 正常终止 != accepted（状态链分段统计）",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines: list[str] = []
    add = lines.append
    decision = payload["decision"]
    pins = payload["pins"]
    add("# WP3 授权记录 v1（Lead 2026-11-26 裁决）")
    add("")
    add("- schema：`%s`" % payload["schema"])
    add("- 记录生成（UTC）：`%s`" % payload["issued_at_utc"])
    add("- 裁决：**%s**（approver=%s，date=%s，task=%s）" % (
        decision["status"], decision["approver"], decision["approved_on"], decision["task"]))
    add("- 额度上限：**%.1f core-h** = Tier 1 %.1f + 救援预留 %.1f" % (
        decision["quota_core_hours"],
        decision["quota_breakdown"]["tier1_core_hours"],
        decision["quota_breakdown"]["rescue_reserve_core_hours"]))
    add("- 批准：%s ；未批：%s" % ("、".join(decision["tiers_approved"]),
                                "、".join(decision["tiers_not_approved"])))
    add("- t8 状态：%s" % decision["t8_status"])
    add("")
    add("## 1. 强制分段：pilot 8 腿")
    add("")
    staging = decision["staging"]
    add("- 分子：%s" % "、".join("%s %s" % (i, n) for i, n in zip(
        staging["pilot_molecules"], staging["pilot_molecule_names"])))
    add("- 腿（每分子 4 条，共 %d 条，约 %.0f core-h）：" % (
        staging["pilot_n_legs"], staging["pilot_estimated_core_hours"]))
    for leg in staging["pilot_legs"]:
        add("  - %s" % leg)
    add("- 继续门槛：%s" % staging["continue_gate"])
    add("- 超限处置：%s" % staging["overrun_rule"])
    add("- 理由：%s" % staging["rationale"])
    add("")
    add("## 2. 配额纪律")
    add("")
    for key, value in decision["quota_rules"].items():
        add("- `%s`：%s" % (key, value))
    add("")
    add("## 3. 四项答复")
    add("")
    for item in payload["answers_to_requests"]:
        add("### %s. %s" % (item["request_id"], item["topic"]))
        add("")
        add("裁决：%s" % item["ruling"])
        add("")
        add("要求：")
        add("")
        for requirement in item["requirements"]:
            add("- %s" % requirement)
        add("")
    add("## 4. pin：规范内容哈希 vs 提交字节哈希")
    add("")
    add("要求：%s" % payload["pin_requirements"]["requirement"])
    add("")
    add("原因：%s" % payload["pin_requirements"]["why"])
    add("")
    for step in payload["pin_requirements"]["implementation"]:
        add("- %s" % step)
    add("")
    add("| 对象 | 规范内容哈希 | 文件字节 sha256 | bytes | CRLF 行 |")
    add("| --- | --- | --- | --- | --- |")
    add("| manifest v1（授权后） | `%s` | `%s` | %d | %d |" % (
        pins["manifest"]["canonical_content_hash"], pins["manifest"]["file_sha256"],
        pins["manifest"]["bytes"], pins["manifest"]["lines_crlf"]))
    add("| status audit v1 | （见 json，无自报哈希） | `%s` | %d | %d |" % (
        pins["status_audit"]["file_sha256"], pins["status_audit"]["bytes"],
        pins["status_audit"]["lines_crlf"]))
    add("")
    amendment = pins["manifest_approved_version"]["amendment"]
    add("授权前版本（Lead 重算核验）：`%s`；腿清单哈希 `%s`。" % (
        pins["manifest_approved_version"]["canonical_content_hash"],
        pins["manifest_approved_version"]["legs_canonical_hash"]))
    add("")
    add("本次补写是 **%s**：新增 %s；范围未变（%s）。" % (
        amendment["kind"], "、".join(amendment["added"]), amendment["proof"]))
    add("")
    add("## 5. 复算")
    add("")
    for key, value in payload["reproduction"].items():
        add("- `%s`：%s" % (key, value))
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只构建并打印摘要，不写文件")
    args = parser.parse_args(argv)

    payload = build()
    markdown = render_markdown(payload)
    if args.check:
        print(json.dumps(payload["pins"]["manifest"], ensure_ascii=False, indent=2))
        return 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path = OUT_DIR / "wp3_authorization_v1.json"
    md_path = OUT_DIR / "wp3_authorization_v1.md"
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print("manifest canonical=%s" % payload["pins"]["manifest"]["canonical_content_hash"])
    print("manifest file_sha256=%s" % payload["pins"]["manifest"]["file_sha256"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
