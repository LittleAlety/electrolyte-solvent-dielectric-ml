"""WP4 授权记录 v1 + Stage A 作业包清单。

把 Lead 2026-11-26 的四项裁决落成可机读、可复算的入库文件，并把"批准了什么、
分段条件是什么、配额纪律是什么、哪些前置协议还没签"写清楚——否则下一次提交
没人能复算。

Lead 裁决（原文要点）
--------------------
1) 预算批准，强制两段：总额上限 194.8 core-h（中位）；360.1 p90 仅作应急、需再次报批。
   Stage A（先跑）：DEC/SL/DME/DOL 四分子的 [LiM]0 四腿（约 43 core-h）+ xTB ESP_min（秒级）。
   Stage B（Stage A 实测在模型 +25% 内才继续）：其余 8 条 [LiM]0 + 5 腿 motif 核查 + C16 rescreen。
   超出则回报重估，不得自行续投。
2) C17 元数据修正：批准、零计算，已并入 t5 由 wp0 执行。
3) C04：维持 HOLD、禁止加算，已并入 t5。
4) PC 补方法轴：批准，已并入 t6 由 wp1 执行（PC 4 主态 × S2/S4，单点级）。
   等 PC 的 method band 出来后，WP4 再把 Top-3/4 边界从 unresolved 升级为确定结论。

配额纪律（同 WP3）：不抢占/不取消 b742；≤4 并发腿（≤16 CPU）；提交前核对
squeue/sacctmgr 实测占用。

本脚本零新增电子结构计算，也不提交任何作业。
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import orca_c1 as oc  # noqa: E402

REPO = HERE.parents[1]
OUT = REPO / "outputs" / "physics_completion" / "li_coordination"
MOTIF_REQ = OUT / "motif_budget_request.json"
FLIP_MAN = OUT / "flip_certification_manifest.json"
PACKAGE_DIR = REPO / "work" / "wp4_li_m0_v1"

DECISION_DATE = "2026-11-26"
STAGE_A_MOLECULES = (("C03", "DEC"), ("C14", "SL"), ("C08", "DME"), ("C09", "DOL"))
TOTAL_CAP_MEDIAN = 194.8
TOTAL_CAP_P90_EMERGENCY = 360.1
STAGE_A_CORE_HOURS = 43.3          # 4 x measured median 10.824
PROTOCOL = "wB97X-D4 def2-TZVPD SMD(acetonitrile) TightSCF SlowConv, Opt VeryTightOpt then AnFreq"


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical(obj) -> str:
    return hashlib.sha256(json.dumps(obj, ensure_ascii=False, sort_keys=True,
                                     separators=(",", ":")).encode("utf-8")).hexdigest()


def pilot_reduced(name):
    p = REPO / "outputs" / "week5" / "c1" / name / ("%s_m1_reduced_opt.xyz" % name)
    return p if p.is_file() else None


def plus_geometry(name):
    p = REPO / "work" / "wp2prod" / name / "LiM_plus" / ("%s_LiM_plus_opt.xyz" % name)
    return p if p.is_file() else None


def main():
    motif_req = json.loads(MOTIF_REQ.read_text(encoding="utf-8"))
    flip_man = json.loads(FLIP_MAN.read_text(encoding="utf-8"))

    # ---------------------------------------------------------------- Stage A
    PACKAGE_DIR.mkdir(parents=True, exist_ok=True)
    jobs = []
    for mol_id, name in STAGE_A_MOLECULES:
        pilot = pilot_reduced(name)
        if pilot is not None:
            start, kind = pilot, "pilot_LiM0_optimum"
        else:
            start, kind = plus_geometry(name), "production_LiM_plus_optimum"
        if start is None:
            jobs.append({"mol_id": mol_id, "name": name, "state": "LiM_0",
                         "status": "start_geometry_missing"})
            continue
        leg_dir = PACKAGE_DIR / name / "LiM_0"
        leg_dir.mkdir(parents=True, exist_ok=True)
        geom = leg_dir / "geom.xyz"
        geom.write_bytes(start.read_bytes())
        inp = leg_dir / "job.inp"
        inp.write_text(
            "! wB97X-D4 def2-TZVPD TightSCF SlowConv SMD(acetonitrile)\n"
            "%maxcore 2000\n"
            "%pal nprocs 4 end\n"
            "%scf MaxIter 300 end\n"
            "%geom\n  MaxIter 300\n  Convergence VeryTight\nend\n"
            "* xyzfile 0 2 geom.xyz\n",
            encoding="utf-8", newline="\n")
        freq_inp = leg_dir / "job_freq.inp"
        freq_inp.write_text(
            "! wB97X-D4 def2-TZVPD AnFreq TightSCF SlowConv SMD(acetonitrile)\n"
            "%maxcore 2000\n"
            "%pal nprocs 4 end\n"
            "%scf MaxIter 300 end\n"
            "* xyzfile 0 2 job.xyz\n",
            encoding="utf-8", newline="\n")
        jobs.append({
            "mol_id": mol_id, "name": name, "state": "LiM_0",
            "charge": 0, "multiplicity": 2,
            "start_geometry": str(start.relative_to(REPO)).replace("\\", "/"),
            "start_sha256": sha256_of(start),
            "start_kind": kind,
            "opt_input": str(inp.relative_to(REPO)).replace("\\", "/"),
            "opt_input_sha256": sha256_of(inp),
            "freq_input": str(freq_inp.relative_to(REPO)).replace("\\", "/"),
            "freq_input_sha256": sha256_of(freq_inp),
            "protocol": PROTOCOL,
            "cores": 4,
            "estimated_core_hours": 10.824,
            "qc_required": ["five geometry thresholds (v3.0 §7.3)",
                            "no imaginary mode", "spin <S**2> and Li spin share",
                            "connectivity + Li donor", "identity class per WP4 v3 rules"],
            "status": "prepared_awaiting_driver_decision",
        })

    authorization = {
        "schema_version": "wp4-authorization-1.0",
        "generator": "scripts/wp4_li_coordination/build_wp4_authorization_v1.py",
        "decision": {
            "approver": "lead",
            "decision_date": DECISION_DATE,
            "scope": ("WP4 motif/reduction budget, two mandatory stages; C17 metadata fix; "
                      "C04 hold; PC method band"),
        },
        "budget": {
            "total_cap_core_hours_median": TOTAL_CAP_MEDIAN,
            "total_cap_core_hours_p90": TOTAL_CAP_P90_EMERGENCY,
            "p90_status": "emergency only; a further approval is required before using it",
            "stage_a": {
                "scope": "4 [LiM]0 legs (DEC/SL/DME/DOL) + xTB ESP_min",
                "core_hours_estimate": STAGE_A_CORE_HOURS,
                "core_hours_basis": "4 x measured median 10.824 core-h per finished Li leg",
                "esp_min": {
                    "status": "EXECUTED",
                    "new_electronic_structure": "none",
                    "how": ("orca_vpot on the existing production M_tzvpd (or M) wavefunction; "
                            "6/12 molecules had a kept wavefunction, 6 are fail-visible as "
                            "wavefunction_not_kept"),
                    "outputs": ["esp_site_basicity.csv", "esp_site_basicity.json"],
                },
                "dft_legs": {
                    "status": "PREPARED_NOT_SUBMITTED",
                    "package_dir": str(PACKAGE_DIR.relative_to(REPO)).replace("\\", "/"),
                    "n_legs": len([j for j in jobs if j.get("status", "").startswith("prepared")]),
                    "blocking_protocol_items": [
                        "P1: the frozen production driver lists four states; a LiM_0 state must be "
                        "added (or a WP4 driver written).  Changing a frozen driver needs a sign-off.",
                        "P2: the starting-geometry rule for [LiM]0 must be accepted: pilot [LiM]0 "
                        "optimum where it exists, else the molecule's own production [LiM]+ geometry "
                        "(the reduced state shares the 1+ connectivity; no chaining into another "
                        "state's ensemble).",
                    ],
                },
            },
            "stage_b": {
                "condition": ("only if the measured Stage A cost stays within +25% of the model "
                              "(43.3 core-h); otherwise report and re-estimate, never continue by "
                              "oneself"),
                "scope": ["8 remaining [LiM]0 legs",
                          "5 motif-check DFT legs (C03|LiM_plus, C09|LiM_2plus, C14|LiM_2plus, "
                          "C17|LiM_plus, C17|LiM_2plus)",
                          "C16|AN|LiM_2plus targeted re-screen + 1 DFT leg"],
                "core_hours_estimate_median": 151.5,
            },
        },
        "quota_discipline": {
            "do_not_preempt": "b742 (16 CPU in GrpTRES)",
            "max_concurrent_legs": 4,
            "cpu_ceiling": 16,
            "before_submit": ["check squeue/sacctmgr actual occupancy",
                              "record the package content hash in the submission record",
                              "one immutable run directory per job with input+log+sha256"],
        },
        "other_rulings": {
            "C17": {"ruling": "approved, zero computation", "owner": "wp0 / t5",
                    "conditions": ("versioned metadata fix (old/new, evidence SHA 0fa42c38..., "
                                   "scope); keep old bytes; never silently overwrite the frozen ledger"),
                    "effect": "C17 moves from HOLD to explained-and-corrected"},
            "C04": {"ruling": "hold maintained, no computation", "owner": "wp0 / t5",
                    "conditions": ("zero-computation reconciliation of which record is authoritative; "
                                   "until resolved use the conservative reading (QC failed / same basin)")},
            "PC_method_band": {"ruling": "approved, single points only", "owner": "wp1 / t6",
                               "scope": "PC x 4 main states x S2/S4, ~8-16 SP, ~0.068 core-h/SP",
                               "follow_up": ("when the PC band lands, WP4 upgrades the Top-3/4 "
                                             "boundary from unresolved to a decidable verdict per the "
                                             "pre-registered rule in WP4_addendum §9")},
        },
        "pins": {
            "motif_budget_request_canonical": canonical(motif_req),
            "motif_budget_request_file_sha256": sha256_of(MOTIF_REQ),
            "flip_certification_manifest_canonical": canonical(flip_man),
            "flip_certification_manifest_file_sha256": sha256_of(FLIP_MAN),
            "note": ("the JSON file sha256 cannot be written inside the file it hashes; it is "
                     "recorded here and the canonical (newline-independent) hash is self-reported "
                     "by the manifest"),
        },
        "stage_a_jobs": jobs,
        "submitted_jobs": 0,
        "status": "authorized_stage_a_esp_executed_dft_prepared",
    }
    (OUT / "wp4_authorization_v1.json").write_text(
        json.dumps(authorization, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = [
        "# WP4 授权记录 v1（Lead 2026-11-26 裁决）",
        "",
        "> 由 `scripts/wp4_li_coordination/build_wp4_authorization_v1.py` 生成；**零新增电子结构计算、未提交任何作业**。",
        "",
        "## 1. 预算：批准，强制两段",
        "",
        "| 项 | 值 |",
        "|---|---|",
        "| 总额上限（中位） | **%.1f core-h** |" % TOTAL_CAP_MEDIAN,
        "| p90 | %.1f core-h，**仅应急、需再次报批** |" % TOTAL_CAP_P90_EMERGENCY,
        "| Stage A | 4 条 `[LiM]⁰`（DEC/SL/DME/DOL）+ xTB ESP_min；约 **%.1f core-h**（4 × 实测中位 10.824） |" % STAGE_A_CORE_HOURS,
        "| Stage B | 仅当 Stage A 实测在模型 +25% 内：余 8 条 `[LiM]⁰` + 5 腿 motif 核查 + C16 重筛（约 151.5 core-h）；超出则回报重估、不得自行续投 |",
        "",
        "### Stage A 执行状态",
        "",
        "| 子项 | 状态 | 说明 |",
        "|---|---|---|",
        "| xTB/ESP 位点 | **已执行** | 用 `orca_vpot` 读**既有生产波函数**（零新增 SCF）：6/12 分子有保留的 `.gbw`，另 6 个 fail-visible 记 `wavefunction_not_kept`。产物 `esp_site_basicity.{csv,json}` |",
        "| 4 条 `[LiM]⁰` DFT 腿 | **已备包、未提交** | 输入/几何/清单在 `work/wp4_li_m0_v1/`，逐腿 sha256；等两个协议项签核（见下） |",
        "",
        "**两个待签的协议项（fail-closed，不自行越过）：**",
        "",
        "1. **P1 驱动**：冻结的生产驱动 `run_wp2_production.py` 的 `STATES` 只有四个态；新增 `LiM_0` 需改冻结驱动或另写 WP4 驱动 —— 改冻结驱动需要签核。",
        "2. **P2 起点规则**：`[LiM]⁰` 的起点 = 该分子 pilot 的 `[LiM]⁰` 最优点（若有；SL/DME/DOL），否则用该分子**自己的生产 `[LiM]⁺` 几何**（DEC；还原态与 1+ 同连接性，且不链入其它态的系综）。",
        "",
        "## 2. 配额纪律（同 WP3）",
        "",
        "- **不抢占、不取消 b742**（16 CPU GrpTRES）；",
        "- **≤4 并发腿（≤16 CPU）**；",
        "- 提交前核对 `squeue` / `sacctmgr` 实测占用；",
        "- 每作业一个不可变运行目录，保留输入 + 日志 + sha256。",
        "",
        "## 3. 其余三项裁决",
        "",
        "| 事项 | 裁决 | 归属 | 条件 |",
        "|---|---|---|---|",
        "| C17 元数据修正 | 批准，**零计算** | wp0 / t5 | 版本化修正（old/new、证据 SHA `0fa42c38…`、生效范围），保留旧字节，不得静默覆盖冻结账本；修正后从 HOLD 降为「已解释并修正」 |",
        "| C04 | **维持 HOLD，禁止加算** | wp0 / t5 | 先做零计算对账判定哪条记录权威；未解前采保守读法（QC failed / 同盆地） |",
        "| PC 补方法轴 | 批准，**单点级** | wp1 / t6 | PC 4 主态 × S2/S4（约 8–16 SP，约 0.068 core-h/SP），不重算几何、不做 Opt/Freq |",
        "",
        "## 4. pin",
        "",
        "| 对象 | canonical 内容哈希 | 文件字节 sha256 |",
        "|---|---|---|",
        "| `motif_budget_request.json` | `%s` | `%s` |" % (
            authorization["pins"]["motif_budget_request_canonical"],
            authorization["pins"]["motif_budget_request_file_sha256"]),
        "| `flip_certification_manifest.json` | `%s` | `%s` |" % (
            authorization["pins"]["flip_certification_manifest_canonical"],
            authorization["pins"]["flip_certification_manifest_file_sha256"]),
        "",
        "## 5. Stage A 作业清单",
        "",
        "| 分子 | 态 | q/m | 起点 | 起点类型 | 预计 core-h | 状态 |",
        "|---|---|---|---|---|---|---|",
    ]
    for j in jobs:
        if not j.get("start_geometry"):
            lines.append("| %s | LiM_0 | 0/2 | — | — | — | %s |" % (j["name"], j["status"]))
            continue
        lines.append("| %s | LiM_0 | 0/2 | `%s` | %s | %.3f | %s |"
                     % (j["name"], j["start_geometry"], j["start_kind"],
                        j["estimated_core_hours"], j["status"]))
    lines += [
        "",
        "## 6. 等 PC method band 到位后的升级规则（预注册）",
        "",
        "见 `WP4_addendum_flip_cases.md` §9 / 主报告 §6.2：当 t6 给出 PC 的 S2/S4 band 后，",
        "Top-3/4 边界（EC 8.7520 vs PC 8.5583，间距 0.1937 eV）按以下规则升级：",
        "",
        "* 若 `h_method(PC) + h_other(EC 的实测 band) < 0.1937 eV` → 边界**可判**（EC 在 Top-3）；",
        "* 否则 → 边界**不可判**，Top-k 结论继续报 unresolved，并给出实测的 band 数值。",
        "",
        "在该 band 到位之前，主报告的 Top-3/4 结论保持 **unresolved**。",
        "",
    ]
    (OUT / "wp4_authorization_v1.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("authorization written;", len([j for j in jobs if j.get("start_geometry")]), "stage-A jobs prepared")
    for j in jobs:
        print("  %-5s %-14s %s -> %s" % (j["name"], j.get("start_kind", j.get("status")),
                                         j.get("start_geometry", ""), j.get("status", "")))
    print("package dir:", PACKAGE_DIR)


if __name__ == "__main__":
    main()
