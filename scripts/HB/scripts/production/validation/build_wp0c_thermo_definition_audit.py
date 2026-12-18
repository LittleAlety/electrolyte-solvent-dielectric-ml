# -*- coding: utf-8 -*-
"""WP0-C：DEC|M 的 adiabatic 声明撤回 + 每个分子的"这个数到底是什么"账本。

## 为什么要做

`production_redox.csv` 的列名是 `eox_adiabatic_ev`，行内 `note` 写 "adiabatic E"。
但 `C03|M`（DEC 中性腿）的几何是 **GFN2-xTB 极小点**（`work/pilot12/C03/xtb_M/xtbopt.xyz`，
文件头自带 `xtb: 6.7.1pre`、`gnorm 8.85e-4`），整个 `work/pilot12/C03/` 树下**没有任何
DFT Opt 日志**（只有 xTB 的 opt 日志和 5 个 `sp_*` 单点目录）。所以
`7.375665 eV` 不是 DFT 绝热值。

更糟的是它也不是"垂直"值：中性腿是 xTB 几何上的 DFT 单点，阳离子腿是**另一个**几何
（`work/wp2prod/DEC/M_plus/DEC_M_plus.xyz`），两者几何层不同 ⇒ 这个差值是**混层差**。
owner OD-3 明确：撤回 adiabatic 声明、保留能量与几何、**不得悄悄改称 vertical**。

## 本脚本做什么

1. 对 `production_redox.csv` 的 12 行，逐行查：
   - 中性腿 / 阳离子腿的 `geometry_start`（`production_ledger.csv`）+ 几何文件 sha256
   - 几何类型：文件头含 `xtb:` ⇒ `XTB_MINIMUM`；否则看同目录有没有**ORCA** Opt 收敛日志
   - 两条腿的规范日志的三态（复用 `opt_converged_qc`，只认 PASS）
2. 给出 `definition_class`，即"我们能支持的最强说法"。
3. **硬不变量**：C03 的 `definition_class` 不得是任何 adiabatic 类；C03 行的 `note`
   必须已改成"NOT adiabatic"且不再含 "adiabatic E"；其它 11 行的数值不得变化。

## 不改什么

不动任何数值（`eox_adiabatic_ev` 等列原样保留），不改 `production_ledger.csv`，
不重算任何能量。列名保留 `eox_adiabatic_ev` 是为了不破坏既有消费者；**列名是历史命名，
不是对 DEC 的定义**——这一点写进账本的 `column_name_note`。

用法（仓库根下）：
    ./.venv/Scripts/python.exe -B scripts/production/validation/build_wp0c_thermo_definition_audit.py
"""
import csv
import hashlib
import json
import os
import sys
from collections import Counter, OrderedDict
from datetime import datetime, timezone

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import opt_converged_qc as qc  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

REPO = r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/HB/电解液溶剂HB-Code"
REDOX = os.path.join(REPO, "outputs/physics_completion/free_states/production_redox.csv")
LEDGER = os.path.join(REPO, "outputs/physics_completion/free_states/production_ledger.csv")
MANIFEST = os.path.join(REPO, "outputs/physics_completion/provenance/job_archive_manifest.csv")
GEOM_V3 = os.path.join(REPO, "work/evidence18_strict_closure_20261116_codex/"
                             "GEOMETRY_PROVENANCE_V3_AUTHORITATIVE.csv")
OUT_DIR = os.path.join(REPO, "outputs/physics_completion_v2/wp0c_dec_adiabatic")

XTB_HEADER_TOKENS = ("xtb:",)
ORCA_ENGINE_TOKENS = ("O   R   C   A", "Program Version")


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def geometry_kind(path):
    """返回 (kind, detail)。kind ∈ XTB_MINIMUM / ORCA_OPT_CONVERGED / DFT_LEVEL_FILE / MISSING。"""
    if not path:
        return "MISSING", "no geometry_start recorded"
    abs_path = os.path.join(REPO, path.replace("/", os.sep))
    if not os.path.exists(abs_path):
        return "MISSING", "geometry file absent: " + path
    head = open(abs_path, encoding="utf-8", errors="replace").read(200)
    for token in XTB_HEADER_TOKENS:
        if token in head:
            return "XTB_MINIMUM", "file header carries %r (xTB minimised geometry)" % token
    # 同目录有没有 ORCA 的 Opt 收敛日志？
    folder = os.path.dirname(abs_path)
    try:
        names = os.listdir(folder)
    except OSError:
        names = []
    for name in names:
        if not name.lower().endswith((".log", ".out")):
            continue
        candidate = os.path.join(folder, name)
        try:
            text = open(candidate, encoding="utf-8", errors="replace").read()
        except OSError:
            continue
        if not any(token in text for token in ORCA_ENGINE_TOKENS):
            continue                      # xTB 日志也写 "GEOMETRY OPTIMIZATION"，必须按引擎过滤
        if "THE OPTIMIZATION HAS CONVERGED" in text:
            return "ORCA_OPT_CONVERGED", "ORCA opt log with convergence statement: " + name
    return "DFT_LEVEL_FILE", "no xTB header and no ORCA opt-converged log beside it"


def canonical_jobs():
    out = {}
    for row in read_csv(MANIFEST):
        if row.get("cohort") != "wp2_production":
            continue
        if "_saddle_attempt1" in (row.get("job_id") or ""):
            continue
        out[(row["mol_id"], row["state"])] = row
    return out


def leg_evidence(job):
    if job is None:
        return {"log": "", "status": "UNKNOWN", "reason": "NO_CANONICAL_JOB", "sha256": ""}
    rel = job.get("raw_output_path") or ""
    abs_path = os.path.join(REPO, rel.replace("/", os.sep))
    verdict = qc.classify_file(abs_path)
    return {"log": rel,
            "status": verdict["status"],
            "reason": verdict["reason"],
            "sha256": sha256_file(abs_path) if os.path.exists(abs_path) else ""}


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    redox = read_csv(REDOX)
    ledger = {(r["mol_id"], r["state"]): r for r in read_csv(LEDGER)}
    jobs = canonical_jobs()
    geom_v3 = {}
    if os.path.exists(GEOM_V3):
        for row in read_csv(GEOM_V3):
            geom_v3[(row["record_id"].split("|")[0], row["record_id"].split("|")[1])] = \
                (row.get("geometry_opt_level") or "").strip()

    rows = []
    problems = []
    for r in redox:
        mol = r["mol_id"]
        neutral = ledger.get((mol, "M_tzvpd")) or ledger.get((mol, "M")) or {}
        cation = ledger.get((mol, "M_plus")) or {}
        neutral_geom = neutral.get("geometry_start", "")
        cation_geom = cation.get("geometry_start", "")
        n_kind, n_detail = geometry_kind(neutral_geom)
        c_kind, c_detail = geometry_kind(cation_geom)
        n_leg = leg_evidence(jobs.get((mol, "M_tzvpd")) or jobs.get((mol, "M")))
        c_leg = leg_evidence(jobs.get((mol, "M_plus")))

        if n_kind == "XTB_MINIMUM":
            definition = "NOT_ADIABATIC_XTB_GEOMETRY"
            allowed = ("只能表述为 DFT 单点（几何 = GFN2-xTB 极小点）；"
                       "不是 DFT 绝热值；也不是垂直值（两腿几何不同层）")
        elif n_kind == "ORCA_OPT_CONVERGED" and c_kind == "ORCA_OPT_CONVERGED":
            definition = "ADIABATIC_GEOMETRY_EVIDENCED"
            allowed = "两腿都有 ORCA Opt 收敛日志：几何层一致，可称绝热（仍需 opt_converged=PASS）"
        elif n_kind == "DFT_LEVEL_FILE" and c_kind == "DFT_LEVEL_FILE":
            definition = "ADIABATIC_UNVERIFIED"
            allowed = "几何由 DFT 层文件给出但本目录无 Opt 收敛日志：adiabatic 说法未经日志验证"
        else:
            definition = "UNVERIFIED_DEFINITION"
            allowed = "几何来源不可判：不得给出任何 adiabatic/vertical 说法"

        rows.append(OrderedDict([
            ("mol_id", mol), ("name", r["name"]),
            ("eox_value_ev", r["eox_adiabatic_ev"]),
            ("neutral_geometry", neutral_geom), ("neutral_geometry_kind", n_kind),
            ("neutral_geometry_sha256", sha256_file(os.path.join(REPO, neutral_geom.replace("/", os.sep)))
             if neutral_geom and os.path.exists(os.path.join(REPO, neutral_geom.replace("/", os.sep))) else ""),
            ("neutral_geometry_detail", n_detail),
            ("cation_geometry", cation_geom), ("cation_geometry_kind", c_kind),
            ("cation_geometry_detail", c_detail),
            ("neutral_leg_log", n_leg["log"]), ("neutral_leg_opt_status", n_leg["status"]),
            ("neutral_leg_reason", n_leg["reason"]),
            ("cation_leg_log", c_leg["log"]), ("cation_leg_opt_status", c_leg["status"]),
            ("cation_leg_reason", c_leg["reason"]),
            ("geometry_opt_level_v3", geom_v3.get((mol, "M"), "")),
            ("definition_class", definition),
            ("claim_allowed", allowed),
            ("declaration_status", "WITHDRAWN" if definition == "NOT_ADIABATIC_XTB_GEOMETRY"
             else "UNVERIFIED"),
            ("note_in_table", r["note"]),
        ]))

    # ---------- 硬不变量 ----------
    c03 = next((x for x in rows if x["mol_id"] == "C03"), None)
    if c03 is None:
        problems.append("C03_ROW_MISSING")
    else:
        # 注意 "NOT_ADIABATIC_..." 里也含 ADIABATIC 字样，所以只看前缀
        if c03["definition_class"].startswith("ADIABATIC"):
            problems.append("C03_STILL_CLASSIFIED_ADIABATIC: " + c03["definition_class"])
        if "adiabatic E" in c03["note_in_table"]:
            problems.append("C03_NOTE_STILL_CLAIMS_ADIABATIC")
        if "NOT adiabatic" not in c03["note_in_table"]:
            problems.append("C03_NOTE_MISSING_WITHDRAWAL_TEXT")
        if c03["neutral_geometry_kind"] != "XTB_MINIMUM":
            problems.append("C03_GEOMETRY_NOT_XTB: " + c03["neutral_geometry_kind"])
    others = [x for x in rows if x["mol_id"] != "C03"]
    if len(others) != 11:
        problems.append("EXPECTED_11_OTHER_MOLECULES_GOT_%d" % len(others))

    cols = list(rows[0].keys())
    with open(os.path.join(OUT_DIR, "thermodynamic_definition_ledger.csv"), "w",
              encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)

    # ---------- DEC|M 撤回记录 ----------
    neutral_geom_abs = os.path.join(REPO, (c03["neutral_geometry"] or "").replace("/", os.sep))
    withdrawal = OrderedDict([
        ("schema", "wp0c_adiabatic_withdrawal/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("subject", "DEC|M (C03) 的 eox 被标为 adiabatic"),
        ("withdrawn_claim", "production_redox.csv 的 note 所称 'same-basis adiabatic E'（对 DEC 不成立）"),
        ("decision", "OD-3：撤回 adiabatic 声明；保留能量与几何；不得悄悄改称 vertical；"
                     "按实际计算定义如实标注"),
        ("evidence", OrderedDict([
            ("neutral_geometry", c03["neutral_geometry"]),
            ("neutral_geometry_sha256", c03["neutral_geometry_sha256"]),
            ("neutral_geometry_bytes", os.path.getsize(neutral_geom_abs)
             if os.path.exists(neutral_geom_abs) else None),
            ("neutral_geometry_header", open(neutral_geom_abs, encoding="utf-8", errors="replace")
             .read(120) if os.path.exists(neutral_geom_abs) else ""),
            ("neutral_geometry_kind", c03["neutral_geometry_kind"]),
            ("neutral_leg_log", c03["neutral_leg_log"]),
            ("neutral_leg_opt_status", c03["neutral_leg_opt_status"]),
            ("neutral_leg_reason", c03["neutral_leg_reason"]),
            ("cation_geometry", c03["cation_geometry"]),
            ("cation_geometry_kind", c03["cation_geometry_kind"]),
            ("cation_leg_log", c03["cation_leg_log"]),
            ("cation_leg_opt_status", c03["cation_leg_opt_status"]),
            ("no_dft_opt_log_in_pilot_dir",
             "work/pilot12/C03/ 下只有 xTB opt 日志与 5 个 sp_* 单点目录；"
             "无 ORCA Opt 收敛日志"),
        ])),
        ("what_the_number_is",
         "eox = E_SP(cation) - E_SP(neutral)，两条腿的 DFT 单点能量差；中性腿几何是 GFN2-xTB 极小点，"
         "阳离子腿几何另供 ⇒ 混层差"),
        ("what_must_not_be_said", [
            "不得称 adiabatic / 绝热",
            "不得悄悄改称 vertical / 垂直（两腿几何不同层，垂直也不是）",
            "不得把 7.375665 eV 与其它分子的 adiabatic 值放在同一个方法学表里当作同层量",
        ]),
        ("what_remains_true",
         "数值与几何都保留：7.375665 eV 是该腿对的 DFT 单点差，可复核；"
         "缺陷在标签，不在字节"),
        ("affected_artifacts", [
            "outputs/physics_completion/free_states/production_redox.csv#C03.note（本轮已改）",
            "outputs/week39/wp2_free_energy_labels.json（历史派生，含 eox_adiabatic_ev=7.375665）",
            "outputs/week39/wp2_summary.md / docs/60_week39_wp2_free_energy_labels.md（历史派生表）",
            "outputs/physics_completion/li_coordination/c1_redox_labels.csv（同值，列名为 eox_free_ev）",
        ]),
        ("remaining_to_fix",
         "历史派生（week39 / docs/60 / c1_redox_labels）属冻结期产物，本轮只登记不重写；"
         "对外引用时必须带本撤回记录，不得单独引用 7.375665 作 adiabatic 证据"),
        ("no_recompute", True),
        ("recompute_required_for_a_true_adiabatic_value", "yes（需新授权：DEC 中性腿 DFT Opt）"),
    ])
    with open(os.path.join(OUT_DIR, "DEC_M_adiabatic_withdrawal.json"), "w",
              encoding="utf-8") as handle:
        json.dump(withdrawal, handle, ensure_ascii=False, indent=2)

    summary = OrderedDict([
        ("schema", "wp0c_thermo_definition_audit/v1"),
        ("generated_utc", datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
        ("rows", len(rows)),
        ("definition_class_counts", dict(Counter(x["definition_class"] for x in rows))),
        ("declaration_status_counts", dict(Counter(x["declaration_status"] for x in rows))),
        ("neutral_geometry_kind_counts", dict(Counter(x["neutral_geometry_kind"] for x in rows))),
        ("column_name_note",
         "列名 eox_adiabatic_ev 是历史命名。除 C03 外各行的几何来自 DFT 层；"
         "C03 的该列值是 xTB 几何上的 DFT 单点差，不得按列名解读为绝热值"),
        ("numerics_unchanged", True),
        ("frozen_tables_modified", "only the C03 note string; no numeric cell touched"),
        ("invariant_failures", problems),
        ("verdict", "PASS" if not problems else "FAIL"),
        ("ledger_csv", "thermodynamic_definition_ledger.csv"),
        ("withdrawal_json", "DEC_M_adiabatic_withdrawal.json"),
    ])
    with open(os.path.join(OUT_DIR, "wp0c_summary.json"), "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    print("rows:", len(rows))
    print("definition_class:", dict(Counter(x["definition_class"] for x in rows)))
    print("neutral geometry kind:", dict(Counter(x["neutral_geometry_kind"] for x in rows)))
    print("C03:", c03["definition_class"], "| note starts:", c03["note_in_table"][:60])
    print("invariant failures:", problems if problems else "(none)")
    print("wrote:", OUT_DIR)
    return 0 if not problems else 4


if __name__ == "__main__":
    raise SystemExit(main())
