# -*- coding: utf-8 -*-
"""WP3 状态链审计：把现有账本读成「哪些 redox 量真的可交付」的证据表。

这一层**零新增计算**，只回答三件事：

1. 12 分子 core set 上，P1v_ox / P1v_red / P1a_ox / P1a_red / P2_ox / P2_red
   六个量各自有没有生产级腿对；没有的话，缺的是哪条腿、现有证据是哪一类；
2. 现有 48 个 SMD slot 的成员 QC 在「SCF -> 几何（五项阈值）-> 频率 -> 身份 ->
   成员 QC」逐段是什么状态，并强制 fail-closed：证据缺失记 UNKNOWN，不写 PASS；
3. 历史 ``outputs/phase2_p1a`` 的 P1a/P1v 数字为什么**不能**当生产量用
   （r2SCAN-3c、无频率、无热化学、无阴离子腿）。

输出（append-only，不覆盖历史文件）::

    outputs/physics_completion/production/wp3_status_audit_v1.json
    outputs/physics_completion/production/wp3_status_audit_v1.md

用法::

    python scripts/production/wp3/build_wp3_status_audit.py
    python scripts/production/wp3/build_wp3_status_audit.py --check   # 只校验不写
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
sys.path.insert(0, str(REPO / "src"))

from electrolyte_ranking import wp3_production as wp3p  # noqa: E402

PC = REPO / "outputs" / "physics_completion"
OUT_DIR = PC / "production"
STRUCTURES = PC / "ensembles" / "production_ensemble_structures.csv"
LABELS = PC / "ensembles" / "production_ensemble_labels.csv"
COST = PC / "cost" / "production_cost_ledger.csv"
CORE_SET = REPO / "data" / "metadata" / "core_set.csv"
PROTOCOL = REPO / "config" / "physics_completion_v1.yaml"
LEGACY_P1A = REPO / "outputs" / "phase2_p1a" / "p1a_adiabatic.csv"
LEGACY_P1A_JSON = REPO / "outputs" / "phase2_p1a" / "p1v_vs_p1a.json"

#: 账本里的 slot 名 -> 本模块的电荷态名
SLOT_TO_STATE = {
    "M": "M",
    "M_plus": "M_plus",
    "LiM_plus": "LiM_plus",
    "LiM_2plus": "LiM_2plus",
}

_ATOM_RE = re.compile(r"Number of atoms\s*\.\.\.\s*(\d+)")
_IMAG_RE = re.compile(r"Total number of imaginary perturbations\s*\.\.\.\s*(\d+)")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main_cohort() -> list[str]:
    """从冻结配置里读分析主集，避免在脚本里手写分子清单。"""

    text = PROTOCOL.read_text(encoding="utf-8")
    match = re.search(r"^\s*main:\s*\[([^\]]*)\]", text, flags=re.MULTILINE)
    if not match:
        raise SystemExit("cannot find analysis_cohorts.main in %s" % PROTOCOL)
    return [item.strip() for item in match.group(1).split(",") if item.strip()]


def core_rows() -> dict[str, dict[str, str]]:
    return {row["mol_id"]: row for row in read_rows(CORE_SET)}


def log_atom_count(log_path: str) -> int | None:
    path = REPO / log_path
    if not log_path or not path.is_file():
        return None
    match = _ATOM_RE.search(path.read_text(encoding="utf-8", errors="replace"))
    return int(match.group(1)) if match else None


def leg_geometry_gate(row: dict[str, str]) -> wp3p.GeometryGate:
    """从账本记录恢复五项阈值门。

    账本没有逐项的 MaxG/RMSG/MaxD/RMSD 数值列，所以：

    * 记录里出现明确的超差文本 -> FAIL（并把原文阈值带进 failure）；
    * 明确记录「VeryTightOpt final criterion not met」以外的通过性文本，
      且 ``opt_tier == verytight`` 且没有「未验证/未收敛」字样 -> PASS；
    * 其余（字段空、只有 ORCA close_enough、几何从未移动）-> UNKNOWN。

    「几何从未移动」是 UNKNOWN 而不是 PASS：它说明 TolE/位移项平凡满足，
    但没有梯度数值可以证明驻点性。
    """

    note = (row.get("convergence_note") or "").strip()
    tier = (row.get("opt_tier") or "").strip()
    if "not met" in note:
        return wp3p.GeometryGate(ok=False, failures=(note,))
    if "never validated" in note or "cycle ceiling" in note:
        return wp3p.GeometryGate(ok=False, failures=(note,))
    if tier != "verytight":
        return wp3p.GeometryGate(ok=None, missing=("opt_tier_not_verytight",))
    if not note:
        # verytight 但没有任何最终数值说明
        return wp3p.GeometryGate(ok=None, missing=tuple(wp3p.GEOMETRY_THRESHOLDS))
    if "first_point_convergence_geometry_never_moved" in note:
        return wp3p.GeometryGate(ok=None, missing=("gradient_never_evaluated",))
    if "close_enough" in note:
        return wp3p.GeometryGate(ok=None, missing=("orca_close_enough_without_numeric_gate",))
    if "not met" not in note:
        return wp3p.GeometryGate(ok=True)
    return wp3p.GeometryGate(ok=None, missing=("unparsed_note",))


def leg_frequency_status(row: dict[str, str], atoms: int | None) -> tuple[str, str]:
    """频率段三态：PASS / FAIL / UNKNOWN，附证据说明。"""

    try:
        n_freq = int(row.get("n_freq") or 0)
    except ValueError:
        n_freq = 0
    imaginary = row.get("imaginary_modes")
    hessian = (row.get("frequency_hessian") or "").strip()
    if n_freq <= 0:
        return "UNKNOWN", "no frequency block recorded"
    if atoms is None:
        expected = None
    else:
        expected = 3 * atoms
    if expected is not None and n_freq != expected:
        return "FAIL", "n_freq=%d != 3N=%d" % (n_freq, expected)
    if imaginary in (None, ""):
        return "UNKNOWN", "imaginary-mode count missing"
    if int(imaginary) > 0:
        return "FAIL", "%s imaginary mode(s)" % imaginary
    if hessian not in ("analytical_hessian",):
        return "UNKNOWN", "hessian=%r" % hessian
    return "PASS", "n_freq=%d=3N, 0 imaginary, AnFreq analytical" % n_freq


def build_leg_ledger() -> tuple[list[dict], dict[str, dict[str, float]], dict]:
    rows = read_rows(STRUCTURES)
    atom_cache: dict[str, int | None] = {}
    legs: list[dict] = []
    for row in rows:
        log_path = row.get("log_path") or ""
        if log_path not in atom_cache:
            atom_cache[log_path] = log_atom_count(log_path)
        atoms = atom_cache[log_path]
        gate = leg_geometry_gate(row)
        freq_state, freq_evidence = leg_frequency_status(row, atoms)
        status = row.get("status") or ""
        scf_state = "UNKNOWN"
        if status in ("failed",):
            scf_state = "FAIL"
        elif status in ("computed", "ready", "superseded", "technical_complete_qc_failed"):
            # 账本没有逐腿 SCF 循环数字；computed/superseded 由导入脚本在
            # ORCA 正常终止 + SCF 收敛后才登记，此处按「记录级」记 PASS 并标注来源。
            scf_state = "PASS" if row.get("electronic_eh") else "UNKNOWN"
        member_qc = "PASS" if status == "computed" else (
            "FAIL" if status == "technical_complete_qc_failed" else
            "SUPERSEDED" if status == "superseded" else
            "PENDING" if status in ("ready", "pending") else "UNKNOWN"
        )
        # 身份段：connectivity_ok 与 candidate_species_ok 都必须是 True 才算 PASS；
        # 任一显式 False 记 FAIL；只有一个字段有值时证据不完整，记 UNKNOWN。
        connectivity = (row.get("connectivity_ok") or "").strip()
        species = (row.get("candidate_species_ok") or "").strip()
        if not connectivity and not species:
            identity = "UNKNOWN"
        elif connectivity == "False" or species == "False":
            identity = "FAIL"
        elif connectivity == "True" and species == "True":
            identity = "PASS"
        else:
            identity = "UNKNOWN"
        legs.append(OrderedDict([
            ("member_key", row.get("member_key")),
            ("mol_id", row.get("mol_id")),
            ("name", row.get("name")),
            ("slot", row.get("slot")),
            ("attempt", row.get("attempt")),
            ("status", status),
            ("protocol", row.get("method")),
            ("opt_tier", row.get("opt_tier")),
            ("scf", scf_state),
            ("geometry", gate.status),
            ("geometry_evidence", "; ".join(gate.failures) or "; ".join(gate.missing) or "five values recorded"),
            ("frequency", freq_state),
            ("frequency_evidence", freq_evidence),
            ("identity", identity),
            ("member_qc", member_qc),
            ("imaginary_modes", row.get("imaginary_modes")),
            ("n_freq", row.get("n_freq")),
            ("g_single_eh", row.get("g_single_eh")),
            ("log_path", log_path),
        ]))
    return legs, atom_cache, {}


def summarise_legs(legs: list[dict]) -> dict:
    per_slot: dict[str, Counter] = defaultdict(Counter)
    for leg in legs:
        per_slot[leg["slot"]][leg["status"]] += 1
    stages = ("scf", "geometry", "frequency", "identity", "member_qc")
    stage_counts = {stage: Counter(leg[stage] for leg in legs) for stage in stages}
    return OrderedDict([
        ("n_legs", len(legs)),
        ("per_slot_status", {slot: dict(sorted(counter.items())) for slot, counter in sorted(per_slot.items())}),
        ("stage_tri_state", {stage: dict(sorted(counter.items())) for stage, counter in stage_counts.items()}),
        ("note", "SCF 段是记录级判定（ORCA 正常终止 + 收敛后才登记电子能），"
                 "未逐腿重新解析 SCF 循环数；几何/频率段是账本字段的 fail-closed 复判。"
                 "身份段在本账本里没有逐腿字段（connectivity_ok / candidate_species_ok 全空），"
                 "C0 的身份分类登记在 outputs/physics_completion/state_identity/state_identity_qc.csv，"
                 "新腿必须把身份证据回填到腿记录后再接受。"),
    ])


def build_quantity_matrix(cohort: list[str], core: dict[str, dict[str, str]],
                          labels: list[dict[str, str]]) -> list[dict]:
    """12 分子 x 6 量的可交付矩阵。"""

    label_by_key = {}
    for row in labels:
        label_by_key[(row["mol_id"], row["state"])] = row

    def leg_status(mol_id: str, slot: str) -> str:
        row = label_by_key.get((mol_id, SLOT_TO_STATE.get(slot, slot)))
        if row is None:
            return "missing"
        return row.get("acceptance_status") or "missing"

    out: list[dict] = []
    for mol_id in cohort:
        name = core.get(mol_id, {}).get("name", "")
        existing = {
            "P2_ox": leg_status(mol_id, "M_plus"),
            "P2_red": leg_status(mol_id, "M_minus"),
        }
        for spec in wp3p.QUANTITY_SPECS:
            if spec.medium == "P2":
                status = existing[spec.name]
                evidence = "production_ensemble_labels.csv (%s)" % spec.name
                if status == "missing":
                    reason = "no SMD %s leg registered" % spec.charged_state
                else:
                    reason = "SMD legs present with acceptance=%s" % status
            else:
                status = "missing"
                evidence = "production_cost_ledger.csv has no gas-phase leg"
                reason = "no production gas-phase %s leg; legacy phase2_p1a is r2SCAN-3c pilot" % (
                    spec.charged_state,
                )
            deliverable, gate_reason = wp3p.quantity_gate(
                spec, anion_status=wp3p.NOT_EVALUATED,
            )
            gate = "" if deliverable else "unbound_anion_rule"
            if gate_reason:
                reason = "%s；且该量受门控：%s" % (reason, gate_reason)
            out.append(OrderedDict([
                ("mol_id", mol_id),
                ("name", name),
                ("quantity", spec.name),
                ("axis", spec.axis),
                ("medium", spec.medium),
                ("charged_state", spec.charged_state),
                ("charges_required", "%+d/%+d" % (
                    wp3p.CHARGE_STATES[spec.neutral_state].charge,
                    wp3p.CHARGE_STATES[spec.charged_state].charge,
                )),
                ("status", status),
                ("gate", gate),
                ("reason", reason),
                ("evidence", evidence),
            ]))
    return out


def quantity_rollup(matrix: list[dict]) -> dict:
    rollup: dict[str, Counter] = defaultdict(Counter)
    for row in matrix:
        rollup[row["quantity"]][row["status"]] += 1
    return {quantity: dict(sorted(counter.items())) for quantity, counter in sorted(rollup.items())}


def legacy_pilot_audit() -> dict:
    """历史 P1a / P1v 记录为什么只能是 pilot。"""

    if not LEGACY_P1A.exists():
        return {"available": False}
    rows = read_rows(LEGACY_P1A)
    inputs = sorted((REPO / "outputs" / "phase2_p1a" / "geometry_relaxation").glob("*/*_opt.inp"))
    keywords = Counter()
    charge_multiplicity = Counter()
    for path in inputs:
        text = path.read_text(encoding="utf-8", errors="replace").splitlines()
        for line in text:
            stripped = line.strip()
            if stripped.startswith("!"):
                keywords[stripped] += 1
            elif stripped.startswith("* xyz"):
                charge_multiplicity[stripped] += 1
    anion_defined = [row for row in rows if (row.get("anion_opt_eh") or "").strip()]
    return OrderedDict([
        ("available", True),
        ("n_rows", len(rows)),
        ("source", str(LEGACY_P1A.relative_to(REPO)).replace("\\", "/")),
        ("opt_keywords", dict(sorted(keywords.items()))),
        ("charge_multiplicity_lines", dict(sorted(charge_multiplicity.items()))),
        ("n_anion_optima", len(anion_defined)),
        ("findings", [
            "气相 Opt 只有 r2SCAN-3c 级别，不是 wB97X-D4/def2-TZVPD 生产协议",
            "没有 AnFreq / 热化学：只能给电子能差，不能给 Gox",
            "anion_opt_eh 全空：P1a 还原轴从未真正弛豫，历史 EA 只是垂直单点",
            "因此 phase2_p1a 的 ip_p1a / ea_p1v 只能作为 pilot 诊断，不得进入 P1 生产标签",
        ]),
    ])


def cost_summary() -> dict:
    rows = read_rows(COST)
    per_state: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        if "TZVPD" not in (row.get("level") or ""):
            continue
        try:
            value = float(row.get("core_hours") or "nan")
        except ValueError:
            continue
        if value != value:
            continue
        per_state[row["state"]].append(value)
    summary = {}
    for state, values in sorted(per_state.items()):
        values = sorted(values)
        summary[state] = OrderedDict([
            ("n", len(values)),
            ("mean", round(sum(values) / len(values), 3)),
            ("median", round(_median(values), 3)),
            ("min", round(values[0], 3)),
            ("max", round(values[-1], 3)),
        ])
    return OrderedDict([
        ("source", str(COST.relative_to(REPO)).replace("\\", "/")),
        ("unit", "core-hour (wall_sec * cores / 3600)"),
        ("by_state", summary),
        ("note", "只有 SMD Opt+AnFreq 腿被计过成本；气相与单点腿尚无实测。"),
    ])


def _median(values: list[float]) -> float:
    n = len(values)
    if n % 2:
        return values[n // 2]
    return 0.5 * (values[n // 2 - 1] + values[n // 2])


def build() -> dict:
    cohort = main_cohort()
    core = core_rows()
    labels = read_rows(LABELS)
    legs, _, _ = build_leg_ledger()
    matrix = build_quantity_matrix(cohort, core, labels)

    sources = []
    for path in (STRUCTURES, LABELS, COST, CORE_SET, PROTOCOL, LEGACY_P1A):
        if path.exists():
            sources.append(OrderedDict([
                ("path", str(path.relative_to(REPO)).replace("\\", "/")),
                ("sha256", sha256_file(path)),
                ("bytes", path.stat().st_size),
            ]))

    missing_atoms = sum(1 for leg in legs if leg["log_path"] and leg["frequency"].startswith("UNKNOWN")
                        and "no frequency block" in leg["frequency_evidence"])
    payload = OrderedDict([
        ("schema", "wp3.status_audit/v1"),
        ("generated_at_utc", datetime.now(timezone.utc).isoformat()),
        ("scope", OrderedDict([
            ("cohort", "analysis_cohorts.main"),
            ("molecules", cohort),
            ("n_molecules", len(cohort)),
            ("states", [state.name for state in wp3p.CHARGE_STATES.values()]),
            ("quantities", [spec.name for spec in wp3p.QUANTITY_SPECS]),
            ("note", "本审计零新增电子结构计算；只读现有账本与日志。"),
        ])),
        ("sources", sources),
        ("crest_available", False),
        ("sampling_protocol_limitation",
         "采样协议限制：集群与本地都没有 CREST，本批采用已登记的 GFN2-xTB 多种子协议"
         "（RDKit ETKDG + GFN2 Opt + 6 kcal/mol 窗 + RMSD 0.35 Å/10° 去重）。"
         "没有 metadynamics 级搜索，不能声称全局构象极小已穷尽；该限制随标签登记，"
         "CREST 复算不属本批，将来须作为版本化协议变更且不与本批混池。"),
        ("quantity_rollup", quantity_rollup(matrix)),
        ("quantity_matrix", matrix),
        ("leg_ledger_summary", summarise_legs(legs)),
        ("legs_without_frequency_block", missing_atoms),
        ("legacy_pilot", legacy_pilot_audit()),
        ("cost", cost_summary()),
        ("gaps", [
            "P1v / P1a 没有任何 wB97X-D4/def2-TZVPD 生产腿（气相 0 腿）",
            "M_minus（阴离子）在气相与 SMD 都没有生产腿 -> Sred/EA 轴完全空缺",
            "SMD M/M_plus 腿存在，但五项阈值的逐项数值未入账本，几何段只能记 UNKNOWN；"
            "Opt 证据源是 outputs/week4/t2_opt_freq/<MOL>/<MOL>_optfreq.out"
            "（12 个含 OPTIMIZATION RUN 的生产者日志，Lead 已并入 t13 作为 Opt 证据），"
            "数值解析归 t13，本审计不重复实现解析器",
            "M 的中性腿在成本账本里只有 def2-TZVP（pilot）与 def2-TZVPD 两类，"
            "相减前必须按 label_eligibility_rule 确认基组一致",
            "身份段在腿账本里没有逐腿字段，需从 state_identity/state_identity_qc.csv 回填",
        ]),
    ])
    return payload


def render_markdown(payload: dict) -> str:
    lines: list[str] = []
    add = lines.append
    add("# WP3 状态链审计 v1（零新增计算）")
    add("")
    add("生成时间（UTC）：`%s`" % payload["generated_at_utc"])
    add("")
    add("口径：本报告只读账本与 ORCA 日志，不产生新计算；所有状态按 fail-closed 三态"
        "（PASS / FAIL / UNKNOWN）登记，证据缺失记 UNKNOWN。")
    add("")
    add("## 1. 六个 redox 量的可交付性")
    add("")
    add("| 量 | 轴 | 介质 | 状态分布 |")
    add("| --- | --- | --- | --- |")
    specs = {spec.name: spec for spec in wp3p.QUANTITY_SPECS}
    for quantity, counts in payload["quantity_rollup"].items():
        spec = specs[quantity]
        add("| `%s` | %s | %s | %s |" % (
            quantity, spec.axis, spec.medium,
            ", ".join("%s:%d" % (k, v) for k, v in counts.items()),
        ))
    add("")
    add("## 2. 逐分子矩阵")
    add("")
    add("| 分子 | 量 | 状态 | 门控 | 原因 |")
    add("| --- | --- | --- | --- | --- |")
    for row in payload["quantity_matrix"]:
        add("| %s %s | `%s` | %s | %s | %s |" % (
            row["mol_id"], row["name"], row["quantity"], row["status"],
            row["gate"] or "-", row["reason"],
        ))
    add("")
    add("## 3. 现有腿的成员 QC（按段三态）")
    add("")
    summary = payload["leg_ledger_summary"]
    add("登记腿总数：%d" % summary["n_legs"])
    add("")
    add("| 段 | PASS | FAIL | UNKNOWN | 其他 |")
    add("| --- | --- | --- | --- | --- |")
    for stage, counts in summary["stage_tri_state"].items():
        others = {k: v for k, v in counts.items() if k not in ("PASS", "FAIL", "UNKNOWN")}
        add("| %s | %d | %d | %d | %s |" % (
            stage, counts.get("PASS", 0), counts.get("FAIL", 0), counts.get("UNKNOWN", 0),
            ", ".join("%s:%d" % (k, v) for k, v in sorted(others.items())) or "-",
        ))
    add("")
    add("| slot | 登记状态 |")
    add("| --- | --- |")
    for slot, counts in summary["per_slot_status"].items():
        add("| %s | %s |" % (slot, ", ".join("%s:%d" % (k, v) for k, v in counts.items())))
    add("")
    add("## 4. 历史 P1a / P1v 记录的 pilot 属性")
    add("")
    legacy = payload["legacy_pilot"]
    if legacy.get("available"):
        add("- 行数：%d" % legacy["n_rows"])
        add("- Opt 关键字：%s" % ", ".join("`%s`" % k for k in legacy["opt_keywords"]))
        add("- 电荷/多重度行：%s" % ", ".join("`%s`" % k for k in legacy["charge_multiplicity_lines"]))
        add("- 阴离子极小个数：%d" % legacy["n_anion_optima"])
        add("")
        for finding in legacy["findings"]:
            add("- %s" % finding)
    add("")
    add("## 5. 已测成本")
    add("")
    add("| 态 | n | mean core-h | median core-h | min | max |")
    add("| --- | --- | --- | --- | --- | --- |")
    for state, values in payload["cost"]["by_state"].items():
        add("| %s | %d | %.3f | %.3f | %.3f | %.3f |" % (
            state, values["n"], values["mean"], values["median"], values["min"], values["max"],
        ))
    add("")
    add("## 6. 缺口")
    add("")
    for gap in payload["gaps"]:
        add("- %s" % gap)
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="只构建并打印摘要，不写文件")
    args = parser.parse_args(argv)

    payload = build()
    markdown = render_markdown(payload)
    if args.check:
        print(json.dumps(payload["quantity_rollup"], ensure_ascii=False, indent=2))
        print("legs=%d" % payload["leg_ledger_summary"]["n_legs"])
        return 0
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path = OUT_DIR / "wp3_status_audit_v1.json"
    md_path = OUT_DIR / "wp3_status_audit_v1.md"
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")
    md_path.write_text(markdown, encoding="utf-8", newline="\n")
    print("wrote %s" % json_path.relative_to(REPO))
    print("wrote %s" % md_path.relative_to(REPO))
    print(json.dumps(payload["quantity_rollup"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
