#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP6: reduction/anion-state validity audit (zero new compute).

Recomputes the state-legality summaries from Repo B's committed registry and
ORCA layer, and audits which physical-validity evidence is missing.  Does not
promote the reduction axis: historical "NOT established" verdict is retained.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs/physics_completion/open_research_2_1/wp6_20261217"
DATE_LABEL = "2026-12-17"
MEDIA = ("gas", "thf", "benzaldehyde", "water")


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    reg = _read(REPO_B / "data/processed/redox_state_legality_registry.csv")
    orca = _read(REPO_B / "data/processed/w24_2_orca_dft_layer.csv")
    wp2c = json.loads((REPO_A / "outputs/physics_completion/open_research_2_0"
                       / "wp2c_20261217/wp2c_summary.json").read_text(encoding="utf-8"))

    gfn = []
    for m in MEDIA:
        rows = [r for r in reg if r["level"] == "gfn2" and r["medium"] == m]
        legal = sum(1 for r in rows if r["legal"] == "1")
        agree = sum(1 for r in rows if (r["homo_bound"] == r["ea_positive"]))
        gfn.append({
            "level": "gfn2", "medium": m, "n": len(rows),
            "geom_ok": sum(1 for r in rows if r["geom_ok"] == "1"),
            "homo_bound": sum(1 for r in rows if r["homo_bound"] == "1"),
            "ea_positive": sum(1 for r in rows if r["ea_positive"] == "1"),
            "legal": legal, "legal_fraction": legal / len(rows) if rows else None,
            "bound_ea_positive_agreement": agree / len(rows) if rows else None,
        })
    _write_csv(OUT / "wp6_gfn2_legality_summary.csv", gfn,
               list(gfn[0].keys()))

    # ORCA full 28: gas and SMD; pair registry 22 also available
    orca_rows = []
    for subset, med, ea_key, unbound_key in (
            ("full_28", "gas", "orca_ea_gas_eV", "orca_anion_unbound_gas"),
            ("full_28", "smd_acetonitrile", "orca_ea_smd_acetonitrile_eV",
             "orca_anion_unbound_smd_acetonitrile")):
        n = 0
        legal = 0
        unbound = 0
        ea_pos = 0
        for r in orca:
            e = _f(r.get(ea_key))
            if e is None:
                continue
            n += 1
            if e > 0:
                ea_pos += 1
            if (r.get(unbound_key) or "") == "yes":
                unbound += 1
            if e > 0 and (r.get(unbound_key) or "") != "yes":
                legal += 1
        orca_rows.append({
            "subset": subset, "medium": med, "n": n,
            "ea_positive": ea_pos, "unbound": unbound, "legal": legal,
            "legal_fraction": legal / n if n else None,
        })
    paired = [r for r in reg if r["level"] == "orca"]
    for med in ("gas", "smd_acetonitrile"):
        rows = [r for r in paired if r["medium"] == med]
        if rows:
            orca_rows.append({
                "subset": "paired_22_registry", "medium": med, "n": len(rows),
                "ea_positive": sum(1 for r in rows if r["ea_positive"] == "1"),
                "unbound": sum(1 for r in rows if r["homo_bound"] == "0"),
                "legal": sum(1 for r in rows if r["legal"] == "1"),
                "legal_fraction": sum(1 for r in rows if r["legal"] == "1") / len(rows),
            })
    _write_csv(OUT / "wp6_orca_legality_summary.csv", orca_rows,
               list(orca_rows[0].keys()))

    # paired GFN2/ORCA registry
    paired_rows = []
    for med in ("gas", "smd_acetonitrile"):
        for r in paired:
            if r["medium"] != med:
                continue
            g = next((x for x in reg if x["level"] == "gfn2"
                      and x["medium"] == ("gas" if med == "gas" else "water")
                      and x["inchikey"] == r["inchikey"]), None)
            paired_rows.append({
                "inchikey": r["inchikey"], "name": r["name"], "medium": med,
                "orca_legal": int(r["legal"] == "1"),
                "orca_ea_eV": _f(r["ea_eV"]),
                "gfn2_gas_or_water": "gas" if med == "gas" else "water",
                "gfn2_legal": int(g["legal"] == "1") if g else "",
                "gfn2_ea_eV": _f(g["ea_eV"]) if g else None,
            })
    _write_csv(OUT / "wp6_paired_legality.csv", paired_rows,
               list(paired_rows[0].keys()))

    # failure taxonomy / missing evidence
    missing = [
        {"evidence": "diffuse basis sensitivity", "status": "MISSING_NOT_COMPUTED",
         "source": "w23/w24/registry tables + WP2C keyword audit",
         "why_it_matters": "EA/anion binding can be basis-set dependent; no aug/ma-def2 check in committed tables."},
        {"evidence": "wavefunction stability (STAB)", "status": "MISSING_NOT_COMPUTED",
         "source": "WP2C keyword audit",
         "why_it_matters": "A lower-energy broken-symmetry/instability solution could change EA/legality."},
        {"evidence": "adiabatic EA with geometry relaxation", "status": "MISSING_NOT_COMPUTED",
         "source": "w23/w24 vertical dSCF only",
         "why_it_matters": "vertical EA cannot separate electronic binding from geometry relaxation/dissociation."},
        {"evidence": "explicit-solvent EA", "status": "MISSING_NOT_COMPUTED",
         "source": "continuous-medium layers only",
         "why_it_matters": "local first-shell stabilization of anions not represented."},
        {"evidence": "spin contamination / <S^2>", "status": "MISSING_IN_PROCESSED_TABLES",
         "source": "processed w23/w24 tables",
         "why_it_matters": "open-shell anions/cations may be spin-contaminated."},
        {"evidence": "charge/spin localization", "status": "MISSING_IN_PROCESSED_TABLES",
         "source": "processed tables (no fragment/spin-density analysis)",
         "why_it_matters": "anion may localize/dissociate rather than remain a bound molecular state."},
        {"evidence": "geometry/convergence outcome per state", "status": "PARTIAL",
         "source": "geom_ok flag in registry; raw status in w23/w24",
         "why_it_matters": "some states have geom_ok=0; an unbound/geometry-failed state is not a valid molecular EA label."},
        {"evidence": "self-interaction / long-range correction audit", "status": "NOT_ASSESSED",
         "source": "method metadata",
         "why_it_matters": "GFN2/ORCA functional differences can change anion binding systematically."},
        {"evidence": "chemical reaction / dissociation after reduction", "status": "NOT_ASSESSED",
         "source": "no relaxed anion optimization/dissociation scan in processed tables",
         "why_it_matters": "a reduced state may chemically decompose rather than form a stable anion."},
    ]
    _write_csv(OUT / "wp6_missing_evidence_audit.csv", missing,
               list(missing[0].keys()))

    taxonomy = [
        {"failure_class": "numerical_nonconvergence", "evidence_available": "status/error fields; geom_ok; some geom_ok=0",
         "counts_in_2_1": "GFN2 geom_ok 241/242/242/241 per medium; ORCA status ok for most, but no STAB/SCF stability audit",
         "implication": "cannot treat all legal flags as chemically meaningful"},
        {"failure_class": "method_limitation", "evidence_available": "ORCA gas legal 0/28; paired GFN2/ORCA legal kappa=0; EA sign agreement 0.318",
         "counts_in_2_1": "ORCA full 28: gas 0 legal; SMD 4 legal; paired 22: gas 0, SMD 2",
         "implication": "method choice dominates legal/anion labels; reduction axis method-limited"},
        {"failure_class": "isolated_nonbound_anion", "evidence_available": "homo_bound/ea_positive/anion_unbound flags",
         "counts_in_2_1": "GFN2 gas bound 53/246, legal 52; unbound 188; EA vs bound agreement 0.593 gas",
         "implication": "gas-phase anion not bound; continuum can stabilize a subset, but labels are not transferable"},
        {"failure_class": "environment_stabilized", "evidence_available": "GFN2 legal increases with epsilon 52→154/154/161",
         "counts_in_2_1": "GFN2 legal 52/154/154/161",
         "implication": "environment stabilization is real but does not by itself validate the electronic state"},
        {"failure_class": "structural_rearrangement_or_reaction", "evidence_available": "NOT_ASSESSED (vertical only, no relaxed anion/dissociation scan)",
         "counts_in_2_1": "missing",
         "implication": "cannot distinguish a bound molecular anion from dissociation/products"},
    ]
    _write_csv(OUT / "wp6_failure_taxonomy.csv", taxonomy,
               list(taxonomy[0].keys()))

    # summary
    orca_full = {(r["subset"], r["medium"]): r for r in orca_rows if r["subset"] == "full_28"}
    paired_gas = [r for r in paired_rows if r["medium"] == "gas"]
    paired_smd = [r for r in paired_rows if r["medium"] == "smd_acetonitrile"]
    summary = {
        "schema": "open_research_2_1.wp6.state_validity/v1",
        "date": DATE_LABEL,
        "historical_verdict_retained": "reliable reduction axis NOT established",
        "gfn2": gfn,
        "orca_full_28": {f"{r['subset']}|{r['medium']}": r for r in orca_rows if r["subset"] == "full_28"},
        "paired": {
            "n_gas": len(paired_gas), "n_smd": len(paired_smd),
            "gas_orca_legal": sum(r["orca_legal"] for r in paired_gas),
            "gas_gfn2_legal": sum(int(r["gfn2_legal"]) for r in paired_gas if r["gfn2_legal"] != ""),
            "smd_orca_legal": sum(r["orca_legal"] for r in paired_smd),
            "smd_gfn2_legal": sum(int(r["gfn2_legal"]) for r in paired_smd if r["gfn2_legal"] != ""),
        },
        "missing_evidence": {r["evidence"]: r["status"] for r in missing},
        "wp2c_reference": {
            "H2C_2_passed": wp2c["H2C_2"]["passed"],
            "paired_legal_kappa": wp2c["H2C_2"]["paired_legal_kappa"],
            "paired_ea_sign_agreement": wp2c["H2C_2"]["paired_ea_sign_agreement"],
            "reliable_reduction_axis": wp2c["reliability_verdict"]["reliable_reduction_axis"],
        },
        "conclusion": ("Reduction axis remains NOT established. GFN2 legal subsets exist (52/154/154/161), "
                       "but ORCA gas legal 0/28, paired legal kappa=0, EA/bound agreement 0.593 in gas, "
                       "and diffuse/STAB/adiabatic/explicit-solvent evidence is missing. No new calculations were run."),
    }
    (OUT / "wp6_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    rep = []
    rep.append("# WP6 结果：还原态与异常电子态合法性审计（零新计算）\n")
    rep.append(f"- 日期：{DATE_LABEL}；数据：Repo B `redox_state_legality_registry`、`w24_2_orca_dft_layer`、WP2C 审计；零新计算")
    rep.append("- **历史结论保留：可靠还原轴未建立（NOT established）**。\n")
    rep.append("## 0. 判定\n")
    rep.append("- GFN2 合法子集存在（gas/thf/benz/water = 52/154/154/161），但不能作为跨层可靠标签。")
    rep.append("- ORCA full 28：gas legal **0/28**、SMD(MeCN) legal **4/28**；paired 22：gas legal 0/22、"
               "SMD legal 2/22（registry 口径）。")
    rep.append(f"- 配对 legal κ **{wp2c['H2C_2']['paired_legal_kappa']:.3f}**；EA 符号一致率 "
               f"**{wp2c['H2C_2']['paired_ea_sign_agreement']:.3f}**。")
    rep.append(f"- GFN2 EA>0 与束缚态一致率：gas **{gfn[0]['bound_ea_positive_agreement']:.3f}**、"
               f"thf **{gfn[1]['bound_ea_positive_agreement']:.3f}**、"
               f"benz **{gfn[2]['bound_ea_positive_agreement']:.3f}**、"
               f"water **{gfn[3]['bound_ea_positive_agreement']:.3f}**。\n")
    rep.append("## 1. GFN2 legality\n")
    rep.append("| medium | n | geom_ok | bound | EA>0 | legal | agreement |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|")
    for r in gfn:
        rep.append(f"| {r['medium']} | {r['n']} | {r['geom_ok']} | {r['homo_bound']} | "
                   f"{r['ea_positive']} | {r['legal']} | {r['bound_ea_positive_agreement']:.3f} |")
    rep.append("")
    rep.append("## 2. ORCA legality\n")
    rep.append("| subset | medium | n | EA>0 | unbound | legal |")
    rep.append("|---|---|---:|---:|---:|---:|")
    for r in orca_rows:
        rep.append(f"| {r['subset']} | {r['medium']} | {r['n']} | {r['ea_positive']} | "
                   f"{r['unbound']} | {r['legal']} |")
    rep.append("")
    rep.append("## 3. 缺失的物理合法性证据\n")
    rep.append("| evidence | status | 影响 |")
    rep.append("|---|---|---|")
    for r in missing:
        rep.append(f"| {r['evidence']} | **{r['status']}** | {r['why_it_matters']} |")
    rep.append("")
    rep.append("## 4. 失败分类（不能混为一类）\n")
    rep.append("| class | 现有证据 | 2.1 计数/状态 | 含义 |")
    rep.append("|---|---|---|---|")
    for r in taxonomy:
        rep.append(f"| {r['failure_class']} | {r['evidence_available']} | {r['counts_in_2_1']} | {r['implication']} |")
    rep.append("")
    rep.append("## 5. 诚实结论与下一步\n")
    rep.append("1. 不应因为 GFN2 legal 在 4 个介质都存在就宣称还原轴可判定；ORCA gas legal 0/28、"
               "paired κ=0、EA 符号冲突 0.318，说明跨层还原标签不可迁移。")
    rep.append("2. 缺失弥散基组、波函数稳定性、绝热 EA、显式溶剂 EA、自旋污染/电荷局域化、"
               "还原后结构重排/解离证据；这些是**不同类别**的失败/合法性问题，不能只用一个 legal 标志替代。")
    rep.append("3. 任何后续升级必须先做这些诊断；本 WP 不启动新计算，不改变历史结论。")
    rep.append("4. 若未来要建立还原轴，优先顺序：弥散基组 + STAB + 绝热/显式 EA 的小规模诊断，"
               "再判断是否有足够可靠标签扩展。\n")
    (OUT / "wp6_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP6 OK  GFN2 legal={[r['legal'] for r in gfn]}  ORCA full={[ (k,v['legal']) for k,v in orca_full.items() ]}  "
          f"paired_gas={summary['paired']['gas_orca_legal']}/{summary['paired']['n_gas']} "
          f"paired_smd={summary['paired']['smd_orca_legal']}/{summary['paired']['n_smd']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
