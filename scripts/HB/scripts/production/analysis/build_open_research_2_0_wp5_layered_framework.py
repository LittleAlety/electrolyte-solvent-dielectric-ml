#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP5: layered response framework synthesis and evidence grading.

Pre-registration/protocol: docs/OPEN_RESEARCH_2_0_PREREG_WP5_20261217.md

Synthesis only (zero new calculations).  Reads the WP1-WP4 summaries and writes
a law register with explicit evidence grades and applicability domains, then
assesses the Layered Response Framework (LRF) against the 8 pre-registered
criteria.

Outputs:
  outputs/physics_completion/open_research_2_0/wp5_20261217/
    law_register.csv
    wp5_summary.json
    wp5_report.md
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
BASE = REPO / "outputs/physics_completion/open_research_2_0"
OUT = BASE / "wp5_20261217"
DATE_LABEL = "2026-12-17"


def _load(path: Path):
    if not path.exists():
        raise SystemExit("missing summary: %s" % path)
    return json.loads(path.read_text(encoding="utf-8"))


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    wp1 = _load(BASE / "wp1_20261217/resource_audit_summary.json")
    wp2a = _load(BASE / "wp2a_20261217/wp2a_summary.json")
    wp2b = _load(BASE / "wp2b_20261217/wp2b_summary.json")
    wp2c = _load(BASE / "wp2c_20261217/wp2c_summary.json")
    wp3a = _load(BASE / "wp3a_20261217/wp3a_summary.json")
    wp3b = _load(BASE / "wp3b_20261217/wp3b_summary.json")
    wp3c = _load(BASE / "wp3c_20261217/wp3c_summary.json")
    wp3d = _load(BASE / "wp3d_20261217/wp3d_summary.json")
    wp4 = _load(BASE / "wp4_20261217/wp4_summary.json")
    orp6 = _load(REPO / "outputs/physics_completion/open_research/wp_a2_20261217/orp6_decomposition_ratios.json")

    H2A = wp2a["hypotheses"]
    H2B1 = wp2b["H2B_1"]
    H2B3 = wp2b["H2B_3"]
    H2C = wp2c
    H3A = wp3a
    H3B = wp3b
    H3C = wp3c
    H3D = wp3d
    H4 = wp4

    rows = []

    def add(law_id, statement, layer, source, grade, passed, independent,
            scope, counterexample, falsification, transferability, evidence):
        rows.append({
            "law_id": law_id, "statement": statement, "layer": layer,
            "source": source, "evidence_grade": grade,
            "pre_registered": True, "passed": passed,
            "independent_validation": independent,
            "scope": scope,
            "known_counterexample_or_failure": counterexample,
            "falsification_condition": falsification,
            "transferability": transferability,
            "evidence": evidence,
        })

    add("L0-IDENTITY",
        "D_coord = S_Li - S_f = dG_attach(cation) - dG_attach(neutral) = D_elec + D_thermal - D_ens",
        "L0 identity", "WP3B / WP3C", "IDENTITY", "exact",
        "n/a (identity)",
        "Repo A 23 (main ensemble; extension constructional D_ens=0)",
        "none (algebraic); not a prediction",
        "cannot be falsified; only checked numerically",
        "identity; not transferable as a predictive law",
        f"max residual {wp3b['H3B_3']['max_identity_residual_ev']:.2e} eV; WP3C residual "
        f"{wp3c['identity']['max_identity_residual_ev']:.2e} eV")
    add("L1-ORDER",
        "Ordering transfers across method levels better than absolute magnitudes",
        "L1 method/phase", "WP2A H2A-1", "B", H2A["H2A_1"]["passed"], "partial (same platform)",
        "CORE239, GFN2 vs ORCA r2SCAN-3c, same optimized geometry",
        "polarizability MdAPE 0.074 (absolute relatively close); Li2 etc. not tested",
        "if <4/5 quantities have rho>=0.80",
        "ordering may transfer, absolute values do not",
        f"order {len(H2A['H2A_1']['order_pass'])}/5, magnitude {len(H2A['H2A_1']['magnitude_pass'])}/5")
    add("L1-GAP",
        "Pairwise ranking flips concentrate in small-gap (near-degenerate) pairs",
        "L1 method/phase", "WP2B H2B-1", "B", H2B1["passed"], "no independent external test",
        "CORE239, GFN2 vs ORCA, 66? no, all 28,441 pairs",
        "LUMO flips remain at moderate gap (B3~0.23)",
        "if <4/5 quantities monotone, or B1<=2xB4",
        "expected to transfer qualitatively but boundary depends on method",
        f"{H2B1['n_quantities_met']}/5 quantities met")
    add("L1-GEOM",
        "Geometry effect is smaller than method effect for dipole/polarizability/gap",
        "L1 method/phase", "WP2A H2A-4", "B", H2A["H2A_4"]["passed"], "no external",
        "CORE239, GFN2 vs ORCA, GFN2 geometry",
        "only three descriptors",
        "if <2/3 descriptors have geom median < method median",
        "fixed-geometry comparisons preferred",
        "3/3 descriptors geom < method")
    add("L1-CONF",
        "Conformer treatment changes dipole ranking but not polarizability ranking in B704",
        "L1 method/phase", "WP2B H2B-3", "B", H2B3["passed"], "no external",
        "B704 39 molecules",
        "only 39 molecules; polarizability rho=1.000",
        "if neither quantity changes ranking",
        "dipole sensitive, polarizability robust in B704",
        f"dipole rho={H2B3['per_quantity']['dipole']['spearman_point']:.3f}; "
        f"polar rho={H2B3['per_quantity']['polarizability']['spearman_point']:.3f}")
    add("L2-SAT",
        "Saturation-type Born/Onsager functions beat linear-in-epsilon for orbital response",
        "L2 implicit dielectric", "WP3A H3A-1", "B", H3A["H3A_1"]["passed"], "no external",
        "GFN2/ALPB 240 free / 236 Li; HOMO/LUMO/gap",
        "Born vs Onsager nearly indistinguishable for free state",
        "if <5/6 state-quantity combinations",
        "functional form not unique; not Gibbs",
        f"{H3A['H3A_1']['n_saturation_better']}/6")
    add("L2-STATE",
        "Free-state orbital ranking is stable gas->water; Li-state ranking changes",
        "L2 implicit dielectric", "WP3A H3A-3 (+ Li descriptive)", "B/C",
        True, "no external",
        "GFN2/ALPB; free 240, Li 236",
        "H3A-3 preregistered only on free (FAIL = stable); Li change is descriptive",
        "if free rho<0.95 or top-10 changes",
        "free stable; Li not transferable from gas ranking",
        "free rho=0.984/0.993/0.998; Li rho~0.83-0.85")
    add("L2-LIAMP",
        "Li-coordinated states have much larger environmental response than free states",
        "L2 implicit dielectric", "WP3A H3A-4", "B", H3A["H3A_4"]["passed"], "no external",
        "GFN2/ALPB paired 234",
        "GFN2 only; Li response amplitude may be method-dependent",
        "if <2/3 quantities Li median > free",
        "likely transferable qualitatively; magnitudes not",
        "HOMO amplitude 3.225 vs 0.062 eV")
    add("L2-ORB-IP",
        "Orbital response and vertical dSCF IP response are not interchangeable",
        "L2 implicit dielectric", "WP3A H3A-5", "B", H3A["H3A_5"]["passed"], "no external",
        "GFN2/ALPB 239 free molecules",
        "same-level orbital vs dSCF IP are close (WP3B); here response to environment differs",
        "if ratio in [0.8,1.2] and rho>=0.80",
        "do not equate orbital response with redox response",
        f"ratio {H3A['H3A_5']['ratio_abs_r_ip_over_r_homo']:.1f}, rho={H3A['H3A_5']['spearman_r_homo_r_ip']:.3f}")
    add("L3-CLOSURE",
        "Li coordination increases oxidation free energy in 22/23 Repo A molecules; D_coord identity closes",
        "L3 Li coordination", "WP3B H3B-3", "B", H3B["H3B_3"]["passed"], "no external",
        "Repo A 23; wB97X-D4/def2-TZVPD/SMD/AnFreq",
        "PS has D_coord=-0.099 eV; extension 11 has no ensemble",
        "if closure fails or <20/23 positive",
        "qualitative sign may transfer; magnitude not",
        f"22/23 positive; median {wp3b['repo_a']['D_coord_median_ev']:.3f} eV")
    add("L3-SAME-LEVEL",
        "At the same GFN2 level, Li orbital shift and vertical dSCF IP shift agree",
        "L3 Li coordination", "WP3B H3B-1/2", "B", H3B["H3B_1"]["passed"], "independent 227 (same platform)",
        "GFN2/ALPB, independent 227 (effective 198), 4 media",
        "water has 11/200 sign conflicts; not Gibbs",
        "if rho<0.90 or median difference >=0.5 eV",
        "same-level only; not free energy",
        f"gas rho={H3B['H3B_1']['gas_independent_227']['spearman']:.3f}, "
        f"median diff={H3B['H3B_1']['gas_independent_227']['median_abs_D_orb_minus_D_IP_ev']:.3f} eV")
    add("L3-ORP5",
        "OR-P5: free-energy vs orbital Li shift remains EXPLORATORY (r=0.382, n=23)",
        "L3 Li coordination", "OR-P5 / WP3B H3B-4", "C (EXPLORATORY)",
        "not confirmed", "no", "Repo A 23 Li coordination",
        "not independently confirmed; WP4 external data only tests orbital->IP->free-energy chain",
        "needs independent >=52 Li-Gibbs sample",
        "not transferable; unresolved",
        "r=0.382; H3B-4 NOT_TESTED")
    add("L3-ENS",
        "Li-coordinated states dominate D_ens for 9/12 main molecules; TMP/SL flip is from primary-vs-min offset",
        "L3 Li coordination", "WP3C H3C-3 (+ H3C-4 descriptive)", "B", H3C["H3C_3"]["passed"], "no external",
        "Repo A main 12 ensemble",
        "primary conformer is not always global minimum; exact accounting identity",
        "if <6/12 Li-dominant",
        "likely Li-specific; ensemble definition dependent",
        f"Li-dominant {H3C['H3C_3']['li_dominant']}/12; identity residual "
        f"{H3C['identity']['max_identity_residual_ev']:.2e} eV")
    add("L4-EXPLICIT",
        "Explicit DME first-shell microsolvation shifts S_Li by 0.18-0.71 eV; DME|DOL flips robustly",
        "L4 explicit shell", "WP3D H3D-1/2", "C (PROVISIONAL)", H3D["H3D_1"]["passed"], "no",
        "Repo A DME/DOL/SL (3 molecules); DME explicit; no method audit",
        "DEC MISSING_STATE; DOL|SL 0.042 eV below 0.05 floor remains UNSOLVED",
        "if median shift <0.10 eV or no robust flip",
        "not transferable to paired; explicit shift includes extra DME composition",
        f"median {H3D['H3D_1']['median_abs_delta_ev']:.3f} eV; robust flip {H3D['H3D_2']['robust_flips']}/3")
    add("L4-SECOND-SHELL",
        "Second explicit shell (C1->C2) changes GFN2 vertical IP/EA and ranking",
        "L4 explicit shell", "WP3D H3D-3/4", "B (same platform)", H3D["H3D_3"]["passed"], "no external",
        "Repo B 246, GFN2/ALPB, C1/C2 2:1 antipodal",
        "not ORCA, not Gibbs, not periodic liquid",
        "if gas median |dIP| or |dEA| <0.10 eV or ranking unchanged",
        "qualitative; magnitudes method-dependent",
        f"gas median |dIP|={H3D['H3D_3']['gas']['median_abs_delta_ip_ev']:.3f} eV, "
        f"|dEA|={H3D['H3D_3']['gas']['median_abs_delta_ea_ev']:.3f} eV")
    add("L5-EXT-CHAIN",
        "External data support an orbital->IP->free-energy (and EA->reduction free energy) rank chain",
        "L5 transfer/decision", "WP4 H4-1/2/3", "A", H4["H4_1"]["passed"], "external Batt-P30K/RX-392",
        "wB97X-V/def2-TZVPPD/SMD(18.5); neutral single molecules",
        "RX IP/ox and EA/red share source/electronic inputs; not Li coordination",
        "if rho<0.80",
        "rank chain only; not Li free energy",
        f"Batt rho={H4['H4_1']['spearman_negHOMO_IP']:.3f}; "
        f"RX ox rho={H4['H4_2']['spearman_IP_oxfree']:.3f}; "
        f"RX red rho={H4['H4_3']['spearman_EA_redfree']:.3f}")
    add("L5-REPRESENT",
        "Repo A 23 molecules are NOT a representative sample of W21-246 or CORE239",
        "L5 transfer/decision", "WP1", "C", "audit", "no",
        "W21-246 / CORE239 / ThermoML-2013 / Dielectric-v04",
        "A23 covers 19/246 W21, 7/239 CORE, 3/12 CORE main; missing families",
        "if a random sample of A23 had representative coverage (it does not)",
        "do not extrapolate A23-based rules to large chemical space",
        "A23 in W21 19/23; in CORE 7/23; A12 in CORE 3/12")
    add("L5-REDUCTION",
        "Reliable reduction axis is not established; state legality is level-dependent",
        "L5 transfer/decision", "WP2C / WP2A H2A-3", "D (undecidable)", False, "no",
        "GFN2 246 x4 media; ORCA 28 gas/SMD; paired 22 gas",
        "ORCA gas legal 0/28; GFN2 EA vs bound agreement 0.877 (gas 0.588); diffuse/wfn missing",
        "would be resolved by diffuse basis + wavefunction stability + more ORCA legal states",
        "must not use GFN2 legal subset as reliable reduction axis",
        "H2C-2 FAIL, H2C-3 FAIL; H2A-3 FAIL")
    add("L-NEG-ORP6",
        "OR-P6 three-term magnitude hypothesis is FALSE (D_ens not comparable to D_elec for most)",
        "L3 Li coordination", "OR-P6", "B (negative)", False, "no",
        "Repo A main 12",
        "D_ens median share 0.032; only 2/12 both non-electronic terms >=10%",
        "if D_ens were comparable for >=9/12",
        "negative result retained; top-6 still changes",
        "OR-P6 total verdict FAIL")

    _write_csv(OUT / "law_register.csv", rows, list(rows[0].keys()))

    # ---------------------------------------------------- LRF assessment ----
    criteria = [
        {"criterion": "1 thermodynamic self-consistency",
         "status": "PARTIAL",
         "evidence": "Layer 0 identities exact; Layers 2/4 empirical/PROVISIONAL, not a closed thermodynamic theory."},
        {"criterion": "2 dimensional consistency",
         "status": "PASS",
         "evidence": "All energies in eV or kcal with explicit conversion; no mixed-dimension score."},
        {"criterion": "3 physical definitions clear",
         "status": "PASS",
         "evidence": "Exact identities, physical approximations and empirical/exploratory quantities are tagged separately."},
        {"criterion": "4 falsifiable",
         "status": "PASS",
         "evidence": "Every local law has a pre-registered falsification condition; negative results retained."},
        {"criterion": "5 independent validation",
         "status": "PARTIAL",
         "evidence": "Only the external orbital->IP->free-energy rank chain (H4-1/2/3) is externally validated; method/Li/ensemble rules are B/C."},
        {"criterion": "6 applicability domain explicit",
         "status": "PASS",
         "evidence": "Each law lists molecular set, level, phase, state and media."},
        {"criterion": "7 explains observed phenomena",
         "status": "PARTIAL",
         "evidence": "Explains method/order gaps, conformer flips, Li response difference, explicit-shell sensitivity; does not resolve OR-P5 or reduction legality."},
        {"criterion": "8 testable predictions",
         "status": "PASS",
         "evidence": "Predictions P1-P5 below."},
    ]

    predictions = [
        {"id": "P1", "prediction": ("In an independent protocol-matched Li-state Gibbs sample (>=52), "
                                    "D_coord vs D_orb rank correlation will exceed OR-P5's 0.382; "
                                    "if it remains <0.60, Li coordination has a ligand-specific free-energy term not captured by HOMO."),
         "test": "Pre-register >=52 independent molecules, compute LiM+/LiM2+ Gibbs at wB97X-D4/def2-TZVPD/SMD/AnFreq."},
        {"id": "P2", "prediction": ("Explicit first-shell microsolvation will shift S_Li by >=0.1 eV in >=2/3 of new molecules; "
                                    "the DME|DOL robust flip will replicate."),
         "test": "Same C2 LiMR protocol with method audit; report all molecules, no cherry-picking."},
        {"id": "P3", "prediction": ("Free-state orbital ranking across gas->water remains stable (rho>=0.95) while Li-state ranking does not."),
         "test": "Repeat WP3A on the independent >=52 set and a new solvent set."},
        {"id": "P4", "prediction": ("Method-level ordering transfer (HOMO/LUMO/gap/dipole/polarizability) holds on an independent CORE-like set, "
                                    "while absolute MdAPE stays >=0.10 for at least 3/5 quantities."),
         "test": "New ORCA r2SCAN-3c + GFN2 calculations on molecules outside CORE239/W21."},
        {"id": "P5", "prediction": ("Adding diffuse functions and wavefunction-stability checks will change EA/legality labels for a non-negligible fraction of anions "
                                    "and reduce the ORCA legal subset rather than enlarge it without basis."),
         "test": "Pre-register diffuse-basis (e.g., ma-def2-TZVPP) + STAB calculations on the 22 paired molecules."},
    ]

    summary = {
        "schema": "open_research_2_0.wp5.layered_framework/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP5_20261217.md",
        "n_laws": len(rows),
        "law_register": str(OUT / "law_register.csv"),
        "lrf_assessment": criteria,
        "all_8_criteria_satisfied": all(c["status"] == "PASS" for c in criteria),
        "unified_single_theory_claimed": False,
        "statement": ("No single unified quantitative theory is established. The Layered Response Framework "
                      "is a partial, domain-explicit description; identity Layer 0, ordering Layer 1, "
                      "implicit dielectric Layer 2, Li Layer 3, explicit-shell Layer 4 and transfer Layer 5 "
                      "are reported with their separate grades. OR-P5 and the reduction axis remain unresolved."),
        "local_rules_that_hold": [
            "L1 method ordering > absolute magnitude (B)",
            "L1 gap control of flips (B)",
            "L2 saturation response over linear epsilon (B)",
            "L2 Li sensitivity > free sensitivity (B)",
            "L3 same-level orbital vs dSCF IP consistency (B)",
            "L3 Li-dominant ensemble corrections (B)",
            "L5 external orbital->IP->free-energy rank chain (A)",
        ],
        "local_rules_not_transferable_or_unresolved": [
            "OR-P5 free-energy vs orbital Li shift (C/EXPLORATORY)",
            "Reduction-axis reliability (D/undecidable)",
            "Explicit C2 S_LiR (C/PROVISIONAL; 3 molecules)",
            "A23 -> W21-246/CORE239 transfer (WP1 says not representative)",
        ],
        "predictions": predictions,
        "notes": [
            "Evidence grades: A external/independent validation; B pre-registered on discovery/same platform; C exploratory/provisional; D undecidable.",
            "Identities (Layer 0) are not predictions and are not counted as confirming LRF.",
            "No new calculations; historical failures unchanged.",
        ],
    }
    (OUT / "wp5_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    rep = []
    rep.append("# WP5 结果：分层响应框架与证据分级（Q1/Q2 综合）\n")
    rep.append(f"- 日期：{DATE_LABEL}；协议：`docs/OPEN_RESEARCH_2_0_PREREG_WP5_20261217.md`")
    rep.append("- 综合 WP1–WP4 的预注册结果；零新计算；不把恒等式包装成预测理论。\n")
    rep.append("## 1. 结论（先写死）\n")
    rep.append("- **不宣称存在单一统一定量理论**：8 条标准中 3 条为 PARTIAL（热力学自洽、独立验证、解释现象），"
               "其余 5 条 PASS；因此只报告**分层响应框架（LRF）**和局部规律。")
    rep.append("- 成立且证据较强的局部规律：外部独立数据的“轨道→IP→自由能”排序链（A）；"
               "方法层级排序>绝对量级（B）；能隙控制翻转（B）；Born/Onsager 优于线性 ε（B）；"
               "Li 配位响应远大于 free（B）；同层轨道≈dSCF IP（B）；Li 态主导 D_ens（B）。")
    rep.append("- 未解决/不可迁移：OR-P5 自由能 vs 轨道（C/EXPLORATORY）；还原轴（D/不可判定）；"
               "显式 C2（C/PROVISIONAL）；A23 不外推到大空间（WP1）。\n")
    rep.append("## 2. 8 条标准逐项评估\n")
    rep.append("| 标准 | 状态 | 证据 |")
    rep.append("|---|---|---|")
    for c in criteria:
        rep.append(f"| {c['criterion']} | **{c['status']}** | {c['evidence']} |")
    rep.append("")
    rep.append("## 3. 规律登记（摘要）\n")
    rep.append("| id | 层级 | 证据等级 | 通过 | 陈述 |")
    rep.append("|---|---|---|---|---|")
    for r in rows:
        rep.append(f"| {r['law_id']} | {r['layer']} | {r['evidence_grade']} | "
                   f"{r['passed']} | {r['statement']} |")
    rep.append("")
    rep.append("完整字段见 `law_register.csv`（含适用域、反例、推翻条件、迁移性、证据）。\n")
    rep.append("## 4. 可检验预测（尚未计算）\n")
    for p in predictions:
        rep.append(f"- **{p['id']}**：{p['prediction']}")
        rep.append(f"  - 检验：{p['test']}")
    rep.append("")
    rep.append("## 5. 诚实结论\n")
    rep.append("1. 现有证据支持“分层/分域”的局部规律，不支持一个跨层、跨态、跨化学空间的统一方程。")
    rep.append("2. 最强证据是外部独立数据的轨道→IP→自由能排序链（A）；它不外推到 Li 配位。")
    rep.append("3. 最关键的未解决项是 OR-P5 的独立 Li 态自由能确认与还原轴合法性（D）。")
    rep.append("4. 恒等式/会计关系（D_coord 分解、δ 状态会计、翻转条件）不是预测理论；"
               "它们只用于核算与解释数值差异。")
    rep.append("5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。\n")
    (OUT / "wp5_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP5 OK  laws={len(rows)}  all8={summary['all_8_criteria_satisfied']}  "
          f"unified={summary['unified_single_theory_claimed']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
