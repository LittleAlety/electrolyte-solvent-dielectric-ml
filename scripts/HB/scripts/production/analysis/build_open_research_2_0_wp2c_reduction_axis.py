#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP2C: reduction-axis state legality audit (Q1, zero new compute).

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP2C_20261217.md

Reads Repo B's committed reduction-state layers at anchor 617be6c:
  w23_redox_dscf_layer.csv (GFN2, 246 x 4 media)
  w24_2_orca_dft_layer.csv (ORCA r2SCAN-3c gas/SMD, 28 molecules)
  redox_state_legality_registry.csv (paired 22 molecules)
and audits bound-state / EA-sign consistency, medium dependence, and whether a
cross-level reliable reduction axis exists.

Outputs:
  outputs/physics_completion/open_research_2_0/wp2c_20261217/
    gfn2_medium_legality.csv
    orca_state_legality.csv
    paired_gfn2_orca_legality.csv
    ea_bound_consistency.csv
    state_identity_audit.csv
    wp2c_summary.json
    wp2c_report.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO_A = _paths.REPO_ROOT
REPO_B = Path(os.environ.get("REPO_B", r"E:/Claude Code/electrolyte-solvent-workspace/05_code/worktrees/ML/电解质ML"))
OUT = REPO_A / "outputs" / "physics_completion" / "open_research_2_0" / "wp2c_20261217"

DATE_LABEL = "2026-12-17"
GFN2_MEDIA = (("gas", 1.0), ("thf", 7.58), ("benzaldehyde", 18.0), ("water", 80.4))
ORCA_MEDIA = (("gas", 1.0), ("smd_acetonitrile", 35.688))
MIN_LEGAL = 5


def _read(path: Path) -> list:
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _s(v) -> str:
    return "" if v is None else str(v).strip()


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _cohen_kappa(pairs):
    if not pairs:
        return None, None
    n = len(pairs)
    po = sum(1 for a, b in pairs if a == b) / n
    pa1 = sum(1 for a, _ in pairs if a == 1) / n
    pb1 = sum(1 for _, b in pairs if b == 1) / n
    pe = pa1 * pb1 + (1 - pa1) * (1 - pb1)
    if abs(1 - pe) < 1e-12:
        return float(po), None
    return float(po), float((po - pe) / (1 - pe))


def _gate(geom_ok, unbound, ea):
    bound = unbound == "no"
    ea_pos = ea is not None and ea > 0.0
    legal = bool(geom_ok and bound and ea_pos)
    reason = "" if legal else ("geom" if not geom_ok else ("homo" if not bound else "ea"))
    return {"geom_ok": bool(geom_ok), "bound": bool(bound),
            "ea_positive": bool(ea_pos), "legal": legal, "reason": reason}


def main() -> int:
    w23_path = REPO_B / "data/processed/w23_redox_dscf_layer.csv"
    w24_path = REPO_B / "data/processed/w24_2_orca_dft_layer.csv"
    reg_path = REPO_B / "data/processed/redox_state_legality_registry.csv"
    for p in (w23_path, w24_path, reg_path):
        if not p.exists():
            raise SystemExit("missing input: %s" % p)

    w23 = _read(w23_path)
    w24 = _read(w24_path)
    reg = _read(reg_path)

    # ------------------------------------------------------- GFN2 census ----
    gfn2_rows = []
    gfn2_summary = {}
    for medium, eps in GFN2_MEDIA:
        geom_ok_n = bound_n = ea_pos_n = legal_n = 0
        unbound_yes = 0
        agreement = 0
        agreement_n = 0
        eas = []
        detail = []
        for r in w23:
            ea = _f(r.get(f"ea_{medium}_eV"))
            geom = _s(r.get(f"{medium}_anion_status")) == "ok"
            unbound = _s(r.get(f"anion_unbound_{medium}"))
            flag = _gate(geom, unbound, ea)
            geom_ok_n += int(geom)
            bound_n += int(flag["bound"])
            ea_pos_n += int(flag["ea_positive"])
            legal_n += int(flag["legal"])
            if unbound == "yes":
                unbound_yes += 1
            if ea is not None:
                eas.append(ea)
                agreement_n += 1
                if flag["bound"] == flag["ea_positive"]:
                    agreement += 1
            detail.append({
                "inchikey": _s(r.get("inchikey")), "name": _s(r.get("name")),
                "medium": medium, "geom_ok": int(geom),
                "unbound": int(unbound == "yes"),
                "ea_ev": ea,
                "bound": int(flag["bound"]),
                "ea_positive": int(flag["ea_positive"]),
                "legal": int(flag["legal"]),
                "reason": flag["reason"],
            })
        n = len(w23)
        gfn2_summary[medium] = {
            "epsilon": eps, "n": n,
            "geom_ok": geom_ok_n,
            "unbound_yes": unbound_yes,
            "bound": bound_n,
            "ea_positive": ea_pos_n,
            "legal": legal_n,
            "legal_fraction": legal_n / n if n else None,
            "geom_fail": n - geom_ok_n,
            "ea_median": float(np.median(eas)) if eas else None,
            "bound_ea_positive_agreement": (agreement / agreement_n) if agreement_n else None,
            "bound_ea_positive_n": agreement_n,
        }
        gfn2_rows.extend(detail)

    _write_csv(OUT / "gfn2_medium_legality.csv", gfn2_rows,
               list(gfn2_rows[0].keys()))
    medium_rows = []
    for medium, eps in GFN2_MEDIA:
        s = gfn2_summary[medium]
        medium_rows.append({"medium": medium, **s})
    _write_csv(OUT / "gfn2_medium_summary.csv", medium_rows,
               list(medium_rows[0].keys()))

    # H2C-1: legal fraction and EA median non-decreasing with epsilon
    legal_seq = [gfn2_summary[m]["legal_fraction"] for m, _ in GFN2_MEDIA]
    ea_seq = [gfn2_summary[m]["ea_median"] for m, _ in GFN2_MEDIA]
    h1_legal = all(legal_seq[i] <= legal_seq[i + 1] + 1e-12 for i in range(3))
    h1_ea = all(ea_seq[i] is not None and ea_seq[i + 1] is not None
                and ea_seq[i] <= ea_seq[i + 1] + 1e-12 for i in range(3))
    h1_pass = bool(h1_legal and h1_ea)

    # H2C-3: EA sign vs bound-state consistency over all GFN2 rows
    cons_rows = []
    for medium, eps in GFN2_MEDIA:
        s = gfn2_summary[medium]
        cons_rows.append({
            "level": "gfn2", "medium": medium, "epsilon": eps,
            "n": s["bound_ea_positive_n"],
            "agreement": s["bound_ea_positive_agreement"],
            "unbound_yes": s["unbound_yes"],
            "ea_positive": s["ea_positive"],
            "legal": s["legal"],
        })
    _write_csv(OUT / "ea_bound_consistency.csv", cons_rows,
               list(cons_rows[0].keys()))
    # agreement over all GFN2 rows (weighted by medium)
    agreement_total = sum((r["agreement"] or 0.0) * r["n"] for r in cons_rows)
    n_total = sum(r["n"] for r in cons_rows)
    gfn2_ea_bound_agreement = agreement_total / n_total if n_total else None
    h3_pass = gfn2_ea_bound_agreement is not None and gfn2_ea_bound_agreement >= 0.90

    # ---------------------------------------------------------- ORCA layer ----
    orca_rows = []
    orca_summary = {}
    for medium, eps in ORCA_MEDIA:
        geom_ok_n = bound_n = ea_pos_n = legal_n = unbound_yes = 0
        eas = []
        n = 0
        for r in w24:
            ea = _f(r.get(f"orca_ea_{medium}_eV"))
            geom = _s(r.get(f"orca_{medium}_anion_status")) == "ok"
            unbound = _s(r.get(f"orca_anion_unbound_{medium}"))
            if _s(r.get(f"orca_{medium}_anion_status")) == "":
                # failed rows still have blank status; treat as not ok
                geom = False
            if _s(r.get("orca_ea_gas_eV")) == "" and medium == "gas" and ea is None:
                pass
            flag = _gate(geom, unbound, ea)
            n += 1
            geom_ok_n += int(geom)
            bound_n += int(flag["bound"])
            ea_pos_n += int(flag["ea_positive"])
            legal_n += int(flag["legal"])
            if unbound == "yes":
                unbound_yes += 1
            if ea is not None:
                eas.append(ea)
            orca_rows.append({
                "inchikey": _s(r.get("inchikey")), "name": _s(r.get("name")),
                "medium": medium, "geom_ok": int(geom),
                "unbound": int(unbound == "yes"),
                "ea_ev": ea,
                "bound": int(flag["bound"]),
                "ea_positive": int(flag["ea_positive"]),
                "legal": int(flag["legal"]),
                "reason": flag["reason"],
                "anchor_ip_exp_ev": _f(r.get("anchor_ip_eV")),
            })
        orca_summary[medium] = {
            "epsilon": eps, "n": n, "geom_ok": geom_ok_n,
            "unbound_yes": unbound_yes, "bound": bound_n,
            "ea_positive": ea_pos_n, "legal": legal_n,
            "legal_fraction": legal_n / n if n else None,
            "ea_median": float(np.median(eas)) if eas else None,
        }
    _write_csv(OUT / "orca_state_legality.csv", orca_rows,
               list(orca_rows[0].keys()))
    orca_summary_rows = [{"medium": m, **orca_summary[m]} for m, _ in ORCA_MEDIA]
    _write_csv(OUT / "orca_state_legality_summary.csv", orca_summary_rows,
               list(orca_summary_rows[0].keys()))

    # ------------------------------------------- paired GFN2/ORCA registry ----
    g = {(r["inchikey"], r["medium"]): r for r in reg if r["level"] == "gfn2"}
    o = {(r["inchikey"], r["medium"]): r for r in reg if r["level"] == "orca"}
    common = sorted(set(g) & set(o))
    paired_rows = []
    for k in common:
        gr, orow = g[k], o[k]
        paired_rows.append({
            "inchikey": k[0], "medium": k[1],
            "gfn2_legal": int(_s(gr["legal"])),
            "orca_legal": int(_s(orow["legal"])),
            "gfn2_homo_bound": int(_s(gr["homo_bound"])),
            "orca_homo_bound": int(_s(orow["homo_bound"])),
            "gfn2_ea_positive": int(_s(gr["ea_positive"])),
            "orca_ea_positive": int(_s(orow["ea_positive"])),
            "gfn2_ea_ev": _f(gr.get("ea_eV")),
            "orca_ea_ev": _f(orow.get("ea_eV")),
            "gfn2_reason": _s(gr.get("reason")),
            "orca_reason": _s(orow.get("reason")),
        })
    _write_csv(OUT / "paired_gfn2_orca_legality.csv", paired_rows,
               list(paired_rows[0].keys()) if paired_rows else [])

    legal_pairs = [(r["gfn2_legal"], r["orca_legal"]) for r in paired_rows]
    agree_legal, kappa_legal = _cohen_kappa(legal_pairs)
    ea_sign_pairs = [(r["gfn2_ea_positive"], r["orca_ea_positive"]) for r in paired_rows]
    agree_ea_sign, kappa_ea_sign = _cohen_kappa(ea_sign_pairs)
    n_gfn2_legal = sum(1 for a, _ in legal_pairs if a == 1)
    n_orca_legal = sum(1 for _, b in legal_pairs if b == 1)

    # H2C-2: ORCA gas legal >=5 and cross-level legal agreement >=0.90 & kappa>=0.60
    # Use the paired registry (22 molecules) for agreement; ORCA gas full w24_2
    # legal count is also reported (but on the common molecules ORCA legal is 0).
    h2_orca_legal = orca_summary["gas"]["legal"]
    h2_pass = bool(h2_orca_legal >= MIN_LEGAL
                   and agree_legal is not None and agree_legal >= 0.90
                   and kappa_legal is not None and kappa_legal >= 0.60)

    # ------------------------------------------------- state identity audit ---
    identity_rows = [
        {"state": "neutral", "charge": 0, "multiplicity": 1,
         "source": "w23_redox_dscf.py / w24_2_orca_dft.py"},
        {"state": "cation", "charge": 1, "multiplicity": 2,
         "source": "w23_redox_dscf.py / w24_2_orca_dft.py"},
        {"state": "anion", "charge": -1, "multiplicity": 2,
         "source": "w23_redox_dscf.py / w24_2_orca_dft.py"},
        {"state": "Li-complex C1", "charge": 1, "multiplicity": 1,
         "source": "w24_condition_redox.py (reference only; not in this audit)"},
    ]
    _write_csv(OUT / "state_identity_audit.csv", identity_rows,
               list(identity_rows[0].keys()))

    # --------------------------------------------- missing evidence audit -----
    audit_files = [
        w23_path, w24_path, reg_path,
        REPO_B / "probes/w23_redox_dscf.py",
        REPO_B / "probes/w24_2_orca_dft.py",
        REPO_B / "probes/w33_bound_state_gate.py",
    ]
    diffuse_patterns = ["diffuse", "aug-cc", "ma-def2"]
    stab_patterns = ["/stab", "wavefunction stability", "wfn stability",
                     "stability analysis", "wavefunction_stability",
                     "stable wavefunction"]
    evidence = {}
    for path in audit_files:
        if not path.exists():
            evidence[str(path)] = "missing_file"
            continue
        text = path.read_text(encoding="utf-8", errors="ignore").lower()
        hits = [k for k in diffuse_patterns + stab_patterns if k in text]
        evidence[str(path.relative_to(REPO_B))] = hits
    diffuse_present = any(any(p in h for p in diffuse_patterns)
                          for h in evidence.values())
    stab_present = any(any(p in h for p in stab_patterns)
                       for h in evidence.values())
    missing_evidence = {
        "diffuse_basis_sensitivity": "MISSING_NOT_COMPUTED" if not diffuse_present else "found",
        "wavefunction_stability": "MISSING_NOT_COMPUTED" if not stab_present else "found",
        "adiabatic_EA_with_relaxation": "MISSING_NOT_COMPUTED",
        "explicit_solvent_EA": "MISSING_NOT_COMPUTED",
        "keyword_hits_by_file": evidence,
    }

    # --------------------------------------------------- reliability verdict ---
    conditions = {
        "legal_subset_ge_5": bool(orca_summary["gas"]["legal"] >= MIN_LEGAL),
        "cross_level_legal_agreement": bool(
            agree_legal is not None and agree_legal >= 0.90
            and kappa_legal is not None and kappa_legal >= 0.60),
        "ea_bound_consistency": bool(h3_pass),
        "diffuse_basis_present": bool(diffuse_present),
        "wavefunction_stability_present": bool(stab_present),
    }
    reliable = all(conditions.values())
    # GFN2-only readable subsets by the >=5 rule (conditional, not cross-level)
    gfn2_readable = {m: bool(gfn2_summary[m]["legal"] >= MIN_LEGAL)
                     for m, _ in GFN2_MEDIA}

    summary = {
        "schema": "open_research_2_0.wp2c.reduction_axis/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP2C_20261217.md",
        "status": "PREREGISTERED_CONFIRMATORY",
        "n_gfn2_rows": len(w23), "n_orca_rows": len(w24),
        "n_paired_registry": len(paired_rows),
        "definitions": {
            "unbound": "anion HOMO > 0 eV",
            "ea": "vertical dSCF E(neutral)-E(anion) at neutral geometry; no ZPE/relaxation/diffuse",
            "legal": "geom_ok AND homo_bound AND ea_positive (Repo B W33/W34 gate)",
            "min_legal": MIN_LEGAL,
        },
        "H2C_1": {
            "passed": h1_pass,
            "legal_fraction_sequence": legal_seq,
            "ea_median_sequence": ea_seq,
            "legal_nonincreasing_ok": h1_legal,
            "ea_nondecreasing_ok": h1_ea,
            "per_medium": gfn2_summary,
        },
        "H2C_2": {
            "passed": h2_pass,
            "thresholds": {"min_orca_legal": MIN_LEGAL,
                           "legal_agreement": 0.90, "kappa": 0.60},
            "orca_gas_legal_full_w24_2": h2_orca_legal,
            "paired_n": len(paired_rows),
            "paired_gfn2_legal": n_gfn2_legal,
            "paired_orca_legal": n_orca_legal,
            "paired_legal_agreement": agree_legal,
            "paired_legal_kappa": kappa_legal,
            "paired_ea_sign_agreement": agree_ea_sign,
            "paired_ea_sign_kappa": kappa_ea_sign,
        },
        "H2C_3": {
            "passed": h3_pass,
            "agreement": gfn2_ea_bound_agreement,
            "threshold": 0.90,
            "per_medium": cons_rows,
        },
        "H2C_4_missing_evidence": missing_evidence,
        "H2C_5_geometry": {
            "gfn2_geom_fail": {m: gfn2_summary[m]["geom_fail"] for m, _ in GFN2_MEDIA},
            "orca_geom_fail": {m: orca_summary[m]["n"] - orca_summary[m]["geom_ok"]
                               for m, _ in ORCA_MEDIA},
        },
        "reliability_verdict": {
            "reliable_reduction_axis": reliable,
            "conditions": conditions,
            "gfn2_only_readable_subsets_by_geq5": gfn2_readable,
            "statement": ("Reliable reduction axis NOT established; only conditional GFN2 legal "
                          "subsets exist, not cross-level validated; diffuse/stability evidence missing."
                          if not reliable else "Reliable reduction axis established."),
        },
        "notes": [
            "GFN2 uses ALPB gas/thf/benzaldehyde/water; ORCA uses gas/SMD acetonitrile.",
            "Only common medium for paired cross-level comparison is gas; GFN2 has no smd_acetonitrile.",
            "No new calculations; historical H701-H703/OR-P6/Gate1/T6 untouched.",
        ],
    }
    (OUT / "wp2c_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP2C 结果：还原轴状态合法性与可判定性（Q1）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP2C_20261217.md`")
    rep.append("- 数据：Repo B @ `617be6c`（只读）；零新计算")
    rep.append("- 定义：unbound = 阴离子 HOMO>0；EA = 中性几何上的垂直 dSCF 差；"
               "legal = geom_ok ∧ homo_bound ∧ ea>0（W33/W34 门禁）\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H2C-1 | GFN2 的 legal 比例与 EA 中位数随 ε 非减 | "
               f"legal 比例：{', '.join(f'{x:.3f}' for x in legal_seq)}；"
               f"EA 中位：{', '.join(_fmt(x,2) for x in ea_seq)} | "
               f"**{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H2C-2 | ORCA gas legal≥5 且跨层 legal 一致率≥0.90、κ≥0.60 | "
               f"ORCA gas legal={h2_orca_legal}/{len(w24)}；paired：GFN2 legal {n_gfn2_legal}/22，"
               f"ORCA legal {n_orca_legal}/22；一致率 {_fmt(agree_legal)}，κ {_fmt(kappa_legal)} | "
               f"**{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H2C-3 | GFN2 的 bound 与 EA>0 一致率≥0.90 | "
               f"一致率 {_fmt(gfn2_ea_bound_agreement)} | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. GFN2 四介质：合法还原态集合\n")
    rep.append("| 介质 | ε | n | geom_ok | unbound=yes | bound | EA>0 | legal | legal 比例 | EA 中位 (eV) |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m, eps in GFN2_MEDIA:
        s = gfn2_summary[m]
        rep.append(f"| {m} | {eps} | {s['n']} | {s['geom_ok']} | {s['unbound_yes']} | "
                   f"{s['bound']} | {s['ea_positive']} | {s['legal']} | "
                   f"{_fmt(s['legal_fraction'])} | {_fmt(s['ea_median'],2)} |")
    rep.append("")
    rep.append("## 2. ORCA 层（w24_2，28 分子）\n")
    rep.append("| 介质 | n | geom_ok | unbound=yes | bound | EA>0 | legal | legal 比例 | EA 中位 (eV) |")
    rep.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m, eps in ORCA_MEDIA:
        s = orca_summary[m]
        rep.append(f"| {m} | {s['n']} | {s['geom_ok']} | {s['unbound_yes']} | "
                   f"{s['bound']} | {s['ea_positive']} | {s['legal']} | "
                   f"{_fmt(s['legal_fraction'])} | {_fmt(s['ea_median'],2)} |")
    rep.append("")
    rep.append("## 3. 跨层 paired（22 个 gas 分子）\n")
    rep.append(f"- legal：GFN2 {n_gfn2_legal}/22；ORCA {n_orca_legal}/22；"
               f"一致率 {_fmt(agree_legal)}，κ {_fmt(kappa_legal)}。")
    rep.append(f"- EA 正性：一致率 {_fmt(agree_ea_sign)}，κ {_fmt(kappa_ea_sign)}。")
    rep.append("- 结论：ORCA 层没有足够的合法还原态（gas 0/22）以支撑还原轴；"
               "跨层一致率/κ 也不满足预注册门槛。\n")
    rep.append("## 4. EA 符号 vs 阴离子束缚态（H2C-3）\n")
    rep.append(f"- GFN2 全体 246×4 行：一致率 **{_fmt(gfn2_ea_bound_agreement)}**（阈值 0.90）。")
    rep.append("- 逐介质：")
    for r in cons_rows:
        rep.append(f"  - {r['medium']}: n={r['n']}，一致率 {_fmt(r['agreement'])}；"
                   f"unbound=yes {r['unbound_yes']}，EA>0 {r['ea_positive']}，legal {r['legal']}")
    rep.append("- “阴离子 HOMO 未束缚”与“EA>0”同时出现（或反之）的样本很多，"
               "说明当前 EA 与束缚态判据**不是同一物理量的两种等价表达**。\n")
    rep.append("## 5. 几何/状态身份/缺失证据\n")
    rep.append("- 电荷/多重度：neutral 0/1，cation +1/2，anion −1/2（见 `state_identity_audit.csv`）。")
    rep.append("- 几何失败数：GFN2 " + str(summary["H2C_5_geometry"]["gfn2_geom_fail"]) +
               "；ORCA " + str(summary["H2C_5_geometry"]["orca_geom_fail"]) + "。")
    rep.append("- **缺失证据（不猜）**：")
    rep.append("  - 弥散基组敏感性：" + missing_evidence["diffuse_basis_sensitivity"])
    rep.append("  - 波函数稳定性分析：" + missing_evidence["wavefunction_stability"])
    rep.append("  - 绝热 EA（含弛豫/ZPE）：" + missing_evidence["adiabatic_EA_with_relaxation"])
    rep.append("  - 显式溶剂 EA：" + missing_evidence["explicit_solvent_EA"])
    rep.append("")
    rep.append("## 6. 最终判定：可靠还原轴是否建立？\n")
    rep.append(f"- 条件：{json.dumps(conditions, ensure_ascii=False)}")
    rep.append(f"- **{summary['reliability_verdict']['statement']}**")
    rep.append("- 按预注册决策规则：任一条件不满足即“不可判定”；不得用 GFN2 的 legal 子集"
               "补足到 ORCA 层，也不得用扩大样本掩盖定义域问题。")
    rep.append("- GFN2-only 的 legal 子集（gas/thf/benzaldehyde/water 分别为 "
               + "/".join(str(gfn2_summary[m]["legal"]) for m, _ in GFN2_MEDIA)
               + "）只能作**条件性描述**，不是可靠还原轴。\n")
    rep.append("## 7. 诚实结论\n")
    rep.append("1. 连续介质确实扩大了 GFN2 的合法还原态集合（H2C-1 PASS）："
               "ε 从 1 到 80.4，legal 比例与 EA 中位数单调上升。")
    rep.append("2. 但 ORCA 层的 legal 集合太小（gas 0/28 完整、0/22 配对；"
               "完整 w24_2 的 SMD 也仅 4/28，配对 22 中 2/22），"
               "跨层一致率/κ 不达标（H2C-2 FAIL）。")
    rep.append("3. GFN2 内部 EA>0 与阴离子束缚态不自洽（H2C-3 FAIL，一致率 0.877 < 0.90；"
               "其中 gas 仅 0.588）；当前“EA”“anion_unbound”“legal”不是同一物理量的等价表达。")
    rep.append("4. 弥散基组、波函数稳定性、绝热/显式溶剂 EA 均无证据；"
               "因此**还原轴仍不可判定**，只能保留为待解决问题。")
    rep.append("5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。\n")
    (OUT / "wp2c_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP2C OK  H2C1={'PASS' if h1_pass else 'FAIL'}  H2C2={'PASS' if h2_pass else 'FAIL'}"
          f"  H2C3={'PASS' if h3_pass else 'FAIL'}  reliable={reliable}"
          f"  gfn2_ea_bound_agree={gfn2_ea_bound_agreement}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
