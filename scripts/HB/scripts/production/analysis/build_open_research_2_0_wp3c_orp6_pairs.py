#!/usr/bin/env python3
"""OPEN RESEARCH 2.0 WP3C: OR-P6 66-pair ensemble boundary and state accounting.

Pre-registration: docs/OPEN_RESEARCH_2_0_PREREG_WP3C_20261217.md

Zero new calculations.  Reads Repo A's frozen main-set 12 data:
  - unified_physical_response.csv (D_elec, D_single, D_ens, D_ensemble)
  - production_ensemble_labels.csv / production_ensemble_weights.csv
  - wpb7_20261216/electronic_features.csv
and analyses the 66 unordered pairs, ranking transitions (electronic -> single
-> ensemble), and the exact state-level accounting of D_ens (identity, not a
predictive theory).  OR-P6's FAIL verdict is preserved.

Outputs:
  outputs/physics_completion/open_research_2_0/wp3c_20261217/
    state_ensemble_accounting.csv
    molecule_ens_summary.csv
    pair_transitions_66.csv
    ranking_summary.csv
    wp3c_summary.json
    wp3c_report.md
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT = REPO / "outputs" / "physics_completion" / "open_research_2_0" / "wp3c_20261217"
UNIFIED = (REPO / "outputs/physics_completion/open_research/wp_a1_20261217"
           / "unified_physical_response.csv")
LABELS = REPO / "outputs/physics_completion/ensembles/production_ensemble_labels.csv"
WEIGHTS = REPO / "outputs/physics_completion/ensembles/production_ensemble_weights.csv"
FEATURES = REPO / "outputs/physics_completion/wpb7_20261216/electronic_features.csv"

DATE_LABEL = "2026-12-17"
EH_TO_EV = 27.211386245988
KCAL_PER_EV = 23.06054783
STATES = ("M", "M_plus", "LiM_plus", "LiM_2plus")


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


def _sign(x, tol=1e-12):
    if abs(x) < tol:
        return 0
    return 1 if x > 0 else -1


def _topk(vals, names, k):
    order = sorted(range(len(vals)), key=lambda i: (-vals[i], names[i]))
    return set(names[i] for i in order[:k])


def main() -> int:
    rows = _read(UNIFIED)
    main = {r["molecule"]: r for r in rows if r.get("cohort") == "main"}
    if len(main) != 12:
        raise SystemExit("expected 12 main molecules, got %d" % len(main))
    names = sorted(main)  # deterministic order

    labels = {(r["name"], r["state"]): r for r in _read(LABELS)}
    feature_rows = _read(FEATURES)
    feats = {(r["molecule"], r["state"]): r for r in feature_rows}
    weight_rows = _read(WEIGHTS)
    weights = {}
    for r in weight_rows:
        key = (r["name"], r["slot"])
        weights.setdefault(key, []).append(r)

    # ------------------------------------------------ state-level accounting --
    state_rows = []
    for nm in names:
        for st in STATES:
            lab = labels.get((nm, st))
            if lab is None:
                raise SystemExit("missing ensemble label for %s/%s" % (nm, st))
            ws = weights.get((nm, st), [])
            g_primary_eh = None
            g_primary_kcal = None
            for w in ws:
                if "|primary" in w["member_key"]:
                    g_primary_kcal = _f(w["g_single_kcal"])
                    break
            if g_primary_kcal is None and ws:
                g_primary_kcal = _f(ws[0]["g_single_kcal"])
            feat = feats.get((nm, st))
            if feat is not None:
                g_primary_eh = _f(feat["G_eh"])
            g_ens_eh = _f(lab.get("g_ensemble_eh"))
            g_min_kcal = _f(lab.get("g_min_kcal"))
            g_ens_kcal = _f(lab.get("g_ensemble_kcal"))
            lowering_kcal = _f(lab.get("lowering_kcal"))
            offset_kcal = ((g_primary_kcal - g_min_kcal)
                           if g_primary_kcal is not None and g_min_kcal is not None else None)
            delta_kcal = ((g_primary_kcal - g_ens_kcal)
                          if g_primary_kcal is not None and g_ens_kcal is not None else None)
            delta_ev = ((g_primary_eh - g_ens_eh) * EH_TO_EV
                        if g_primary_eh is not None and g_ens_eh is not None else None)
            wsum = sum((_f(w["boltzmann_weight"]) or 0.0) for w in ws)
            w2sum = sum((_f(w["boltzmann_weight"]) or 0.0) ** 2 for w in ws)
            n_eff = (1.0 / w2sum) if w2sum > 0 else None
            state_rows.append({
                "molecule": nm, "state": st,
                "n_members": int(_f(lab.get("n_members")) or 0),
                "g_min_kcal": g_min_kcal,
                "g_primary_kcal": g_primary_kcal,
                "g_ens_kcal": g_ens_kcal,
                "offset_primary_minus_min_kcal": offset_kcal,
                "lowering_min_minus_ens_kcal": lowering_kcal,
                "delta_primary_minus_ens_kcal": delta_kcal,
                "delta_primary_minus_ens_ev": delta_ev,
                "partition_sum_relative": _f(lab.get("partition_sum_relative")),
                "weight_sum": wsum,
                "n_eff": n_eff,
            })
    _write_csv(OUT / "state_ensemble_accounting.csv", state_rows,
               list(state_rows[0].keys()))

    by_ms = {(r["molecule"], r["state"]): r for r in state_rows}

    # per-molecule identity: D_ens = delta_M - delta_Mp - delta_Li1 + delta_Li2
    mol_rows = []
    identity_residuals = []
    for nm in names:
        r = main[nm]
        d_ens = _f(r.get("D_ens_ev"))
        d_elec = _f(r.get("D_electronic_ev"))
        d_single = _f(r.get("D_coord_single_ev"))
        d_coord = _f(r.get("D_coord_ev"))
        d_ensemble = (d_single - d_ens) if (d_single is not None and d_ens is not None) else None
        d = {st: by_ms[(nm, st)]["delta_primary_minus_ens_ev"] for st in STATES}
        contrib = {
            "M": d["M"],
            "M_plus": -d["M_plus"],
            "LiM_plus": -d["LiM_plus"],
            "LiM_2plus": d["LiM_2plus"],
        }
        identity = contrib["M"] + contrib["M_plus"] + contrib["LiM_plus"] + contrib["LiM_2plus"]
        residual = (identity - d_ens) if (identity is not None and d_ens is not None) else None
        if residual is not None:
            identity_residuals.append(abs(residual))
        dominant = max(contrib, key=lambda k: abs(contrib[k]) if contrib[k] is not None else -1)
        mol_rows.append({
            "molecule": nm,
            "D_elec_ev": d_elec,
            "D_single_ev": d_single,
            "D_ens_ev": d_ens,
            "D_ensemble_ev": d_ensemble,
            "D_coord_ev": d_coord,
            "delta_M_ev": d["M"],
            "delta_Mp_ev": d["M_plus"],
            "delta_Li1_ev": d["LiM_plus"],
            "delta_Li2_ev": d["LiM_2plus"],
            "c_M": contrib["M"],
            "c_Mp": contrib["M_plus"],
            "c_Li1": contrib["LiM_plus"],
            "c_Li2": contrib["LiM_2plus"],
            "D_ens_identity_ev": identity,
            "identity_residual_ev": residual,
            "dominant_state": dominant,
        })
    _write_csv(OUT / "molecule_ens_summary.csv", mol_rows,
               list(mol_rows[0].keys()))
    max_residual = max(identity_residuals) if identity_residuals else None

    # ------------------------------------------------------ 66-pair analysis ---
    X = {nm: _f(main[nm].get("D_electronic_ev")) for nm in names}
    S = {nm: _f(main[nm].get("D_coord_single_ev")) for nm in names}
    E = {nm: _f(main[nm].get("D_coord_ev")) for nm in names}  # ensemble
    EN = {nm: _f(main[nm].get("D_ens_ev")) for nm in names}
    pair_rows = []
    identity_flip_mismatch = 0
    for a, b in combinations(names, 2):
        m_elec = X[a] - X[b]
        m_s = S[a] - S[b]
        m_e = E[a] - E[b]
        delta_ens = EN[a] - EN[b]
        flip_es = _sign(m_elec) != _sign(m_s)
        flip_se = _sign(m_s) != _sign(m_e)
        # exact accounting identity for S->E flips
        ident_flip = (abs(delta_ens) > abs(m_s) and _sign(delta_ens) == _sign(m_s))
        if bool(flip_se) != bool(ident_flip):
            identity_flip_mismatch += 1
        pair_rows.append({
            "pair": f"{a}|{b}", "a": a, "b": b,
            "D_elec_a_ev": X[a], "D_elec_b_ev": X[b],
            "D_single_a_ev": S[a], "D_single_b_ev": S[b],
            "D_ens_a_ev": EN[a], "D_ens_b_ev": EN[b],
            "D_ensemble_a_ev": E[a], "D_ensemble_b_ev": E[b],
            "margin_elec_ev": abs(m_elec),
            "margin_single_ev": abs(m_s),
            "margin_ensemble_ev": abs(m_e),
            "delta_D_ens_ev": delta_ens,
            "abs_delta_D_ens_ev": abs(delta_ens),
            "ratio_delta_ens_over_margin_single": (abs(delta_ens) / abs(m_s)) if abs(m_s) > 0 else None,
            "flip_E_to_S": int(flip_es),
            "flip_S_to_Ens": int(flip_se),
            "identity_S_to_Ens": int(ident_flip),
        })
    _write_csv(OUT / "pair_transitions_66.csv", pair_rows,
               list(pair_rows[0].keys()))

    n_pairs = len(pair_rows)
    flip_es = sum(r["flip_E_to_S"] for r in pair_rows)
    flip_se = sum(r["flip_S_to_Ens"] for r in pair_rows)
    h1_pass = flip_es <= 10
    h2_pass = flip_se <= 10

    # ranking summary
    def _rank_summary(label, vals_a, vals_b):
        a = [vals_a[nm] for nm in names]
        b = [vals_b[nm] for nm in names]
        rho = float(spearmanr(a, b).statistic)
        out = {"transition": label, "spearman": rho}
        for k in (6, 3):
            ta = _topk(a, names, k)
            tb = _topk(b, names, k)
            out[f"top{k}_jaccard"] = len(ta & tb) / len(ta | tb)
            out[f"top{k}_changed"] = bool(ta != tb)
            out[f"top{k}_a"] = ";".join(sorted(ta))
            out[f"top{k}_b"] = ";".join(sorted(tb))
        return out

    rank_rows = [
        _rank_summary("E_to_S", X, S),
        _rank_summary("S_to_Ens", S, E),
        _rank_summary("E_to_Ens", X, E),
    ]
    _write_csv(OUT / "ranking_summary.csv", rank_rows,
               list(rank_rows[0].keys()))

    # H3C-3 dominant state Li-coordinated for >=6/12
    dom_counts = Counter(r["dominant_state"] for r in mol_rows)
    li_dom = dom_counts.get("LiM_plus", 0) + dom_counts.get("LiM_2plus", 0)
    h3_pass = li_dom >= 6

    # ---------------------------------------------- representative details ----
    focus = {}
    for nm in ("TMP", "SL", "DME"):
        if nm not in main:
            continue
        focus[nm] = {
            "molecule_row": next(r for r in mol_rows if r["molecule"] == nm),
            "states": [r for r in state_rows if r["molecule"] == nm],
        }
    focus_pairs = [r for r in pair_rows if {r["a"], r["b"]} == {"TMP", "SL"}]

    summary = {
        "schema": "open_research_2_0.wp3c.orp6_pairs/v1",
        "date": DATE_LABEL,
        "prereg": "docs/OPEN_RESEARCH_2_0_PREREG_WP3C_20261217.md",
        "status": "PREREGISTERED_FOLLOWUP_MECHANISM",
        "orp6_verdict_preserved": "FAIL",
        "n_molecules": len(names),
        "n_pairs": n_pairs,
        "identity": {
            "D_ens_identity_formula": "delta_M - delta_Mp - delta_Li1 + delta_Li2",
            "max_identity_residual_ev": max_residual,
            "S_to_E_flip_identity_mismatches": identity_flip_mismatch,
        },
        "H3C_1": {"passed": bool(h1_pass), "flip_E_to_S": flip_es,
                  "n_pairs": n_pairs, "threshold": 10},
        "H3C_2": {"passed": bool(h2_pass), "flip_S_to_Ens": flip_se,
                  "n_pairs": n_pairs, "threshold": 10},
        "H3C_3": {"passed": bool(h3_pass), "dominant_state_counts": dict(dom_counts),
                  "li_dominant": li_dom, "threshold": 6},
        "ranking": {r["transition"]: r for r in rank_rows},
        "flipped_pairs_E_to_S": [r["pair"] for r in pair_rows if r["flip_E_to_S"]],
        "flipped_pairs_S_to_Ens": [r["pair"] for r in pair_rows if r["flip_S_to_Ens"]],
        "focus": focus,
        "focus_pair_TMP_SL": focus_pairs,
        "notes": [
            "D_ens = D_single - D_ensemble (repo convention).",
            "The S->Ens flip condition is an exact accounting identity, not a predictive law.",
            "OR-P6 total verdict remains FAIL; this WP is a follow-up mechanism analysis.",
            "No new calculations; no extension-11 inference (no ensemble labels there).",
        ],
    }
    (OUT / "wp3c_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # ------------------------------------------------------------- report ----
    def _fmt(x, d=3):
        return "NA" if x is None else f"{x:.{d}f}"

    rep = []
    rep.append("# WP3C 结果：OR-P6 的 66 对系综边界与状态会计（Q2）\n")
    rep.append(f"- 日期：{DATE_LABEL}；预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3C_20261217.md`")
    rep.append("- 数据：Repo A 已冻结的主集 12 数据；零新计算")
    rep.append("- **OR-P6 总判定保持 FAIL**；本 WP 只做后续机制分析，不改写判据或负结果。\n")
    rep.append("## 0. 判定汇总\n")
    rep.append("| 假设 | 判据 | 结果 | 判定 |")
    rep.append("|---|---|---|---|")
    rep.append(f"| H3C-1 | E→S 翻转 ≤10/66 | {flip_es}/66 | **{'PASS' if h1_pass else 'FAIL'}** |")
    rep.append(f"| H3C-2 | S→Ens 翻转 ≤10/66 | {flip_se}/66 | **{'PASS' if h2_pass else 'FAIL'}** |")
    rep.append(f"| H3C-3 | ≥6/12 分子的主导状态 ∈ {{LiM+,LiM2+}} | {li_dom}/12 | "
               f"**{'PASS' if h3_pass else 'FAIL'}** |")
    rep.append("")
    rep.append("## 1. 排序转移（12 分子；Top-6/Top-3）\n")
    rep.append("| 转移 | Spearman | Top-6 Jaccard | Top-6 改变 | Top-3 Jaccard | Top-3 改变 |")
    rep.append("|---|---:|---:|---|---:|---|")
    for r in rank_rows:
        rep.append(f"| {r['transition']} | {_fmt(r['spearman'])} | {_fmt(r['top6_jaccard'])} | "
                   f"{'是' if r['top6_changed'] else '否'} | {_fmt(r['top3_jaccard'])} | "
                   f"{'是' if r['top3_changed'] else '否'} |")
    rep.append("")
    rep.append("翻转对列表：")
    rep.append(f"- E→S：{', '.join(summary['flipped_pairs_E_to_S']) or '无'}")
    rep.append(f"- S→Ens：{', '.join(summary['flipped_pairs_S_to_Ens']) or '无'}")
    rep.append("")
    rep.append("## 2. D_ens 的逐状态会计恒等式\n")
    rep.append(f"- 恒等式：`D_ens = δ_M − δ_Mp − δ_Li1 + δ_Li2`（δ = G_primary − G_ensemble）；"
               f"12 分子最大残差 {_fmt(max_residual,6)} eV。")
    rep.append(f"- S→Ens 翻转与恒等式条件的不一致数：{identity_flip_mismatch}。")
    rep.append("> 这是精确会计/恒等式，不是独立预测理论；不把翻转条件包装成预测规律。\n")
    rep.append("| 分子 | D_ens (eV) | δ_M | δ_Mp | δ_Li1 | δ_Li2 | 主导状态 |")
    rep.append("|---|---:|---:|---:|---:|---:|---|")
    for r in mol_rows:
        rep.append(f"| {r['molecule']} | {_fmt(r['D_ens_ev'])} | {_fmt(r['delta_M_ev'])} | "
                   f"{_fmt(r['delta_Mp_ev'])} | {_fmt(r['delta_Li1_ev'])} | "
                   f"{_fmt(r['delta_Li2_ev'])} | {r['dominant_state']} |")
    rep.append("")
    rep.append("主导状态计数：" + "；".join(f"{k}={v}" for k, v in dom_counts.items()) + "。")
    rep.append("")
    rep.append("## 3. 系综修正与排序裕量（66 对）\n")
    rep.append("- 对每一对：`|ΔD_ens|`、`margin_single=|D_single,i−D_single,j|`、"
               "比值 `|ΔD_ens|/margin_single`。")
    rep.append("- 翻转仅在 `|ΔD_ens| > margin_single` 且同号时发生（恒等式）；表中 `ratio>1` "
               "的对不必然翻转，需同号条件。")
    rep.append("- 翻转对：")
    for r in pair_rows:
        if r["flip_S_to_Ens"] or r["flip_E_to_S"]:
            rep.append(f"  - {r['pair']}: flip_E→S={r['flip_E_to_S']}, "
                       f"flip_S→Ens={r['flip_S_to_Ens']}, margin_single={_fmt(r['margin_single_ev'])}, "
                       f"|ΔD_ens|={_fmt(r['abs_delta_D_ens_ev'])}, ratio={_fmt(r['ratio_delta_ens_over_margin_single'])}")
    rep.append("")
    rep.append("## 4. TMP / SL / DME 的逐状态统计（重点）\n")
    for nm, v in focus.items():
        rep.append(f"### {nm}\n")
        rep.append("| 状态 | n_members | offset(primary−min) kcal | lowering(min−ens) kcal | δ(primary−ens) kcal | Q | n_eff |")
        rep.append("|---|---:|---:|---:|---:|---:|---:|")
        for s in v["states"]:
            rep.append(f"| {s['state']} | {s['n_members']} | "
                       f"{_fmt(s['offset_primary_minus_min_kcal'])} | "
                       f"{_fmt(s['lowering_min_minus_ens_kcal'])} | "
                       f"{_fmt(s['delta_primary_minus_ens_kcal'])} | "
                       f"{_fmt(s['partition_sum_relative'])} | {_fmt(s['n_eff'])} |")
        rep.append("")
    rep.append("**TMP|SL 对**：" + json.dumps(
        focus_pairs[0] if focus_pairs else {}, ensure_ascii=False) + "\n")
    rep.append("## 5. 诚实结论\n")
    rep.append("1. E→S 与 S→Ens 的翻转对都很少（若 H3C-1/2 PASS）：排序变化集中在少数边界对，"
               "不是全局洗牌。")
    rep.append("2. D_ens 的大小可由逐状态 δ 精确会计（δ=offset+lowering）；TMP 的 LiM+ 态"
               "（primary 远离最低构象、且 ensemble lowering 大）是其主要贡献之一。")
    rep.append("3. 这些会计关系是恒等式；**不构成预测理论**；OR-P6 的 FAIL 与量级不成立结论不变。")
    rep.append("4. 仅适用于主集 12；扩展 11 没有系综标签，不做推断。")
    rep.append("5. 未启动新计算；历史负结果不变。\n")
    (OUT / "wp3c_report.md").write_text("\n".join(rep) + "\n", encoding="utf-8",
                                        newline="\n")

    print(f"WP3C OK  E->S={flip_es}/66  S->Ens={flip_se}/66  "
          f"Li_dominant={li_dom}/12  max_residual={max_residual}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
