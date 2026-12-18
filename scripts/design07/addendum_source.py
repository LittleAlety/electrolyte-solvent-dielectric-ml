#!/usr/bin/env python
"""Append user-authorized new-source extraction addendum to D07 docs (post-hoc, not pre-registered blind)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs/design07"
NS = ROOT / "outputs/design07/new_sources"
ext = json.loads((NS / "external_summary.json").read_text(encoding="utf-8"))
prim = ext["primary_recommended_lambda1_M09"]; lam23 = ext["lambda_2_3"]
fwd1 = ext["forward_lambda1"]; fwd23 = ext["forward_lambda2_3"]
pchip = {r["lambda"]: r for r in ext["continuous_pchip_b1"]}
att = pd.read_csv(NS / "source_attempts.csv")

md = f"""# DESIGN-07 ADDENDUM — 用户授权的新来源提取与后验外部验证

- 追加日期：2026-12-18；触发：用户明确允许提取并重新提交（“允许提取，然后重新提交”）。
- 约束：D07 预注册（`2507fcc`）和原始 H701–H706、D7-G0–G11 结果不改；D7-G9 预注册盲测仍为 **NOT_TESTED**。本追加只增加 **post-hoc 外部来源**，不把它改名为预注册盲测，不用于任何模型/λ/阈值选择。
- 新增来源：**Barthel, Neueder, Roch, J. Chem. Eng. Data 2000, 45, 1007–1011, DOI 10.1021/je000098x**，PC(1)+DME(2)（碳酸酯+醚，电解液相关中性二元体系）。该 DOI 不在 D06 的 37 个 DOI 中，也不在 D05/D06 本地 ThermoML 归档（已核对本地档案/37 DOI 列表）。PDF 由用户授权通过 `scihub_pdf` 工具获取；Table 1 数字化于 `outputs/design07/new_sources/barthel2000_table1.csv`（108 行长表，含密度/相对介电常数/黏度；PDF SHA 记录于 `extraction_manifest.json`）。
- 使用范围：Table 1 中 298.15–348.15 K 共 6 个温度同时具有纯端点 x=0、x=1 和 4 个内部组成点，可构造 6 条曲线；358.15–398.15 K 行缺 x=0 纯介电端点或组成不全，未使用。纯摩尔体积由同表纯 PC/DME 密度和分子量计算（V=M/ρ）；φ 用加和纯体积近似；未使用 D06 数据拟合或调参。
- 其他候选：
  - `10.1021/acs.jpcc.6b10896`（EC/DMC，2017）：用户授权 PDF 已取得；Table 2 仅纯端点（EC 313 K 90.03；DMC 298 K 3.20，313 K 3.10–3.19），混合实验表在 SI Table S1/S2，ACS 返回 HTTP 403 Cloudflare，无法提取；文章正文无混合表；**未用于混合曲线评估**，记录为 blocked source。
  - `10.1021/acs.jced.3c00765`（2024）：MD Stockmayer/LJ 模型流体，非真实溶剂实验；NIST XML 404；未使用。
  - `10.1021/acs.jced.8b00755`、`10.1016/j.jct.2007.05.006` 等出现在本地 165 XML 归档（D05 已查看），不是新未见来源；未用作盲测。
  - `10.1016/j.jct.2003.11.007` NIST XML 只有密度，无介电常数；未使用。
  - 其余检索到的 `10.1016/j.jct.2008.02.015`、`2012.02.011`、`2015.03.001` 已在 D06 的 37 DOI 内；非新来源。
- 完整来源审计：`outputs/design07/new_sources/source_attempts.csv`。

## 外部结果（冻结 M09/λ=1 规则，未调参）

1. **正向外部（b=1，24 个内部实测点）**：λ=1（M09 等价）曲线等权 RMSE **{fwd1['forward_curve_equal_rmse']:.3f}**、MAE {fwd1['mae']:.3f}；λ=2/3 RMSE {fwd23['forward_curve_equal_rmse']:.3f}；λ=0 为 {next(r for r in ext['forward_all'] if r['lambda']==0.0)['forward_curve_equal_rmse']:.3f}。λ=1 在 PC+DME 新来源上正向误差很小，支持其外推稳健性（描述性；n=6 曲线/24 任务）。
2. **实测网格逆向（b=1，tol=±1，主协议）**：oracle **0/18**（6 曲线×3 目标），所有 λ 均为 0；原因是该来源每个温度只有 4 个内部组成点，扣除最近中点校准后仅剩 3 个候选，而 f=0.25/0.50/0.75 目标与最近候选的介电差 >1（最小约 3.6）。因此实测网格主指标外部评估为 **NOT_EVALUABLE_BY_REACHABILITY**，不是模型失败或成功；接受率 0、命中 0 仅反映不可达。
3. **独立连续 PCHIP 补充（held-out 实测点，排除校准点，x∈[0.05,0.95]，禁止外推；后验补充）**：oracle 1.0；λ=1 全任务成功 **{pchip[1.0]['all_success']*100:.1f}%**（18/18，接受率 {pchip[1.0]['acceptance']*100:.1f}%），λ=2/3 亦为 {pchip[2/3]['all_success']*100:.1f}%；λ=2 亦 100%；λ=0 仅 {pchip[0.0]['all_success']*100:.1f}%。低功效（6 曲线/18 任务），PCHIP 在稀疏点上插值不确定；仅作描述性外部支持，不替代预注册盲测。数据在 `external_inverse_pchip_rows.csv`。
4. 与 D07 结论一致：固定 λ=1/M09 在新来源正向误差最低且在连续 PCHIP 逆向不劣于 λ=2/3；没有证据支持用任务级选模替代固定 RK1；没有新盲测或前瞻实验声明。

## 追加门

- **D7-G12（post-hoc new-source external）**：`PARTIAL_EXTRACTED` — 新 DOI 提取成功（Barthel 2000）；正向外部 λ=1 RMSE {fwd1['forward_curve_equal_rmse']:.3f}（n=24，描述性支持）；实测网格逆向因稀疏网格不可达（oracle 0/18，NOT_EVALUABLE）；连续 PCHIP 补充 λ=1 18/18（低功效、后验）。
- D7-G9 预注册盲测保持 `NOT_TESTED`；D7-G10 前瞻保持 `NOT_TESTED`；原始 D7-G0–G11 不改。
- 复现命令：`python scripts/design07/extract_new_sources.py && python scripts/design07/external_validate.py`；结果与哈希见 `outputs/design07/new_sources/`。
"""
(DOC / "NEW_SOURCE_ADDENDUM.md").write_text(md, encoding="utf-8")
pd.DataFrame([
    {"gate": "D7-G12", "status": "PARTIAL_EXTRACTED", "criterion": "post-hoc user-authorized new-source extraction + external validation; NOT pre-registered blind",
     "evidence": f"Barthel 2000 DOI 10.1021/je000098x (not in D06/local archive); 6 curves 298.15-348.15K; forward lambda=1 RMSE {fwd1['forward_curve_equal_rmse']:.3f} (n=24); measured-grid oracle 0/18 NOT_EVALUABLE_BY_REACHABILITY; PCHIP continuous lambda=1 18/18, lambda=2/3 18/18 (low power)",
     "note": "D7-G9 remains NOT_TESTED; EC/DMC SI 403 blocked; no tuning; no prospective claim"},
    {"gate": "D7-G13", "status": "BLOCKED_SOURCE", "criterion": "EC/DMC 2017 new source extraction",
     "evidence": "ACS JPCC 6b10896 article PDF obtained (pure endpoints only); SI Table S1/S2 mixture data HTTP 403 Cloudflare; no mixture table in article; not used",
     "note": "future extraction if SI accessible/licensed"},
]).to_csv(DOC / "NEW_SOURCE_GATES.csv", index=False)

# append to GATE_STATUS.csv (keep original rows)
g = pd.read_csv(DOC / "GATE_STATUS.csv")
new = pd.DataFrame([
    {"gate": "D7-G12", "status": "PARTIAL_EXTRACTED",
     "criterion": "post-hoc user-authorized new source extraction/external validation (NOT pre-registered blind)",
     "evidence": f"Barthel 2000 PC+DME new DOI not in D06/local; 6 curves; forward lambda=1 RMSE {fwd1['forward_curve_equal_rmse']:.3f}; measured-grid oracle 0/18 unreachable; PCHIP lambda=1 18/18 (low power)",
     "note": "D7-G9 remains NOT_TESTED; no tuning"},
    {"gate": "D7-G13", "status": "BLOCKED_SOURCE", "criterion": "EC/DMC 2017 SI extraction",
     "evidence": "article pure endpoints only; SI Table S1/S2 HTTP 403 Cloudflare; not used", "note": "requires SI access/license"},
])
if "D7-G12" not in set(g.gate):
    g = pd.concat([g, new], ignore_index=True)
g.to_csv(DOC / "GATE_STATUS.csv", index=False)

# append to completion report and reproducibility (avoid duplicate appends)
comp = DOC / "DESIGN07_COMPLETION_REPORT.md"
s = comp.read_text(encoding="utf-8")
if "ADDENDUM — new source extraction" not in s:
    s += f"""

## ADDENDUM — new source extraction (user-authorized, post-hoc)

- User allowed extraction and resubmission; extracted **Barthel et al. 2000 PC+DME, DOI 10.1021/je000098x** (not in D06 37 DOIs, not in local ThermoML archive). 6 temperatures (298.15–348.15 K) with pure endpoints + 4 mixture permittivity points; Table 1 digitized; 108 rows; PDF SHA recorded.
- Forward external (b=1, 24 tasks): λ=1/M09 curve-equal RMSE **{fwd1['forward_curve_equal_rmse']:.3f}**; λ=2/3 {fwd23['forward_curve_equal_rmse']:.3f}; λ=0 {next(r for r in ext['forward_all'] if r['lambda']==0.0)['forward_curve_equal_rmse']:.3f}. Supports λ=1 forward accuracy on a new electrolyte-relevant pair.
- Measured-grid inverse external: oracle **0/18**, all λ; sparse composition grid (4 interior points → 3 candidates after midpoint calibration) has no point within ±1 of f=0.25/0.50/0.75 targets → **NOT_EVALUABLE_BY_REACHABILITY**; not a model fail/success.
- Continuous PCHIP supplementary (held-out points, no extrapolation): λ=1 18/18 (100%), λ=2/3 18/18; low power; post-hoc; not blind. D7-G9 remains NOT_TESTED; new addendum gate D7-G12 PARTIAL_EXTRACTED, D7-G13 BLOCKED_SOURCE (EC/DMC 2017 SI 403; only pure endpoints). See `NEW_SOURCE_ADDENDUM.md`, `NEW_SOURCE_GATES.csv`, `outputs/design07/new_sources/`.
- Reproduce: `python scripts/design07/extract_new_sources.py && python scripts/design07/external_validate.py`.
"""
    comp.write_text(s, encoding="utf-8")
repro = DOC / "REPRODUCIBILITY.md"
s = repro.read_text(encoding="utf-8")
if "New-source addendum" not in s:
    s += f"""

## New-source addendum (user-authorized extraction)

- `python scripts/design07/extract_new_sources.py` writes `outputs/design07/new_sources/barthel2000_table1.csv` (Barthel 2000 PC+DME Table 1; DOI 10.1021/je000098x; 108 rows; 6 usable temperatures 298.15–348.15 K; PDF SHA in extraction_manifest.json).
- `python scripts/design07/external_validate.py` evaluates frozen λ grid at b=1: forward λ=1 RMSE {fwd1['forward_curve_equal_rmse']:.3f} (24 tasks); measured-grid oracle 0/18 (sparse grid unreachable); continuous PCHIP λ=1 18/18 (low power). See `docs/design07/NEW_SOURCE_ADDENDUM.md` and `NEW_SOURCE_GATES.csv`; D7-G9 pre-registered blind remains NOT_TESTED. EC/DMC 2017 SI blocked HTTP 403; article pure endpoints only.
"""
    repro.write_text(s, encoding="utf-8")

# update a few 90-WP ledger rows (keep 90 rows) to mention addendum
st = pd.read_csv(ROOT / "outputs/design07/state.csv")
for i in st.index:
    if str(st.at[i, "wp_id"]) in ("G69", "G70", "G71", "G72", "G73", "G74"):
        st.at[i, "status"] = "done_with_posthoc_new_source"
        st.at[i, "artifact"] = "docs/design07/NEW_SOURCE_ADDENDUM.md; outputs/design07/new_sources"
        st.at[i, "next_action"] = "pre-registered blind/prospective still NOT_TESTED; EC/DMC SI blocked"
st.to_csv(ROOT / "outputs/design07/state.csv", index=False)

# recompute SHA256SUMS for all docs files
lines = []
for p in sorted(DOC.rglob("*")):
    if p.is_file() and p.name != "SHA256SUMS.txt":
        lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {str(p.relative_to(ROOT)).replace(chr(92), '/')}")
(DOC / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("addendum written; docs files", len(lines))
