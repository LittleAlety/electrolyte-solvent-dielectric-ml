# DESIGN-07 ADDENDUM — 用户授权的新来源提取与后验外部验证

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

1. **正向外部（b=1，24 个内部实测点）**：λ=1（M09 等价）曲线等权 RMSE **0.156**、MAE 0.153；λ=2/3 RMSE 0.291；λ=0 为 3.081。λ=1 在 PC+DME 新来源上正向误差很小，支持其外推稳健性（描述性；n=6 曲线/24 任务）。
2. **实测网格逆向（b=1，tol=±1，主协议）**：oracle **0/18**（6 曲线×3 目标），所有 λ 均为 0；原因是该来源每个温度只有 4 个内部组成点，扣除最近中点校准后仅剩 3 个候选，而 f=0.25/0.50/0.75 目标与最近候选的介电差 >1（最小约 3.6）。因此实测网格主指标外部评估为 **NOT_EVALUABLE_BY_REACHABILITY**，不是模型失败或成功；接受率 0、命中 0 仅反映不可达。
3. **独立连续 PCHIP 补充（held-out 实测点，排除校准点，x∈[0.05,0.95]，禁止外推；后验补充）**：oracle 1.0；λ=1 全任务成功 **100.0%**（18/18，接受率 100.0%），λ=2/3 亦为 100.0%；λ=2 亦 100%；λ=0 仅 5.6%。低功效（6 曲线/18 任务），PCHIP 在稀疏点上插值不确定；仅作描述性外部支持，不替代预注册盲测。数据在 `external_inverse_pchip_rows.csv`。
4. 与 D07 结论一致：固定 λ=1/M09 在新来源正向误差最低且在连续 PCHIP 逆向不劣于 λ=2/3；没有证据支持用任务级选模替代固定 RK1；没有新盲测或前瞻实验声明。

## 追加门

- **D7-G12（post-hoc new-source external）**：`PARTIAL_EXTRACTED` — 新 DOI 提取成功（Barthel 2000）；正向外部 λ=1 RMSE 0.156（n=24，描述性支持）；实测网格逆向因稀疏网格不可达（oracle 0/18，NOT_EVALUABLE）；连续 PCHIP 补充 λ=1 18/18（低功效、后验）。
- D7-G9 预注册盲测保持 `NOT_TESTED`；D7-G10 前瞻保持 `NOT_TESTED`；原始 D7-G0–G11 不改。
- 复现命令：`python scripts/design07/extract_new_sources.py && python scripts/design07/external_validate.py`；结果与哈希见 `outputs/design07/new_sources/`。
