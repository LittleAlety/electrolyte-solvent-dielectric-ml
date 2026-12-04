本轮更正见 [子代理协同推进记录](SUBAGENT_PROGRESS_20261203.md)。当前 Sμ 使用 σ/均值，原0.41为相对极差；OA零数值表结论已更正；A0/A1重新按准入及分组验证计算，旧队列数值保留作历史记录。

# B779 CLAIM LEDGER — v7.7 总账（Round 9 更新）

**版本**：v7.7 进行中（非最终验收）
**分级**：`CONFIRMED` / `SUPPORTED` / `EXPLORATORY` / `UNRESOLVED` / `NOT_TESTABLE` / `BLOCKED`

> 规则：每条 claim 只在自己的样本上评分；不因合并层而被升级；无法达到的标 NOT_TESTABLE/BLOCKED 并保留分母。

---

## A. 已完成且有证据的结论

| # | Claim | Grade | 证据 |
|---|---|---|---|
| A1 | 22/22 显式离子历史几何输入相互穿插（跨离子距离 0.13–0.57 × 共价半径和） | CONFIRMED | `b770/chemical_integrity_audit.csv` |
| A2 | 213 处源图断键**全为片段内**，跨离子质子转移 **0** 处 | CONFIRMED | `b770/integrity_summary.json` |
| A3 | 27 盐 = 22 输入几何错误 + 5 液相未知 + 0 气相化学变化 | CONFIRMED | `b770/integrity_summary.json` |
| A4 | v7.5.1「偶极臂 MAE 18.106」作废（破损输入） | CONFIRMED | `b770/GEOMETRY_ERRATA.md` |
| A5 | 历史偶极比修正后小 2.45×（中位，n=3 盐） | SUPPORTED | `b773/descriptor_shift.csv` |
| A6 | 历史偶极诊断，共同队列 21 盐、26 条。留盐 ΔMAE（A1−A0）−0.211，来源聚类区间 [−0.308, 0.322]；留来源 +0.917；留阳离子家族 +0.880，留阴离子家族 −0.230 | EXPLORATORY（隔离的历史描述符） | [分组验证及各自区间](SUBAGENT_PROGRESS_20261203.md) |
| A7 | 22 显式盐离子级描述符 33 列（体积/A_V/电荷密度/逐离子 HBD 等） | EXPLORATORY（描述性） | `b774/ionic_multiscale_descriptors_v77.csv` |
| A8 | Sμ = population σμ/均值。EMIM EtSO₄ 0.1842、BMIM BF₄ 0.0342、BMIM PF₆ 0.0335；EMIM EtSO₄ 的相对极差为 0.4095 | EXPLORATORY（三盐几何试点，频率待验） | [定义与样本](SUBAGENT_PROGRESS_20261203.md) |
| A9 | Bennett 64 盐 = 36 非咪唑鎓；55 独立新盐（33 非咪唑鎓） | CONFIRMED（计数） | `b771/b771_inventory_summary.json` |
| A10 | NTf₂ 固定阴离子系列 13 盐横跨 8 阳离子家族 | CONFIRMED（计数） | `b771/b771_inventory_summary.json` |
| A11 | Bennett 1–18 GHz 窗口**不覆盖完整弛豫**（34/64 两端平台都未到） | CONFIRMED | `b775/b775_summary.json` |
| A12 | Bennett 外推零频 ε 比独立静态 ε 系统偏低（8 盐 7 偏，均 −19.75，质子盐 −77.3） | SUPPORTED | `b775/b775_reconciliation_summary.json` |
| A13 | Nakamura 11 盐：τ₁ 恒定 ≈21 ps（19–23） | EXPLORATORY | `b775/b775_relaxation_summary.json` |
| A14 | 静态 ε 缺失比例随烷基链单调上升 0→0.274→0.471→0.54（C2→C8） | EXPLORATORY（n=11，单温度单队） | `b775/nakamura_relaxation.csv` |
| A15 | **跨团队（Liverpool Bennett vs Osaka Nakamura）独立重现 H4**：静态−ε′(1GHz) 缺口随链长 1.35→5.40→8.63→10.80，r=0.986；ε′(18GHz) vs ε∞ r=0.969 全偏正 | SUPPORTED | `b775/b775_crosscheck_summary.json` |
| A16 | 分数 Walden：slope −1.097（α=1.10），r²=0.964（同系咪唑鎓近理想耦合） | EXPLORATORY | `b776/b776_extension_summary.json` |
| A17 | τ₂ 与黏度 Pearson r=0.824（n=11） | EXPLORATORY | `b776_summary.json` |
| A18 | Walden 乘积跨 13 盐仅 1.82× | EXPLORATORY | `b776_summary.json` |
| A19 | 本地 ThermoML 29 离子化合物物性覆盖，含 BMIM NTf₂（冻结集外） | CONFIRMED（覆盖） | `b776/ionic_liquid_properties_local.csv` |
| A20 | 跨团队同盐 \|Δε\| 中位 0.8、最大 3.9，4/10 超 1.0 阈值 → 1.0 实用阈值小于来源离散 | SUPPORTED（上限） | `b779/source_concordance.csv` |
| A21 | L0 vs L0+离子描述符 21 盐：MAE 7.341→7.124（+0.217），CI 跨零 | EXPLORATORY（无显著） | `b779/b779_increment_summary.json` |
| A22 | 全 ThermoML 归档下载完成、sha256 精确匹配（189,433,115 B） | CONFIRMED | `b771/full_archive_download_status.json` |
| A23 | 全归档：11,923 XML、2,387 含离子文档、1,228 候选、1,215 新 DOI | CONFIRMED（计数） | `b771/full_thermoml_ionic_summary.json` |
| A24 | **离子静态介电在全归档极稀缺**：31 实例、27 条在已用 je101184s、新 3 篇各 1–2 条（含 1 篇 KCl/NaBr 水溶液） | CONFIRMED（负） | `b771/full_archive_findings.json` |
| A25 | 离子密度大扩展：743 分子（717 新）/ 31,122 记录；RI 280 分子（263 新）/3,630 | CONFIRMED（覆盖） | `b771/full_thermoml_properties_summary.json` |
| A26 | 700 个离子摩尔体积 V_m（单位 700/700 一致；BMIM BF₄=189.6 vs 文献~188） | CONFIRMED | `b776/ionic_molar_volume_expanded.csv` |
| A27 | 262 个离子光学极化率 α_LL（公式 0 误差；BMIM BF₄=19.0 Å³） | CONFIRMED | `b776/ionic_polarizability_expanded.csv` |
| A28 | 光学 α vs DFT 静态 α：BF₄/PF₆ 比 ~1.05，乙基硫酸盐 0.913（柔性偏离）→ 近似非恒等 | SUPPORTED | `b776/b776_expanded_validation.json` |

## B. 已查实为不可行 / 不足的（诚实负结果）

| # | 结论 | Grade | 证据 |
|---|---|---|---|
| B1 | Sonnleitner 论文恢复两张介电拟合参数表和一张物性表。14/14 个普通 EAN/PAN 静态温度点已属同实验记录 | CONFIRMED（同实验去重） | [原文与恢复清单](SUBAGENT_PROGRESS_20261203.md) |
| B2 | 图数字化**方法**可行（S221 斜率误差 3.2%），但多系列矢量路径混叠、仅单系列可分离 | SUPPORTED | `b771/figure_digitisation_poc.json` |
| B3 | Sonnleitner 数字化源为**同 Regensburg 组**，非独立，不入库 | CONFIRMED | `b771/figure_digitisation_poc.json` lineage_caveat |

## C. 未完成 / 阻塞（保留分母，不臆造）

| # | 待办 | 状态 | 原因 |
|---|---|---|---|
| C1 | B772 多构型 ORCA 修正（54 起点） | **BLOCKED** | wp6 项目（`hpc_wp6_tier1/DEC_LiMR`）持续占满 QOS 16-cpu；本机无 ORCA |
| C2 | B773 A2–A6（修正后单/多构型、极化率、相互作用） | **NOT_TESTABLE** | 依赖 C1 |
| C3 | B774 E_int / E_def / Δα_pair | **NOT_TESTABLE** | 需单体计算，依赖 C1 |
| C4 | B775 Δε/τ/f_peak（Bennett） | **NOT_TESTABLE** | 无 ε″，频窗不覆盖 |
| C5 | B776 Nernst–Einstein H_σ | **NOT_TESTABLE** | 面板只有 NMR 转动时间，无自扩散 D_i |
| C6 | B777 团簇计算 | **NOT_STARTED（P2）** | 依赖 C1；隐式环境禁用目标盐自身 ε |
| C7 | B778 液相 MD | **BLOCKED** | 无极化力场；导电液体须用电流相关分析，禁用中性总偶极公式 |
| C8 | B779 六层消融 | **NOT_TESTABLE** | L2/L3 修正描述符仅 3 盐 |

## D. 本轮不声称的

- 不声称任何"新独立静态 ε 数据入库"（B1/B3）。
- 不声称 B773 迁移改善（A6 是阴性对照，A2–A6 未做）。
- 不声称多层模型增益（A21 CI 跨零且 <1.0）。
- 不声称 MD 介电（C7 BLOCKED）。

---

**结论**：v7.7 的证据链在**化学保真修复（B770）、描述符层（B774）、频率响应（B775）、液相物性（B776）**上已闭环；**B771 全归档（sha256 已验证）确认离子静态介电稀缺、但解锁 700 个离子摩尔体积+262 光学极化率，实质扩展了 B776 液相物性**；**核心的修正后迁移实验（B772/B773）因集群资源被另一项目持续占用而阻塞**。这不是科学难点，是资源调度问题。

## B776 同盐输运温度响应（2026-12-03）

EXPLORATORY。EAN 在同一实验的 6/14 个温度有完整 Walden 三元组，288.15–338.15 K 的分数 Walden 指数为 0.885725。逐温度删除范围为 0.858472–0.902348。PAN 为 0/12。来源簇和团队均为 1，跨来源与跨家族稳健性尚不可识别。[证据和分母](../../b776_liquid_properties/SONNLEITNER_WALDEN.md)

## B770/B772 频率回收审计（2026-12-03）

归档调度文本明确给出 11 个等待起点。修复后的逐项表保留三盐 0/9、气相候选 0/3 的终态频率证据分母。后续数值筛查合格需同时满足调度成功及远端输入、坐标哈希匹配。[调度快照与验收条件](FREQUENCY_ACCOUNTING_AUDIT.md)

## B775 · EAN/PAN 已发表模型复现（2026-12-04）

14 个普通盐温度点及 1 个同位素对照均可按原文六分量模型重建。零频与原表最大差 0.067，PAN 在 298.15 K 的低频峰通过图 3.6 目读检查。单实验簇，新增静态标签 0。定量范围限于拟合曲线。[谱与验证](../../b775_dielectric_spectra/SONNLEITNER_RECONSTRUCTION.md)

## B773 · 历史描述符的来源与家族敏感性

EXPLORATORY。固定预测后删除 Huang 来源的 21/26 条评分，留盐、留来源和留阴离子家族三个方案的 ΔMAE 变号。单独删除咪唑鎓评分行后，留阳离子家族 ΔMAE 从 +0.880 变为 −0.107（剩 4 条）。留来源且要求全新盐时，逐来源删除可使改善幅度从 1.061 降至 0.912。[完整分母与逐组结果](../../b773_corrected_transfer/a0_a1_audited/DELETION_SENSITIVITY.md)

## B772 · 气相质子转移候选构型

EXPLORATORY。三个优化终点中，起点 1 与 3 的重原子 RMSD 为 0.0245 Å；起点 2 与两者相差 1.21–1.22 Å，复合电子能低 7.20–7.24 kJ/mol。保留所有候选，频率待验。[原生日志核对及逐对结果](../../b772_multiconformer_orca/preflight/PROTON_CANDIDATE_PAIRS.md)
