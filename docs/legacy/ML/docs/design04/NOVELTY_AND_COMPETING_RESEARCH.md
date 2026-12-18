# NOVELTY AND COMPETING RESEARCH AUDIT (WP04J)

- 日期：2026-12-17；分支 `design04`。
- 方法：公开网络检索（2026-12-17；关键词见下），只把检索结果作为文献/方法线索；未把搜索摘要当作
  实验数据；未修改第一仓库；未下载受限全文。本文档只引用真实可定位来源的标题/DOI/URL，
  不编造作者、卷页或数据。
- 检索关键词：CRAFT-ε dielectric; Kirkwood–Fröhlich liquid mixtures; Lichtenecker/Looyenga/
  Clausius–Mossotti mixing rules; Redlich–Kister excess dielectric; conformal prediction
  materials/QSAR; multiproperty/generative electrolyte solvent design; active learning
  transport/viscosity; Grunberg–Nissan/Eyring mixing rules。
- 局限：非系统综述；只检索英文关键词与可访问页面；文献计量/作者核对有限；不宣称穷尽。

## 1. 竞争/先行研究

| 主题 | 先行工作（示例） | 与 DESIGN-04 的关系 |
|---|---|---|
| 经典介电混合规则 | Lichtenecker (1926)；Looyenga, *Mol. Phys.* 9, 501/513 (1965)（[摘要页](https://reo.nii.ac.jp/oja/do/vol_issues?vol_id=ISS0010199110&lang=en)）；Clausius–Mossotti 标准形式 | 作为 M1–M4 基线与强对照；非本工作原创 |
| 超额/非理想混合 | Redlich–Kister 多项式（Ind. Eng. Chem. 1948）；过量介电文献常以 RK 拟合（如 [ScienceDirect 示例](https://www.sciencedirect.com/science/article/abs/pii/S0167732218306937)） | M5 采用 RK 作为"强基线"；没有把 RK 改名为新物理理论 |
| Kirkwood–Fröhlich 混合物理论 | "Kirkwood correlation factors in liquid mixtures from an extended Onsager–Kirkwood–Fröhlich equation", *PCCP* 2011, [DOI 10.1039/C1CP20142E](https://pubs.rsc.org/en/Content/ArticleLanding/2011/CP/C1CP20142E) | M7 的物理出发点（偶极相关/交叉关联）；但本工作只用实验数据做唯象约束参数化，未完成第一性原理的 g 因子模型 |
| 片段/构象分辨纯组分 ε 理论 | Bouteloup & Mathieu, *PCCP* 2019, [DOI c9cp01704f](https://pubs.rsc.org/en/content/articlelanding/2019/cp/c9cp01704f)（fragment-based Kirkwood–Fröhlich）；CRAFT-ɛ: "A conformer-resolved atom- and fragment-based theory for the static relative permittivity of pure organic liquids" ([ScienceDirect](https://www.sciencedirect.com/science/article/pii/S0378381226002700?via%3Dihub)) | CRAFT-ε 是本仓库端点模型来源；其训练重叠（11/11 盲测端点、54/59 测试端点 A 类）已知；本工作用其残差做真实误差分布，不把 CRAFT 当独立验证 |
| 生成式溶剂设计 | "Unlocking the Chemical Space for Rechargeable Batteries with a Generative Solvent Design System" ([ACS](https://pubs.acs.org/ancac3/article-split/20/29/20714/5212134/Unlocking-the-Chemical-Space-for-Rechargeable)) | 目标不同：GSDS 用生成模型+ML 代理；本工作关注物理信息充分性、误差传播、风险/校准与可检验冻结候选；未使用生成模型 |
| 主动学习/实验设计 | "Active Learning for Transport Property Prediction in CO2–Hydrocarbon Systems: A Multifidelity Approach..." ([ACS I&ECR](https://pubs.acs.org/iecred/article/64/49/23723/3732943)) | 与本工作 WP04E 同类问题；本工作在该检验集上的结果为"复杂策略未超固定网格"（负结果） |
| 共形预测/校准 | "Beyond Heuristics: A Model-Agnostic Framework for Uncertainty Quantification in QSAR via Adaptive Conformal Prediction", *Chem. Res. Toxicol.* [DOI 10.1021/acs.chemrestox.6c00065](https://pubs.acs.org/crtoec/article-split/39/7/1357/5165781/)；"When Simulation Bias Breaks Conformal Coverage" ([NeurIPS 2026](https://neurips.cc/virtual/2026/loc/sydney/167809)) | 本工作 WP04E 的校准失败（dev→test 分布偏移、DOI 聚类下覆盖不足、cluster-max 过宽）与后者指出的"交换性/模拟偏差破坏共形覆盖"一致；本工作没有提出新共形算法 |
| 黏度混合规则 | Grunberg–Nissan (1949)；Isdale et al. (1985) 基团贡献；Eyring 型混合（见 [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0368165307000056)） | 作为 WP04D 基线（Arrhenius/G-N/Eyring）；ML/物理约束模型在同数据上比较；G-N 交互参数可辨识性是已知难题 |
| 第一仓库微观物理 | Repo A OPEN RESEARCH 2.1/2.2（handoff：360 身份并集、81 条描述符溯源、8 组适用域、Li 合法性 QC） | 本工作 WP04F 的输入；A0–A7 消融检验其独立价值；未修改 Repo A |

## 2. 真正新增的科学内容（按证据强度）

1. **体积分数/摩尔分数混用的误差传播审计与修正**（WP04A/B）：发现 DESIGN-03B/C 在
   Lichtenecker/Looyenga/CM 规则中把 $x$ 当 $\phi$、且漏 $d\phi/dx$（有限差分不匹配 100%，
   修正后 0%）；由此重算全部灵敏度、精度要求、误差矩阵。进一步给出：
   - **两种可靠性**（组成恢复 $\propto 1/|F_x|$ vs 物性目标 $\propto |F_p|$）的明确分离；
   - **边界/不可达**占 15.5%（Looyenga）这一系统性问题；
   - 真实端点下设计误差由**规则结构偏差**主导（S1 下 mean|Δx| 0.15），一阶端点传播本身
     对端点诱导偏移有效（Spearman 0.83–0.92，80% 覆盖 0.85–0.92），但二阶+经验残差项
     **未改善 CRPS**（D4-G1 PARTIAL）。这是具体可证伪的定量结论，不是新的一般理论。
2. **设计前风险的可预测性 ≠ 校准**（WP04B）：在独立 DOI 上，设计前对比度/灵敏度特征
   排序良好（AUC 0.86），但 dev→test 先验/体系分布偏移（失败率 14.4%→44.3%）使概率
   校准失败（Brier 0.203、ECE 0.199；D4-G3 在 design-time 模型上 FAIL），风险—覆盖
   在 50% 覆盖只有 0.700（D3-G3 仍 FAIL）。这为"仅凭 AUC 宣称解决风险"提供了一个反例，
   并给出失败原因（先验偏移、dev 体系过易）。
3. **非理想介电的公平强基线检验（近零 / 负结果）**（WP04C）：在 dev 选出的强基线 M5
   （Lichtenecker+log RK1）上，独立测试集整体 RMSE 4.385（protic 4.117）；M6 3.715
   （−15.3%，CI [−1.708,0.218]）、M7 4.152（−5.3%，CI 跨 0）**均未同时满足整体与 protic
   的 ≥10% 且 CI 不跨 0**（D4-G2 FAIL）；M8（每体系 1 个混合测量点）把 RMSE 降到 1.910
   （−56.4%）/protic 0.763（−81.5%），CI 不含 0 → 关键瓶颈是**信息不足**而非拟合不足。
   M6 的统一模型在 protic/aprotic 上不劣于分区模型（H409 PASS）。这不是新混合定律，
   而是对"纯描述符能否替代混合测量"的否定性证据。
4. **黏度数据质量分层与联合设计**（WP04D）：在本地归档上严格分层，得到 24 个
   (DOI,pair,T) Tier A/B 体系（7 对/3 DOI；Tier A 49 点、B 191 点）+ Tier C 13 体系/
   D 4 体系；未达到 ≥30 同一 DOI 体系的目标。留出体系上黏度 log-MAE：GBM/RF 0.068/0.074，
   Arrhenius 0.166；联合命中 0.643（n=207 任务，来自 Tier A/B）；H403（介电与黏度
   非理想性共享机制）**未获支持**（相关 CI 跨 0 / 样本仅 1 DOI）。分层协议与负结果
   可复现、可审计。
5. **校准/获取在分布偏移下的系统性失败**（WP04E）：0/1/2/3 预算、固定网格仍是最强基线
   （b1 0.911、b2 0.975、b3 1.000）；P6/P7/P10 等复杂策略在 1/3 点未超固定网格
   （H408 NOT SUPPORTED）；dev 校准的 conformal 组/分层区间在独立测试上覆盖不足或过宽
   （H407 NOT SUPPORTED）；命中概率 Brier/ECE 部分通过但 logistic 校准斜率 0.285 失败
   （D4-G3 PARTIAL；budget-0 失败；D3-G3 保持 FAIL）。这给"必须用复杂选择/区间方法"
   提供了反例。
6. **第一仓库描述符的 A0–A7 可复现消融**（WP04F）：统一 360 身份、严格补值/缺失标记、
   相同分子/划分/模型，比较结构、静态 DFT、偶极/极化率、环境响应、合法 Li 配位、
   构象/柔性、组合与分子对交互特征在纯组分 ε/黏度、混合非理想性、设计风险上的独立
   价值；结果见 `CROSS_REPO_ABLATION_REPORT.md`（含是否达到 D4-G5 的判定与物理原因）。
7. **可调用多物性逆向设计程序 + 证据分级冻结候选**（WP04G/I）：无任意加权总分的
   ε/η 联合可行域 + 蒙特卡洛联合命中概率 + 风险容忍度 + 适用域/缺失信息/下一实验；
   冻结 5 个候选（2 类化学体系），回顾性 hit_both 0.60（3 个 aprotic 全部通过，2 个强
   protic 失败，与 M6/M7 负结果、WP04C 的 M8 结论一致）。**前瞻实验未做，D4-G8
   NOT_ACHIEVED**；这些候选的化学体系均已在公开文献中报道，不是新化学体系。

## 3. 明确不属于本工作的原创内容

- 经典混合规则、Redlich–Kister、Kirkwood–Fröhlich、Clausius–Mossotti、Grunberg–Nissan、
  Eyring、Arrhenius 等均为既有公式；本工作只用作基线/物理出发点。
- 共形预测、置信校准、聚类 bootstrap、AUC/Brier/ECE/CRPS、主动学习/贝叶斯优化、
  生成式溶剂设计、图神经网络/概率 ML 均为已有方法；本工作未提出新的通用统计/ML 方法。
- 第一仓库的量子化学描述符、GFN2/ORCA 计算、Li 配位 QC 由 Repo A 完成；本工作只做
  跨仓库对接与消融评估，不宣称拥有这些微观物理计算。
- 未使用任何新的实验数据；CRAFT/M0 端点模型为已有工作；其训练重叠问题已保留并用于
  解释"端点误差代理"的局限。

## 4. 可证伪条件与后续独立验证

| 主张 | 可证伪条件 |
|---|---|
| 修正后的 $\phi$ 基一阶传播适用于主体（δ≤1） | 在独立 DOI/新体系中，80% 区间覆盖持续 <0.60 或 >0.95，或 Spearman(sd, \|Δx\|) <0.5 |
| 二阶/经验残差项没有净预测增益（本数据） | 在更大/更平衡的数据上，CRPS 改善 ≥10% 且覆盖保持 [0.70,0.90] |
| 纯描述符模型不能替代混合测量（protic 强关联） | M6/M7 在预注册独立测试上整体与 protic RMSE 均 ≥10% 优于最强基线且 CI 不跨 0 |
| 1 个混合测量点可大幅改善（M8） | 冻结后的前瞻实验/新体系上 M8 相对 M5 的 RMSE 降幅 <10% |
| 固定网格获取不劣于复杂策略（该数据） | 在预算 1–3、预注册策略与独立体系上，复杂策略命中率显著优于固定网格（CI 不跨 0） |
| dev 校准风险/区间在独立 DOI 上可用 | 分层/先验校正后，Brier≤0.20、ECE≤0.10、校准斜率∈[0.7,1.3] 同时成立，且非过宽区间 |
| 部署候选建议 | 按 `PROSPECTIVE_EXPERIMENT_PROTOCOL.md` 的前瞻测量 hit_both ≥3/5 且落在冻结区间内 |

## 5. 结论

- DESIGN-04 的原创性主要在**问题诊断、误差传播与评价协议的系统修正、公平强基线下的
  负结果、以及可检验的程序/候选/证据分级**，而不是新的混合定律或新 ML 架构。
- 历史失败（D3-G3/G5/G8、G2、G5/G6 NOT_ACHIEVED）全部保留；本阶段新增的 D4-G2/
  D4-G3（design-time 模型）/D4-G8 等也如实报告为 FAIL/NOT_ACHIEVED/PARTIAL。
- 真正的前瞻验证与 protic 物理模型/可极化 MD 仍是未完成的核心科学任务（见
  `MD_MECHANISM_VALIDATION.md`、`PROSPECTIVE_EXPERIMENT_PROTOCOL.md`）。

## 6. 检索到的一手/出版商来源（访问日期 2026-12-17）

1. CRAFT-ɛ: conformer-resolved atom- and fragment-based theory for static relative permittivity — https://www.sciencedirect.com/science/article/pii/S0378381226002700
2. Bouteloup & Mathieu, fragment-based Kirkwood–Fröhlich model (PCCP 2019) — https://pubs.rsc.org/en/content/articlelanding/2019/cp/c9cp01704f
3. Kirkwood correlation factors in liquid mixtures from an extended Onsager–Kirkwood–Fröhlich equation (PCCP 2011) — https://pubs.rsc.org/en/Content/ArticleLanding/2011/CP/C1CP20142E
4. Looyenga, Dielectric constants of homogeneous mixture (Mol. Phys. 1965) — https://reo.nii.ac.jp/oja/do/vol_issues?vol_id=ISS0010199110&lang=en
5. Redlich–Kister excess-property polynomial (example application) — https://www.sciencedirect.com/science/article/abs/pii/S0167732218306937
6. Unlocking the Chemical Space for Rechargeable Batteries with a Generative Solvent Design System — https://pubs.acs.org/ancac3/article-split/20/29/20714/5212134/Unlocking-the-Chemical-Space-for-Rechargeable
7. Active Learning for Transport Property Prediction in CO2–Hydrocarbon Systems — https://pubs.acs.org/iecred/article/64/49/23723/3732943
8. Beyond Heuristics: adaptive conformal prediction for QSAR — https://pubs.acs.org/crtoec/article-split/39/7/1357/5165781/
9. When Simulation Bias Breaks Conformal Coverage (NeurIPS 2026) — https://neurips.cc/virtual/2026/loc/sydney/167809
10. Estimations of the viscosities of binary mixtures with different EoS and mixing rules (Grunberg–Nissan/Eyring context) — https://www.sciencedirect.com/science/article/abs/pii/S0368165307000056
11. A novel approach to the characterization of polar liquids. Part 2: binary mixtures (Kirchhoff/Kirkwood–Fröhlich g factor) — https://www.sciencedirect.com/science/article/abs/pii/S0378517302002338
12. Ceramic–polymer composite Lichtenecker logarithmic mixing law (secondary source) — https://shodhganga.inflibnet.ac.in/bitstream/10603/303253/7/07_chapter%201.pdf
13. Solute–solvent interactions of acid–1,4-dioxane mixtures (excess permittivity and Kirkwood correlation factors, Redlich–Kister) — https://scholar.google.com.eg/citations?view_op=view_citation&hl=en&user=8JFP4hgAAAAJ&citation_for_view=8JFP4hgAAAAJ:qjMakFHDy7sC
14. DESIGN-04 内部输入：Repo A CROSS_REPO_HANDOFF_2_1/2_2（local only，见 `data/design04/repoA_handoff/`）
