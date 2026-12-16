# NOVELTY MAP — 电解液溶剂介电预测与设计竞争研究基线（2026-12-16）

> 证据等级：本表信息来自出版社页面摘要、arXiv 摘要与检索片段；ACS 全文抓取返回 403，
> 未逐篇核对正文与补充材料。凡标 "未核实" 的条目需在获得全文/补充材料后更新。
> 完整核验后才可引用为正式竞争基线。

## 1. 竞争研究表

| # | 研究 | DOI/出处 | 数据规模 | 研究对象 | 预测目标 | 模型 | 独立验证 | 实际候选/实验 |
|---|---|---|---|---|---|---|---|---|
| 1 | Yang et al., Data–Knowledge-Dual-Driven Electrolyte Design for Fast-Charging LIBs (2025) | [10.1002/anie.202505212](https://doi.org/10.1002/anie.202505212) | 高通量计算 + ML + 实验（摘要/补充材料片段） | 高温快充电解液 | 电解液配方/溶剂筛选 | 高通量计算 + ML + 知识规则 | 电池实验（ETMA/EDMB 电解质 60°C 0.2C 35 循环容量衰减 5.0%/6.5%；见补充材料片段） | 筛出 ethyl trimethylacetate (ETMA)、EDMB 等；有电池验证；补充材料还提及 64 个分子与 Mn²⁺ 结合能筛选 |
| 2 | Gao et al., Knowledge–Data Dual-Driven Framework for Molecular Properties of Battery Electrolytes (2025) | [10.1002/anie.202416506](https://doi.org/10.1002/anie.202416506) | 未核实 | 电解液分子 | 熔点、沸点、闪点（MP/BP/FP） | KPI 知识–数据双驱动 | 未核实 | 无（分子性质预测） |
| 3 | Luo et al., PINN + symbolic regression for dielectric constants in organic liquids and water mixtures (2025) | [10.1016/j.molliq.2024.126544](https://doi.org/10.1016/j.molliq.2024.126544) | 未核实 | 有机液体与水混合物 | 介电常数 | PINN + 符号回归（GPTS "Dielectric Constant Predictor"） | 未核实 | 无 |
| 4 | CRAFT-ε: conformer-resolved atom- and fragment-based theory for static relative permittivity of pure organic liquids | [ScienceDirect S0378381226002700](https://www.sciencedirect.com/science/article/pii/S0378381226002700)；arXiv [2610.28850](https://arxiv.org/abs/2610.28850) | **1,393 种液体（ε 1.5–183）**；41 个拟合参数 | 纯有机液体 | 静态相对介电常数 ε（298.15 K） | GFN2-xTB/ALPB 构象系综 + 原子/片段有效偶极理论（仅结构输入）| **5-fold CV AAD 2.40，R² 0.93**（arXiv 摘要）；in-sample AAD 2.158 / RMSE 3.814；对比 Bouteloup–Mathieu CV RMSE 3.65（片段）| 无；发布 Python 包 craft-epsilon（MIT） |
| 5 | Accelerated Screening of Electrolyte Solvents for High Safety Batteries Using ML (2026) | [10.1021/acs.jpcb.5c07717](https://doi.org/10.1021/acs.jpcb.5c07717) | DIPPR 801 | 电解液溶剂 | 闪点、熔点、介电常数、黏度 | 图神经网络（结构→性质） | 未核实 | 两路筛选（Mcule、GDB-13）；介电常数阈值 ≥7；候选可商购 |
| 6 | Yang et al., A Unified Predictive and Generative Solution for Liquid Electrolyte Formulation (2026) | [10.1038/s42256-025-01173-w](https://doi.org/10.1038/s42256-025-01173-w) / arXiv:2504.18728 | 计算+实验文献数据 + 大量 MD 模拟 | 液体电解液配方（含盐/浓度） | 离子电导率、溶剂化结构等 | 前向预测（置换不变、T/盐浓度依赖）+ 反向生成（首个分子混合物生成框架） | 实验验证 | 3 个电解质；实验确认高电导与阴离子富集溶剂化 |

补充：CRAFT-ε（arXiv:2610.28850）报告 1,393 种液体 ε 1.5–183 上 5-fold CV AAD 2.40、
R² 0.93；in-sample AAD 2.158 / RMSE 3.814；41 个参数；构象平均对含多个极性基团的
液体是必要的；其取向关联“未显式计算而吸收进有效偶极”——这与本项目 g_eff 反演口径
直接相关。**本轮已在本仓库实际安装并运行 craft-epsilon 1.0.0 + xtb 6.7.1**（n=79：
77 成功，MAE 4.82；2 个因 <2 碳被模型域拒绝），作为 M3 基线（见
`outputs/innovation/innov2/INNOV2_M3_CRAFT_EPSILON_20261216.md`）。

## 2. 已有研究尚未充分解决的问题（我们的机会）

1. **介电常数的物理分解与可辨识性**：多数 ML/描述符模型直接以 ε 为目标（黑箱）；
   CRAFT-ε 做了构象/片段偶极分解，但把取向关联吸收进有效偶极，不显式给出 g_eff；
   不同局域场（Onsager/Clausius-Mossotti/Kirkwood-Fröhlich）下 g_eff 的可迁移性、
   以及其与化学结构（氢键、位阻、构象）的关系仍缺乏系统研究。
2. **非理想混合的体系级泛化**：现有混合规律（线性/Lichtenecker/CM/幂平均等）在
   单一体系内拟合好，但**留一体系**的严格评估少；我们在 36 个开发体系上发现
   Looyenga 显著优于 Lichtenecker（16.5%），但冻结外部 5 体系与新发现的强氢键体系
   都没有复现；修正后全归档的 20 个新体系（23 组）上又是 Lichtenecker 最好但含水体系
   摩尔线性最好——说明"哪种混合规律更好"强烈依赖评价单位、是否含水与化学家族。
3. **数据来源独立性与测量口径**：多数数据集把不同来源、温度、频率、导电体系放到
   一起，缺乏严格的分子/家族/DOI/体系级独立划分。我们的全归档扫描发现纯液体静态 ε
   在 ThermoML 中已基本被本地集覆盖（仅新增 1 分子），说明**新增数据必须靠文献/图表**，
   且需要记录 DOI/表/图/物理量/获取状态。
4. **不确定性校准与分级预测**：少见在固定覆盖率下报告风险—覆盖率曲线、以及在固定
   计算预算下比较"升级物理层级"是否真正降低独立测试误差的系统研究。
5. **设计输出**：少数工作（#1、#6）给出了实验验证的配方/溶剂候选；多数只给预测或虚拟
   筛选名单，缺少"纯溶剂物性 ≠ 含盐电解液性能"的显式边界说明。

## 3. 本项目差异化定位（不与已有工作重复）

- **不做**"再加描述符 → 训练 → 比 MAE"。
- 做 **物理信息充分性分级**（L0–L4）与**风险—覆盖率**评价；
- 做 **Kirkwood–Fröhlich g_eff 的严格反演 + 可迁移性诊断**（区分真实关联因子与
  局域场模型下的有效参数）；
- 做 **二元非理想混合的体系级独立验证与适用域**（LOBO/LODO/LOMO + 冻结外部）；
- 把第一仓库的排序可靠性（真/伪翻转判定、区间排序）接为 L4 的"现有信息不足"判据；
- 所有数据保留来源/温度/频率/组成/方法/依赖关系，明确区分纯溶剂、无盐混合物、
  离子液体、含盐电解液。

## 4. 待补的核验动作

- [ ] 获取 #1/#2/#5 的补充材料，核对数据规模与独立验证方式（ACS 全文 403）。
- [ ] 获取 CRAFT-ε 全文/代码，复现其基准并与我们的 M3 对齐。
- [ ] 对 #6 的 3 个电解质候选做结构/配方查重（避免把已公开体系当新发现）。
- [ ] 核对 #3 的数据集是否含混合体系（与 INNOVATION-3 有重叠定义）。
