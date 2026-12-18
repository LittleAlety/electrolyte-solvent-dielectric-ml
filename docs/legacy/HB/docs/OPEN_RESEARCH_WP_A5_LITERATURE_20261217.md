# WP-A5：文献对标（2026-12-17）

证据等级：出版社/PubMed/OSTI 页面摘要与片段；**未逐篇核对正文与补充材料**。
标“未核实”的条目需在获得全文后更新。不得把本表当已核实的正式竞争基线。

## 1. 与本仓库命题**直接重叠**的两篇（必须承认）

| # | 研究 | DOI | 做了什么 | 与我们的重叠 |
|---|---|---|---|---|
| 7 | **Holoubek, Solan, Chen, Liu, Pascal**, *Incorporating Solvation Effects in Oxidative Stability Predictions of Battery Electrolytes*，J. Phys. Chem. Lett. **2025**, 16, 11398–11404 | [10.1021/acs.jpclett.5c02984](https://doi.org/10.1021/acs.jpclett.5c02984) | 明确指出“孤立分子 HOMO/LUMO 忽略了多体溶剂化与界面效应”，提出 **MD 采样局域溶剂化环境 + 显式垂直 IP 计算** 的流程 | **Q1/Q2（配位诱导氧化响应）的现象已被发表** |
| 8 | **Sagireddy, Rampal, Weitzner, Wan**，*Integrated machine learning–molecular dynamics framework for electrolyte property prediction*，EES Batteries **2026**, 2, 934–946 | [10.1039/D6EB00024J](https://doi.org/10.1039/D6EB00024J) | 结构感知 ML（POS-EGNN）预测 **HOMO/LUMO/gap**，用扩展溶剂化构型系综；量化 **配位使 HOMO/LUMO 位移 2–3 eV**，扩展溶剂化/部分去溶剂化再调节至 3 eV；12 个体系（碳酸酯、甘醇醚、醚、氟代 + FSI/TFSI/PF6） | **“配位位移的大小”这一量已有人给出**（但基于轨道能） |

**诚实结论**：我们**不能**声称“首次发现配位改变氧化响应”，也**不能**声称“首次做溶剂化系综的配位位移”。

## 2. 但这两篇与我们的**物理量不同**——这是我们的立足点

| 项 | Holoubek 2025 / Sagireddy 2026 | 本仓库 |
|---|---|---|
| 量 | **垂直 IP / HOMO–LUMO 能级** | **Gibbs 自由能差** `S_f`、`S_Li`、`D_coord = S_Li − S_f` |
| 是否热力学电位 | 轨道能 ≠ 电位（见 #9） | 是（自由能差，含 qRRHO 热化学） |
| 系综 | MD 采样（显式，含离子对） | **构象系综（显式 3–6 成员）+ D_ens 项** |
| 分解 | 未做“电子/热/系综”三项分离 | **D_coord = D_elec + D_thermal（闭合 0）+ D_ens** |
| 决策层 | 无 | 区间排序、认证/未认证、稳健翻转 |

**#9 Peljo & Girault**, *Electrochemical potential window of battery electrolytes: the HOMO–LUMO misconception*，Energy Environ. Sci. **2018**, 11, 2306–2309
（[10.1039/c8ee01286e](https://doi.org/10.1039/c8ee01286e)）明确指出：
> “HOMO 和 LUMO 是近似电子结构理论的概念……其能级并不指示参与氧化还原的物种；
> 氧化还原电位直接与 **Gibbs 自由能差** 相关。”

→ **我们用 G 而不是 HOMO/LUMO，正是 #9 所要求的正确物理量**；而 #7/#8 报告的
“配位位移 2–3 eV”是**轨道能位移**，与我们的 `D_coord`（0.06–1.79 eV，自由能）
**不是同一个量**，不能直接比大小。这一点必须写进任何对比。

## 3. 其它相关研究（补充）

| # | 研究 | 说明 |
|---|---|---|
| 10 | Ai & Lu，*Coordination chemistry in advanced redox-active electrolyte designs*，Nature Reviews Materials 2025（[CUHK 记录](https://research.cuhk.edu.hk/en/publications/coordination-chemistry-in-advanced-redox-active-electrode-desig/)） | 晶体场框架：配体性质、配体场效应、**熵**如何影响氧化还原电位；支持“熵/系综项重要” |
| 11 | Kumar, Vu, Ma, Amanchukwu，*Electrolytomics*，Chem. Mater. 2025, 37, 2720（[10.1021/acs.chemmater.4c03196](https://doi.org/10.1021/acs.chemmater.4c03196)） | 电解液大数据整合 |
| 12 | *Active learning accelerates electrolyte solvent screening for anode-free Li metal batteries*，Nat. Commun. 2025（[s41467-025-63303-7](https://www.nature.com/articles/s41467-025-63303-7)） | 序贯贝叶斯实验设计 + 模型平均；以真实电池容量保持率为目标 |
| 13 | *Deep active learning and knowledge transfer for rapid discovery of lithium metal battery electrolytes*，Nat. Commun. 2026（[s41467-026-70973-4](https://www.nature.com/articles/s41467-026-70973-4)） | 深度主动学习 + 知识迁移；提到异构不确定性建模 |
| 14 | 非氟弱配位溶剂设计，Angew 2025（[10.1002/ange.202506826](https://onlinelibrary.wiley.com/doi/full/10.1002/ange.202506826)） | DFT 部分电荷/轨道布居解释 DME 强配位下氧化稳定性差异 |

## 4. 修正后的差异化命题（可证伪）

| 编号 | 命题（修订版） | 与 #7/#8 的区别 | 需要什么独立证据 | 什么会推翻它 |
|---|---|---|---|---|
| **OR-P5** | 配位诱导氧化响应的正确物理量是 **Gibbs 自由能差**；用轨道能位移（2–3 eV）会**系统性高估**其热力学效应 | 我们同时有 G 与轨道能（同一批腿），可以直接量化两种口径的差异 | 主集 12 的 `D_coord`（G）vs HOMO/LUMO 位移（已有数据，零新算） | 若两者线性且比例≈1 → 差异不重要 |
| **OR-P6** | 配位位移可分解为 **电子 + 热化学 + 系综** 三项，且三项量级相当（不可只报电子项） | #7/#8 只报单一量 | 主集 12 的 D_elec / D_thermal / D_ens（已有） | 若某一项恒可忽略 |
| **OR-P2** | （已预注册，内部检验 FAIL）系综项由柔性控制 | — | 扩展 11 补系综 | 见 `OPEN_RESEARCH_ORP2_RESULT` |

## 5. 必须写进任何投稿/报告的限制

1. 不得声称“首次”研究配位诱导氧化响应（#7/#8 已做）。
2. 与 #7/#8 的数值不可直接比较（自由能 vs 轨道能）。
3. 我们**没有** MD 显式溶剂化（只有 SMD 连续介质 + 构象系综）；#7 有 MD，#8 有 MD 系综。
4. 我们的“系综”是**构象**系综，不是**溶剂化构型**系综。
5. 全部文献核验为摘要级；ACS/Wiley 全文 403。