# OPEN RESEARCH 2.0 最终报告（2026-12-17）

- 第一仓库：`LittleAlety/electrolyte-ranking-stability`
  - 分支：`codex/wpb5-d6-d8-20261212`；启动锚点 `bfcd3ef`
- 第二仓库：`LittleAlety/electrolyte-solvent-dielectric-ml`
  - 只读锚点：`617be6c`；未修改 Repo B；未把其未提交 `docs/design03/` 当作证据
- 研究定位：**Q1 孤立分子电子结构 / Q2 化学环境响应**；Q3/Q4 留给 Repo B；
  最终材料筛选为共同目标，但本阶段只准备接口
- 计算：**零新 DFT/构象计算**；全部为已有冻结数据的预注册分析、独立复算与综合
- 历史结论：**全部保留**（STRICT-48、WPB5–WPB7、Gate 1 NOT_PASSED、H701–H703 FAIL、
  OR-P6 FAIL、T6 不启动）

## 1. 执行总览

| WP | 问题 | 主要结果 | 证据等级/判定 |
|---|---|---|---|
| WP1 | 跨仓库接口 | 32,612 唯一 InChIKey；A23 在 W21 19/23、CORE239 7/23、A12 在 CORE 3/12；A23 不代表大空间 | 审计（C） |
| WP2A | Q1 | GFN2 vs ORCA 排序 5/5 可迁移、绝对量级 4/5 不可互换；IP 实验 MAE ORCA 0.202 vs GFN2 4.722 eV；EA 同号仅 9/27；态合法性 κ=0 | H2A-1/2/4 PASS；H2A-3 FAIL |
| WP2B | Q1 | 近简并对主导翻转（5/5 量）；偶极构象排序改变、极化率稳健；分子级 bootstrap | H2B-1/3 PASS |
| WP2C | Q1 | GFN2 合法还原态随 ε 增加（52→161）；但 ORCA gas legal 0/28；EA 与束缚态一致率 0.877（gas 0.588）；弥散/稳定性缺失 | H2C-1 PASS；H2C-2/3 FAIL；**还原轴不可判定** |
| WP3A | Q2 | Born/Onsager 优于线性 ε（6/6）；free 排序稳定、Li 排序不稳；Li 响应远大于 free；轨道与垂直 IP 响应不可互换 | H3A-1/4/5 PASS；H3A-2/3 FAIL |
| WP3B | Q2 | 同层 GFN2 orbital≈dSCF IP（独立 227 有效 198，ρ=0.932）；Repo A 闭合、22/23 D_coord>0；OR-P5 仍未被独立确认 | H3B-1/2/3 PASS；H3B-4 NOT_TESTED |
| WP3C | Q2 | E→S 翻转 6/66、S→Ens 8/66；Li 态主导 9/12；TMP/SL 由 primary-vs-min offset 与状态符号驱动；OR-P6 FAIL 保留 | H3C-1/2/3 PASS |
| WP3D | Q2 | 显式 DME 第一壳层使 S_Li 变化 0.18–0.71 eV（中位 0.214）；DME|DOL 稳健翻转；C1→C2 第二壳层改变 GFN2 IP/EA；DME 不挤掉 M | H3D-1..5 PASS；C2 PROVISIONAL |
| WP4 | 迁移 | 外部 Batt-P30K n=29,417：轨道→IP ρ=0.984；RX-392 n=380：IP→氧化自由能 0.943、EA→还原自由能 −0.876；OR-P5 仍 NOT_TESTED；功效约需 n≈51.5 | H4-1/2/3 PASS；H4-4 NOT_TESTED |
| WP5 | 统一描述 | 19 条 law register，A/B/C/D 分级；8 条标准 3 PARTIAL/5 PASS；**不宣称统一理论**；预测 P1–P5 | 分层框架（LRF） |
| WP6 | 跨仓库接口 | 22 描述符目录；246 分子表（46 列，不含 ε）；23 分子 Repo A 表；目标泄漏政策/证据等级/manifest | 交付 |
| WP7 | 接口准备 | 13 个 INNOV6 候选并集；分层 Pareto；仅 3 个有 Repo A S_f；GFN2 IP 轴改变高 ε 前沿；无加权分数 | H7-1..4 PASS |

## 2. 最终验收问题

### Q1：对孤立分子电子结构增加了哪些可靠认识？

1. **层级之间“排序比绝对量级更可迁移”**（H2A-1 PASS，B）：CORE239 同几何下 GFN2 vs
   ORCA r2SCAN-3c 的 5 个量排序全部 ρ≥0.896；但绝对量级 4/5 的 MdAPE≥0.10
   （HOMO 0.738、LUMO 3.756、gap 0.164、偶极 0.183；极化率 0.074）。
2. **绝对量级不可跨层互换**：GFN2 垂直 IP 对实验 IP 的 MAE 为 4.722 eV，ORCA 为 0.202 eV；
   EA 符号仅 9/27 同号。
3. **排序稳定性有明确边界**（H2B-1 PASS，B）：翻转集中在近简并对；B1 vs B4 翻转率：
   HOMO 0.314→0、LUMO 0.434→0.008、gap 0.358→0、偶极 0.387→0.034、极化率 0.323→0。
4. **构象处理因量而异**（H2B-3）：偶极单构象 vs Boltzmann ρ=0.957、Top-10 改变；
   极化率 ρ=1.000、Top-10 不变。
5. **还原轴目前不可判定**（WP2C）：GFN2 的 EA>0 与阴离子束缚态一致率 0.877
   （gas 仅 0.588）；ORCA gas legal 0/28；弥散基组与波函数稳定性证据缺失。
6. **外部独立验证**（WP4，A）：Batt-P30K 的 −HOMO→IP 排序 ρ=0.984（n=29,417）；
   RX-392 的 IP→氧化自由能 0.943、EA→还原自由能 −0.876（n=380）。
   这些是排序链，不是 Li 配位自由能。

### Q2：对化学环境如何改变电子结构增加了哪些可靠认识？

1. **隐式介电响应是饱和型的**：Born/Onsager 在 6/6 组合优于线性 ε（H3A-1 PASS，B）；
   但 Born 与 Onsager 在 free 态几乎不可区分（H3A-2 FAIL），**没有唯一最优形式**。
2. **free 与 Li 的排序稳定性不同**：free 态 gas→water 排名几乎不变（ρ=0.984/0.993/0.998，
   Top-10 全同）；Li 态排名明显改变（ρ≈0.83–0.85，Top-10 Jaccard 0.67–0.82）。
3. **Li 配位是强环境维度**：Li 态 HOMO 环境响应中位 3.225 eV vs free 0.062 eV
   （H3A-4 PASS）；D_coord 在 Repo A 22/23 为正（PS 例外），恒等式闭合（H3B-3）。
4. **轨道响应 ≠ 氧化还原响应**：轨道环境响应与垂直 IP 响应 median 比值 32.2、
   Spearman −0.291（H3A-5 PASS）；同层 GFN2 下轨道位移与垂直 dSCF IP 位移却高度一致
   （ρ=0.932，H3B-1/2）——差异来自“环境/自由能/协议”，不能简单归因于“轨道 vs IP 定义”。
5. **构象系综是状态特异的**（WP3C）：E→S 仅 6/66 翻转、S→Ens 8/66；Li 配位态主导
   9/12 的 D_ens；TMP/LiM+ 的 primary 比最低构象高 7.656 kcal，是 TMP/SL 翻转的主因；
   OR-P6 的“三项量级相当”仍为 FAIL（D_ens 中位占比仅 3.2%）。
6. **显式第一/第二壳层不是小修正**（WP3D）：DME 第一壳层使 S_Li 变化 0.18–0.71 eV
   （中位 0.214）；DME|DOL 稳健翻转 0.178 eV；DOL|SL 0.042 eV 仍低于 0.05 eV 地板；
   C1→C2 第二壳层使 GFN2 gas 中位 |ΔIP|=1.369、|ΔEA|=0.893 eV。
   但 C2 为 **PROVISIONAL**（无 method audit；组成多一个 DME；不是溶剂化自由能）。

### Q3：原有规律在更大分子空间中是否成立？

- **A23 不代表更大空间**（WP1）：A23 覆盖 W21 19/23、CORE239 7/23；A12 在 CORE239 仅 3/12；
  A23 缺失醇、芳香烃、卤代物、离子液体/盐等大族。因此任何 A23 规律都必须重新验证，
  不能直接外推。
- **已经成立的外部排序链**：轨道→IP（Batt-P30K 29,417，ρ=0.984）、IP→氧化自由能
  （RX-392 380，ρ=0.943）、EA→还原自由能（RX-392 380，ρ=−0.876）。这支持“排序链”
  在更大外部空间成立，但**不是 Li 配位**。
- **尚未成立/未验证**：OR-P5 的 Li 配位自由能 vs 轨道关系（n=23，r=0.382）仍为
  EXPLORATORY；12–24 个新分子对 r≈0.38 功效不足（约需 n≈51.5），因此没有冻结小样本。
  我们保留了 198 个独立候选池（`wp4_li_candidate_pool.csv`）供未来 ≥52 分子预注册。
- **还原轴**：在 W21-246 与 ORCA-28 上不可判定；无论泛化到更大空间都缺乏可靠定义域。

### Q4：哪些规律具有物理解释和独立预测能力？

| 规律 | 物理解释 | 独立验证 | 能否作预测 |
|---|---|---|---|
| 外部轨道→IP→自由能排序链 | Koopmans/IP 与氧化还原自由能排序一致 | **A**（Batt/RX，独立） | 可作**排序**预测（不是绝对值/Li） |
| 方法层级排序>绝对量级 | 同几何下电子结构排序近似保持；绝对偏移大 | B（CORE239，同平台） | 可作排序代理；不可作绝对值 |
| 能隙控制翻转 | 小能隙对的翻转阈值低 | B（CORE239） | 可作不确定性/边界预测 |
| Born/Onsager 优于线性 ε | 介电饱和响应 | B（GFN2/ALPB） | 可作响应形状描述；形式不唯一 |
| Li 配位响应>free | 带电 Li 态更敏感 | B（GFN2/ALPB） | 可作敏感性排序；非自由能 |
| 同层轨道≈dSCF IP | 同层电子结构一致 | B（独立 227，同平台） | 可作同层代理 |
| Li 态主导 D_ens | 配位态构象/primary 偏移 | B（main 12） | 可解释/核对；非预测理论 |
| OR-P6 恒等式/质量分解 | 精确会计 | — | **不**作预测（恒等式） |
| OR-P5 自由能 vs 轨道 | — | C（EXPLORATORY） | **不可**作预测 |
| 还原轴/EA/legal | — | D（不可判定） | **不可**作可靠标签 |

### Q5：哪些微观物理信息可以可靠地交给第二仓库？

**交付文件**：`outputs/physics_completion/open_research_2_0/wp6_20261217/`
（`descriptor_catalog.csv`、`microphysics_handoff_246.csv`、`microphysics_handoff_A23.csv`、
`handoff_manifest.json`、`CROSS_REPO_HANDOFF_2_0.md`）。

- **可交（带域/等级）**：
  - 轨道/方法描述符：GFN2 HOMO/LUMO/gap/dipole/polarizability；ORCA r2SCAN-3c
    偶极/极化率/HOMO/LUMO/gap（重解析）；B3LYP 历史层；均带层级/几何来源。
  - Li 配位描述符：`D_orb`、`D_IP`（GFN2/ALPB；排序代理；不是 Gibbs）。
  - 环境响应描述符：free/Li 的 HOMO 环境幅度；free/Li 排序边界。
  - Repo A 响应（仅 19 个与 W21 重合；23 分子表单列）：`S_f`、`S_Li`、`D_coord`、
    `D_elec`、`D_thermal`、`D_ens`；**只作高成本锚点，不是训练集通用特征**。
- **不可作为可靠标签/特征**：
  - GFN2 `EA`、`state_legality`；OR-P5；`S_LiR`（仅 3 分子 PROVISIONAL）；
  - 实验 ε（目标；**已从 handoff 表移除**；`B_TARGET_EPS` 明确列为目标，不可当输入）；
  - 不得将不同层混为一列（S_f、GFN2 IP、实验 onset、真实窗口严格分开）。
- **目标泄漏**：已从 `microphysics_handoff_246` 排除 ε；`descriptor_catalog.csv` 标记
  每个描述符的泄漏风险；A23 S_f/S_Li 若用于预测自身/近恒等量属高风险。
- **使用原则**：排序代理可用，绝对自由能/窗口/宏观性质不可用；A23 不外推；
  每条描述符都必须带证据等级/适用域/失效条件。

### Q6：哪些问题仍未解决，为什么？

1. **OR-P5 独立确认未完成**：没有独立 Li 态 Gibbs 数据；现有 23 分子 r=0.382 为探索性；
   WP4 功效分析表明 12–24 新分子不足（约需 52+）。需要新计算（预注册 + 预算）。
2. **还原轴不可判定**：缺弥散基组敏感性、波函数稳定性、绝热/显式溶剂 EA；
   ORCA gas legal 0/28；GFN2 EA 与束缚态不自洽（gas 0.588）。不能靠扩大样本掩盖定义域问题。
3. **显式微溶剂化仍是 PROVISIONAL**：只有 DME/DOL/SL 3 个分子有 `S_LiR`；DEC 缺 LiMR+；
   DME+ 系综仅 1 个成员；无 method audit；组成多一个 DME，非纯溶剂化自由能。
4. **无单一统一定量理论**：LRF 8 条标准中 3 条 PARTIAL；Layer 2/4 为经验/临时性；
   静电/极化/几何/配位/构象的耦合不可线性假设；需要更多同协议、同分子、多状态数据。
5. **化学空间代表性不足**：A23 不代表 W21/CORE；CORE239 只有 7 个 A23；W21-246 含 21 个
   离子液体/盐；尚未有覆盖大空间的同协议高保真标签。
6. **下游联合筛选有限**：INNOV6 13 个候选中仅 3 个有 Repo A `S_f`，A×B S_f-Pareto
   不具判别力；GFN2 IP 只能作带警告的排序代理；液相宏观性质/混合物尚未进入第一仓库。
7. **历史负结果依旧**：Gate 1 NOT_PASSED、H701–H703 FAIL、OR-P6 FAIL、T6 不启动；
   本阶段没有也不应改写它们。

## 3. 证据等级与诚实边界

- A：预注册 + 外部独立验证（仅外部排序链 H4-1/2/3）。
- B：预注册、同平台/发现数据（大多数 WP2/WP3 规则）。
- C：描述性/探索性/小样本/PROVISIONAL（OR-P5、S_LiR、Repo A 23 响应）。
- D：未检验/缺失/不可判定（还原轴、EA/legal）。
- **恒等式 ≠ 预测**：`D_coord` 分解、`D_ens = δ_M−δ_Mp−δ_Li1+δ_Li2`、翻转条件
  都只作核算，不构成预测理论。
- **跨层不可互换**：S_f/S_Li（Gibbs）、GFN2 垂直 dSCF IP、ORCA 垂直 dSCF、
  实验 onset、真实窗口、纯组分物性、混合物宏观性质严格分开。
- **A23 不外推**：WP1 已量化否定其代表性。

## 4. 验证与可复现性

- 全部脚本位于 `scripts/production/analysis/build_open_research_2_0_*.py`；
  已登记到 `docs/65_repo_layout.md`、`scripts/production/registry.json`，并重建
  `scripts/production/SCRIPT_INDEX.md`。
- 每个 WP 有预注册/协议文档、报告、结构化输出与测试：
  - `tests/test_open_research_2_0_wp1.py` … `test_open_research_2_0_wp7.py`；
  - 布局/索引测试通过；全部 2.0 测试通过。
- 本阶段所有关键数字均由脚本从冻结文件/原始输出复算；WP2A 发现并修正了两处口径问题
  （ORCA 表 gap 实为 GFN2 gap；xTB 表 gap 取优化前第一块）。
- Repo B 未修改；只读锚点 `617be6c`；未提交/脏工作区内容未用作证据。
- 提交记录：WP1 `e4487ae`、WP2A `5cd584d`、WP2B `87fe910`、WP2C `de08abc`、
  WP3A `0340455`、WP3C `a6014c1`、WP3B `0139620`、WP3D `74824c1`、WP4 `0088450`、
  WP5 `d1ba5d9`、WP6 `cb13e23`、WP7 `1698168`（均在
  `codex/wpb5-d6-d8-20261212`）。

## 5. 最终结论（一句话）

本阶段把“孤立分子电子结构 → 化学环境响应 → 态/自由能变化”拆成了一个**有明确证据等级、
适用域和失效条件的分层框架**：排序链在外部独立数据上成立，方法层级/能隙/隐式介电/
Li 配位/系综/显式壳层均有可证伪的局部规律；但 **OR-P5 的独立 Li 态自由能确认与还原轴
合法性仍未解决，且不存在可声称的单一统一定量理论**。所有历史负结果保持不变。
