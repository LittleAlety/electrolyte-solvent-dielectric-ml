# OPEN RESEARCH 2.1 / WP3 报告：净电荷、极化与 Li 配位响应的物理起源

- 日期：2026-12-17
- 问题归属：**Q2 化学环境响应 / Q1 电子态**
- 数据：Repo B `w23_orbital_medium_layer`、`w23_redox_dscf_layer`、`w21_chemical_space_metadata`、`b100 xtb_descriptors`、Repo A 23 分子 `unified_physical_response` 与 OR-P5；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp3_origin.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp3_20261217/`

## 0. 核心结论（先写死）

1. **历史 Li-vs-free 的大幅度差异，主要反映“带电态 vs 中性态”，不能直接归因于 Li⁺ 特异性配位。**
   - 中性 HOMO 的 gas→water 响应平均 **−0.058 eV**；
   - 无 Li 的 M⁺（+1 自由基阳离子）平均 **+4.578 eV**；
   - LiM⁺（+1 闭壳层）平均 **+3.388 eV**。
   - M⁺ 与 LiM⁺ 的响应相关：Pearson **0.756**、Spearman **0.699**；median Li/M⁺ = **0.747**。
   - 这说明“带电态/电子态”本身就是主响应轴；Li 配位有额外修正，但不是全部。
   - **限制**：M⁺ 与 LiM⁺ 虽然净电荷相同，但电子数/自旋不同（自由基阳离子 vs 闭壳层），
     因此该对照不能干净分离“净电荷”与“Li 特异性”；需要第二阶段同电子态对照。
2. **Li 局域电荷/距离不是主要控制量**：在 156 个“中性单分子 + donor_atoms>0 + Li 电荷非负”
   的 Li 配合物中，Li Mulliken 电荷、Li–给体距离与 D_orb/Li 响应的 |ρ| 多数 ≤0.4；
   简单 `li_q + li_dist` 模型 R² 仅 **0.16–0.21**，残差 family η² 仍 **0.25–0.27**。
3. **极化率/电子软度的子集信号更强**：CORE239 交叠子集（n=69）中，
   D_orb 与极化率 Spearman **−0.468**、Li 响应 **−0.626**；
   但这些是描述性、受家族/尺寸混淆的子集相关，不能当因果。
4. **Born 型电荷稳定化基线可解释 IP 的电荷稳定化，不可直接用于 HOMO**：
   - ΔIP(water−gas) 平均 **−2.262 eV**；Born q=+1 基线平均 **−3.280 eV**；比值 **0.69**，
     Spearman **0.935**、Pearson **0.956**（n=106）。
   - 然而 q=+1 的 Born 若直接套到 HOMO 会预测负移约 −3.3 eV；实际 cation/LiM⁺ HOMO 响应
     为正（+4.50/+3.58 eV）→ **符号和量级都不对**。Born 是热力学/总电荷稳定化基线，
     不是轨道能位移模型。
5. **数据质量/电子态合法性是 Li 分析的前提**：
   - 236 个同时有 neutral/cation/Li HOMO 的分子中，**60 个 Li 态 donor_atoms=0**；
   - **2 个 Li Mulliken 电荷为负**（n-Hexane、Ethylcyclobutane，约 −8；Li–C 距离 1.15–1.18 Å），
     不是目标 Li⁺ 给体配位；若混入会把 Pearson 相关从弱正翻成强负；
   - 盐/离子对 20 个另作分类；最终 Li 特异性分析保留 **156 个中性单分子给体配合物**。

## 1. 电荷态对照（gas→water HOMO 响应）

| 态 | n | mean (eV) | median (eV) | sd |
|---|---:|---:|---:|---:|
| neutral | 156 | −0.058 | −0.042 | 0.150 |
| cation M⁺ (no Li, +1) | 156 | **+4.578** | +4.528 | 0.598 |
| LiM⁺ (+1) | 156 | **+3.388** | +3.455 | 0.549 |

- 中性响应近 0，+1 态无论有无 Li 都出现大的正 HOMO 位移；LiM⁺ 约是 M⁺ 的 0.75 倍。
- 这直接回应“历史约 52 倍 Li-vs-free 是否为 Li 特异性”的问题：
  **主要不是**；主要是带电态/电子态效应，Li 特异性被混杂在 M⁺ vs LiM⁺ 的电子结构差异中。
- 相关结果见 `wp3_charge_state_summary.csv`、`wp3_charge_state_comparison.csv`。

## 2. Li 局域描述符与基线

有效集合：n=156；变量来自 GFN2/ALPB 与 W21 元数据；极化和偶极只有 CORE239 交叠子集。

| target | predictor | n | Spearman | Pearson |
|---|---|---:|---:|---:|
| D_orb | Li Mulliken q | 156 | 0.272 | 0.380 |
| D_orb | Li–donor dist | 156 | −0.120 | 0.013 |
| D_orb | donor_atoms | 156 | −0.378 | −0.367 |
| D_orb | polarizability (subset) | 69 | −0.468 | −0.511 |
| D_orb | dipole (subset) | 88 | −0.061 | −0.147 |
| Li response | Li Mulliken q | 156 | 0.322 | 0.438 |
| Li response | Li–donor dist | 156 | −0.059 | −0.005 |
| Li response | donor_atoms | 156 | −0.323 | −0.380 |
| Li response | polarizability (subset) | 69 | −0.626 | −0.658 |
| Li response | dipole (subset) | 88 | −0.152 | −0.239 |

- 家族 η²：D_orb 0.295、Li 响应 0.269；最近给体原子 η² 仅 0.037/0.051。
- OLS（`li_q + li_dist`）：
  - D_orb R²=0.161，残差 family η²=0.274；
  - Li response R²=0.208，残差 family η²=0.254。
- 解释：Li Mulliken 电荷（局部电荷）与响应有弱正相关，距离几乎无关；
  给体数、分子极化率/家族结构影响更大；简单局域电荷+距离基线不足。
- 这些都是**描述性/相关性**；Mulliken 电荷依赖方法，极化率子集受尺寸/家族混淆；
  残差不能解释为“特异性配位能”。

## 3. 数据质量与合法性

| 项目 | 数量 |
|---|---:|
| 有 neutral/cation/Li 三态 HOMO 的分子 | 236 |
| donor_atoms=0 的 Li 态 | 60 |
| Li Mulliken 电荷 < 0 | 2 |
| Li Mulliken 电荷缺失 | 0 |
| 最终中性给体有效 Li 配合物 | 156 |
| 其中 salt/ion pair（已排除出中性主分析） | 20 |

- 负电荷 Li 例子：n-Hexane（Li q=−8.13，Li–C 1.15 Å）、Ethylcyclobutane（−7.73，1.18 Å）；
  donor_atoms=0，不是目标 Li⁺–给体配位，可能是自由基/非物理 Li–C 态。
- 这类“Li 态存在但化学上不是目标配合物”的样本必须在 Li 特异性分析中剔除，
  否则会严重歪曲相关/回归。
- 本 WP 不改写这些原始记录；只在分析中显式标记/排除，并建议在 Repo B 数据质量标记中
  保留 `donor_atoms`、`li_mulliken_q` 等 QC 字段。

## 4. Born 型电荷稳定化基线

- 半径代理：`R_eff = alpha^(1/3)`（alpha 为 GFN2 极化率，bohr³；bohr）；
  Born q=+1，gas→water：`ΔE_Born = −0.5 (1−1/80.4) q² / R_eff`（Hartree→eV）。
- n=106（CORE239 有极化率且 w23 有 IP）：
  - ΔIP 平均 **−2.262 eV**；Born 基线平均 **−3.280 eV**；比值 **0.690**；
    Pearson **0.956**、Spearman **0.935**；
  - 中性 HOMO 响应 mean **−0.024 eV**（Born q=0 给出 0，一致）；
  - cation/LiM⁺ HOMO 响应 mean **+4.504/+3.581 eV**（Born q=+1 给出 −3.28 eV，符号不一致）。
- 结论：
  1. Born 型基线可作为 **IP/总电荷稳定化** 的一级物理基线；半径/形状/显式溶剂仍造成偏差。
  2. 不能未经推导把 Born 离子溶剂化能套到 HOMO 轨道能；轨道能位移包含轨道弛豫、
     交换相关、SMD 非静电项等。
  3. 后续 WP6/WP7 若讨论电子态溶解度，应区分“总能量/自由能稳定化”与“轨道能位移”。

## 5. Repo A 23 分子（探索性）

- n=23；Li Mulliken 电荷仅 12 个有值；D_coord/D_orb 与 Li 电荷、Li–给体距离、
  给体数、denticity、极化率、偶极的 Spearman 见 `wp3_repo_a_correlations.csv`。
- 多数 |ρ|<0.4，样本小，仅作假设生成，不构成机制确认。
- 这部分用于与 Repo B 的 156 个 Li 配合物对照：Repo A 的严格 Gibbs 轴没有更强的
  “Li 电荷/距离”简单规律。

## 6. 第二阶段：最小区分性计算设计（不执行）

目标：把“净电荷/静电场”“Li 的电子/Pauli/电荷转移”“几何弛豫”“显式溶剂”分开。

1. **同电荷、同电子态对照**：
   - 中性分子 + 外部 +1 点电荷（无 Li 基函数/电子），放在 Li 位置；
   - 与真实 LiM⁺（同几何、同电荷）比较；再与 M⁺（自由基阳离子）比较。
   - 变量：净电荷 +1、静电场、Li 电子/Pauli/电荷转移；混杂：点电荷无交换/Pauli，Li 有。
2. **冻结几何 vs 弛豫几何**：同 Li 位置下冻结 vs 优化，分离几何重排。
3. **Li 距离扫描**：Li⁺ 沿给体轴 ±0.3/0.6 Å；区分局域场/极化 vs 成键/电荷转移。
4. **外部点电荷 vs Li⁺**：同位置同电荷、电场近似相同；若 HOMO 响应差异大，说明 Li 的
   电子结构/Pauli 不可忽略。
5. **介质扫描 + 显式第一壳层**：ε=1/7.58/18/80.4 与显式 DME；区分连续介质与局域配位。
6. 每个对照必须报告：改变的变量、几何/自旋/电子数/电荷转移、仍存混杂；
   不把回归残差自动赋名为“特异配位能”。

## 7. 可检验预测（候选，待 WP8 冻结）

- **P3.1**：在外部 +1 点电荷对照中，HOMO 响应应显著小于真实 LiM⁺；若两者接近，
  则 Li 特异性主要来自静电场而非 Li 电子结构。
- **P3.2**：在冻结几何下，Li 距离/给体数效应应减弱；若仍强，说明是电子/成键而非几何。
- **P3.3**：同电荷/同电子态的 +1 闭壳层对照（如 Li⁺ 替换为同位置点电荷/Na⁺）将给出
  介于中性与 LiM⁺ 之间的响应；若仍出现 +4 eV 级 HOMO 位移，则“带电态”是主因。
- **P3.4**：排除 donor_atoms=0 的 Li 态后，Li 电荷/距离与响应的相关仍弱；若新数据中
  该相关变强，说明旧样本的混杂大于真实趋势。

## 8. 诚实结论

1. 历史 Li-vs-free 大幅差异**主要不是** Li⁺ 特异性配位的直接证据；带电态本身就是大响应轴。
2. Li 局域电荷/距离对响应的解释有限；极化率/家族结构/电子态更值得研究。
3. Born 模型只能作总电荷稳定化基线，不能直接套 HOMO；把 Born 用于轨道能会得到错误符号/量级。
4. 数据中混有 60 个无给体 Li 态与 2 个负 Li 电荷态；不剔除会严重误导出结论。
5. 当前结果支持“多机制/状态依赖”，不支持“单一 Li 特异性配位机制”；第二阶段对照是必要的。
