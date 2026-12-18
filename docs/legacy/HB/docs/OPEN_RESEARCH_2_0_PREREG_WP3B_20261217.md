# OPEN RESEARCH 2.0 预注册：WP3B — Li⁺ 配位响应与独立同层检验（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（化学环境如何改变电子结构；Li⁺ 配位）**
- 数据：Repo A 已冻结的 23 分子响应表 + Repo B @ `617be6c`（只读），零新计算：
  - Repo A `unified_physical_response.csv`（23 分子；S_f/S_Li/D_coord/D_elec/D_thermal/D_ens）
  - Repo B `w23_orbital_medium_layer.csv`（246；free/Li 的 HOMO，4 介质）
  - Repo B `w23_redox_dscf_layer.csv`（246；free 的垂直 dSCF IP，4 介质）
  - Repo B `w24_condition_redox_layer.csv`（246；C1 [LiM]+ 的垂直 dSCF IP，4 介质）
  - Repo B `w21_chemical_space_metadata.csv`（身份/家族）
- 性质：**预注册确认性分析 + 精确热力学关系核算**。判据在聚合统计量前冻结。

## 0. 定义（区分恒等式 / 物理近似 / 经验模型）

- **精确热力学恒等式（Repo A，23 分子）**：
  - `D_coord = S_Li − S_f`，`S_f = G(M_plus)−G(M)`，`S_Li = G(LiM_2plus)−G(LiM_plus)`；
  - `D_coord = dG_attach(cation) − dG_attach(neutral)`（Li⁺ 参考在差值中抵消）；
  - `D_coord = D_elec + D_thermal − D_ens`（主集 12；扩展 11 的 D_ens=0 为构造性 0）。
  这些是**恒等式**，不作预测检验，只核算闭合与符号。
- **同层物理量（Repo B，246）**：
  - `D_orb(m) = HOMO_free(m) − HOMO_Li(m)`（GFN2-xTB/ALPB 轨道能差）；
  - `D_IP(m) = IP_C1(m) − IP_free(m)`（GFN2 垂直 dSCF 总能差；C1=[LiM]+）。
  - 两者都不是 Gibbs 自由能，也不含 ZPE/热校正；`D_IP` 是 `S_Li−S_f` 在**垂直
    dSCF/GFN2** 层的类似物，不是 `D_coord` 本身。
- **经验/历史探索**：OR-P5（n=23，自由能 vs 轨道，r=0.382）仍为 EXPLORATORY；
  本 WP 不把它当独立证据；本 WP 的同层 246 检验也不是自由能确认。

## 1. 样本

- **独立集（主）**：Repo B W21-246 中排除与 Repo A 23 重合的 19 个分子，剩 **227** 个
  （WP1 已知 A23 在 W21-246 中 19 个）。所有检验以 227 为主样本。
- 全 246 作为次要报告；不混入独立集结论。
- 每个介质要求轨道层 free/Li、redox 层 free IP、condition 层 C1 IP 均有效；缺失不插补。

## 2. 假设与判据

### H3B-1（同层 orbital vs dSCF IP 的一致性，gas，独立 227）

- 指标：Spearman ρ(D_orb, D_IP)；median |D_orb − D_IP|（eV）。
- 判据：**ρ ≥ 0.90 且 median|差| < 0.5 eV** → PASS；否则 FAIL。
- 会推翻：若二者相关低或差大，则“同层轨道≈IP”不成立，OR-P5 的差异不能归因于
  自由能/方法之外的因素。

### H3B-2（H3B-1 在 4 个介质中的稳健性）

- 对 gas/thf/benzaldehyde/water 分别做 H3B-1 的同一判据。
- 判据：**至少 3/4 个介质**满足 ρ≥0.90 且 median|差|<0.5 eV → PASS；否则 FAIL。

### H3B-3（Repo A 热力学闭合与 Li 效应符号，23 分子）

- 闭合：`max |D_coord − (D_elec + D_thermal − D_ens)|`，要求 **<1e-5 eV**；
- 符号：`D_coord > 0` 的分子数 ≥ **20/23**。
- 判据：两个条件同时成立 → PASS；否则 FAIL。
- 说明：这是恒等式/符号核算，不是预测；不把闭合当发现。

### H3B-4（OR-P5 的独立确认状态）

- **不是数值假设**：本 WP 的 246/227 样本没有 Gibbs 自由能，因此**不能**独立确认
  OR-P5 的“自由能 vs 轨道”关系；只能报告同层 orbital vs dSCF 的一致性。
- 结论必须保留：OR-P5 仍为 EXPLORATORY，独立自由能确认仍待独立样本+预注册。

## 3. 描述性

- D_orb / D_IP 的均值/中位/最小/最大、符号冲突数、比值。
- OR-P5 的 23 分子（r=0.382）与本 WP 同层 227 分子结果的对照。
- 不把 `D_IP` 或 `D_orb` 称为 Gibbs 自由能或电化学窗口。

## 4. 本轮不做

- 不启动新计算；不使用扩展 11 做系综确认（已无系综标签）。
- 不改写 H701–H703、OR-P6、Gate 1、T6。
