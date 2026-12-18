# 原始 v2 科学缺口闭合专项（V2 SCIENTIFIC GAP CLOSURE）

- 启动：2026-12-16
- 依据：2026-12-16 的 v2 合规审计（Stage 0–9 逐项、三个核心问题、第 23 节 11 项最低成果）
- 原则：**不再重复 WPB5，也不盲目扩池**；只处理原始 v2 的科学缺口；优先做不需要新增
  DFT 的任务。

## 任务清单（按审计建议的优先级）

| 优先级 | 任务 | 新增 DFT | 状态 |
|---|---|---|---|
| P0 | 修正 WPB6 的 SL 数据及错误结论 | 否 | **已完成（2026-12-16）** |
| P0 | 在最新 48 态标签上重建最终排序与不确定性证据 | 优先否 | **已完成（2026-12-16）** |
| P0 | 完善外部锚点原始文献验证与物理可比性 | 否 | **已完成（2026-12-16）** |
| P1 | 分析 TEGDME、PS、SN 的配位位移机制 | 优先否 | **已完成（2026-12-16）** |
| P1 | 分解跨家族泛化失败与描述符缺陷 | 否 | **已完成（2026-12-16）** |
| P1 | 建立统一的物理信息—排序—决策理论框架 | 否 | **已完成（2026-12-16）** |

## 计数更正（审计指出）

- P0–P3 实际新增：ES、PS、HMDSO（3）+ FEC、VC、EA、TEGDME（4）+ SN、MA、THTO、DEE（4）
  = **11 个不同分子**，扩后 **23 个分子**（12 主集 + 11 扩展）。
- “19”是 P3 执行前的**参照池规模**（12 主集 + P0/P1 的 3 + P2 的 4），**不是**新增分子数。
- 本专项后续所有文档按 11 新增 / 23 总数表述。

---

## 已完成：P0-1 WPB6 S_LiR 系综结论修正

**错误**：`outputs/physics_completion/explicit_solvation/liMR_ensemble/CONCLUSIONS_S_LiR_ENS.md`
把两对差值写错，并据此给出“三对全部拉开到 0.05 eV 以上”的错误结论。

| 分子对 | 原写 | 按 `s_lir_ens_table.csv` 重算 |
|---|---|---|
| DME \| DOL | −0.1782 | −0.178169（原本正确） |
| DME \| SL | −0.1262 | **−0.135925** |
| DOL \| SL | +0.0520 | **+0.042244** |

**修正后的结论**：只有 DME|DOL（0.178 eV）与 DME|SL（0.136 eV）超过 0.05 eV 数值
地板；**DOL|SL = 0.0422 eV 仍低于 0.05 eV，该对仍是 UNSOLVED**。DOL|SL 从单构象
+0.0461 到系综 +0.0422 是略缩小，不是放大。

**依据**：`s_lir_ens_table.csv` 的 `S_LiR_ens_ev`：DME 7.407190、DOL 7.585359、
SL 7.543115。自动生成的 `WP6_S_LiR_ENS_REPORT.md` 的成对差值表本来就正确
（−0.1782 / −0.1359 / +0.0422），本次只修正手写结论文件。

**防回归**：新增 `tests/test_wp6_s_lir_consistency.py`（3 项）：从表重算三对差值、锁定
修正后的数值与结论、要求自动报告与结论文件一致。

**仍未解决（WPB6 的边界，已写入原文 §4）**：DME⁺ 系综仅 1 个有效成员；DEC⁺ 无 DFT
极小点（`MISSING_STATE`）；Normal 与 VeryTight 混用；审计建议的 8–12 个代表体系
目前主要是 4 个分子（DME/DOL/SL/DEC）。这些不是算术错误，而是证据强度限制，需在
结论中保持声明。


---

## 已完成：P0-2 在最新 48 态标签上重建排序与不确定性证据

**触发**：`uncertainty_index.json` 生成于 2026-11-26，记录的输入哈希是旧标签
（`production_ensemble_labels.csv` = `c21003f5…`），而当前标签已是 `668c9670…`；
`build_wp5_uncertainty.py --check` 报 `CHECK FAILED -- drifted`。

**做法**：把旧表整体备份到 `outputs/physics_completion/active_learning/wp5_v3_frozen_20261126/`，
用 `build_wp5_uncertainty.py`（同一脚本、同一冻结判据与阈值）在最新标签上重建
`wp5_v3/`；重建后 `--check` 通过。

**结果（132 对）**：

| 列 | 旧 | 新 |
|---|---|---|
| `three_state_provisional` | STABLE 111 / UNRESOLVED 16 / VETOED 3 / ROBUST_INVERSION 2 | **相同** |
| `three_state_certified` | NOT_CERTIFIABLE 104 / STABLE 22 / UNRESOLVED 3 / VETOED 3 | **相同** |
| `three_state_with_external` | STABLE 111 / UNRESOLVED 16 / VETOED 3 / ROBUST_INVERSION 2 | **相同** |

- 数值上 11 对变化，**全部是含 EC 的 `A2_li` 对**：EC 的 `S_Li` 移动了 **0.0184 eV**
  （`D_S_Li` 同步移动同样量）。
- `ranking_metrics.csv` 只有浮点尾数差异；输入变化仅 `production_ensemble_labels.csv`
  与 `blind_replay/target_pool_AB.csv`。
- **结论：严格系综标签的更新没有改变任何三态判定**——排序证据对这次标签刷新是稳健的。
  这直接补上了审计里"部分稳健翻转仍需要独立不确定性复核"的那一条：现在已经复核过，
  翻转计数没变。


---

## 已完成：P0-3 外部锚点原始文献验证与物理可比性

产物：`outputs/physics_completion/anchor/anchor_source_verification_20261216.{md,json}`。

- **文献归属已核实**（IOPscience）：测量源 = Ue、Ida、Mori，
  *J. Electrochem. Soc.* **141**(11) 2989–2996 (1994)，DOI 10.1149/1.2059270；转录载体 =
  Okoshi、Ishikawa、Kawamura、Nakai，*ECS Electrochem. Lett.* **4**(9) A103 (2015)，
  DOI 10.1149/2.0051509eel（开放获取）。
- **换算约定已从原文核实**：Okoshi 式 (2) 用 E°(SCE/SHE)=0.24 V、
  E°(Li⁺/Li)/SHE=−3.04 V → **+3.28 V**；正文明确“实验值依赖盐种与浓度”，并称其为
  “intrinsic oxidation potentials”。
- **数值本身仍是 `transcription_only`**：Fig. 1 的数值在图内、文本层取不到；Ue 1994 全文
  订阅外。因此不升级 `repo_verification`，原数据文件未改。
- **物理可比性**（Gate 1 维持未通过）：计算量是 SMD 连续介质中的绝热单电子氧化自由能，
  实验量是不可逆分解 onset；介质（无盐/无阴离子/无显式溶剂 vs 季铵盐电解液）、分子性
  （单分子阳离子 vs 分解/质子转移）都不可比；仅标度换算（+3.28 V）与温度部分可比。
  tier1=0、tier2=14、tier3=73、τ_b=0.4286（21 对）不变；只能作同条件系列趋势。
- 引用格式已写定，禁止写“生产 DFT 排序已被溶液实验验证”，也禁止把不一致简单归因于 DFT 算错。


---

## 已完成：P1-4 / P1-5 配位位移机制与跨家族泛化

产物：`docs/handoffs/wpb5_d3_1_d4_20261211/P1_MECHANISM_GENERALISATION_20261216.md`；
23 分子标签表 `outputs/physics_completion/wpb5_extension_23_molecules_20261216.csv`。
全部为描述性分析（n=23，无新 DFT，不做显著性宣称）。

- **柔性 > 给体数**：`D_coord` 与 `rotatable_bonds` 的 Pearson r=**+0.687**（Spearman
  仅 +0.347，几乎由 TEGDME 拉动）；与 `donor_count` r=+0.227 / ρ=−0.106。
- **家族不是充分统计量**：ether 0.399–1.791；nitrile 0.060（SN）–0.606（AN）；PS（sultone，
  D=−0.099）是 23 个分子中唯一负值；TEGDME（5 给体、12 可旋转键）D=1.791 远超主集上限 1.132。
- **描述符缺陷**：PS 与 ES 同为 3 给体、都含硫，D 差 0.87 eV → 现有描述符（给体数/
  可旋转键/家族）无法预测跨家族 `D_coord`；要可迁移必须用电子结构量（HOMO 局域化、
  给体轨道能量、配位几何/螯合数）。TEGDME、PS、SN 记为反例，不用来调参。

## 已完成：P1-6 统一物理信息—排序—决策框架

产物：`docs/V2_UNIFIED_FRAMEWORK_20261216.md`（组织性框架，非新理论）。

- 三层对象（物理信息 / 排序 / 决策）与各自误差不等价——WPB1 与方法审计、Week-32
  MAE-最优≠排序-最优为证。
- 五类误差来源的独立性与量级（方法 0.345 eV、数值 0.008–0.042、构象 0.034、配位 0.268、
  外部无 tier-1）；区间必须为加性包络，不可由被比较差值读出（T7）。
- 证据分级 A–D：无 certified ROBUST_INVERSION；C 级只能作系列趋势；P0–P3 属 D 级
  （含 FRAGILE，不得写成支持）。
- 升级为"理论"缺三样：可预测 D_coord 的电子结构描述符、分离度—不确定度—预算的
  定量决策模型、tier-1 外部锚点。均超出无 DFT 范围。
