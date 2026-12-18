# OPEN RESEARCH 2.0 / WP7 报告：联合 Pareto 接口准备（跨仓库）

- 日期：2026-12-17
- 问题归属：**跨仓库接口（下游验证支线）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP7_20261217.md`
- 数据：Repo B INNOV6 v1（12）与 v2（8）+ Repo A WP6 交接表；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp7_pareto_interface.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp7_20261217/`
  - `innov6_joint_table_13.csv`
  - `pareto_layers.csv`
  - `wp7_summary.json`
  - `wp7_report.md`

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H7-1** Repo A 氧化轴覆盖不足以做联合 Pareto | 有 S_f 的候选 <5 | **3 个**（TMP、DMSO、TEGDME） | **PASS** |
| **H7-2** 加 GFN2 IP 轴改变高 ε 组前沿 | 公共子集上纯前沿 ≠ GFN2 前沿 | 纯：DMA/DMF/DMSO；加 IP：DMA/DMF/DMSO/**TMP** | **PASS** |
| **H7-3** Pareto 实现复现 INNOV6 v1 | 8 个前沿集合相同 | 完全一致 | **PASS** |
| **H7-4** 不产生加权综合分 | 无 score/weight 列 | 无 | **PASS** |

## 1. 候选并集（13 个）

v1（12）∪ v2（8）：v2 新增 **MEIM**；v1 独有 DBE、TEGDME、G3、PRN、DMDS。
所有候选均为已知溶剂；MEIM 的 ε 是 **CRAFT 预测值**，其余为实测 De。

| 候选 | 角色 | ε（来源） | 黏度 | 闪点 (°C) | GFN2 IP (eV) | Repo A S_f (eV) |
|---|---|---:|---:|---:|---:|---:|
| DBE | pareto_other | 3.080 (measured) | 0.690 | 25.0 | 13.141 | — |
| DEGDME | diluent | 7.230 (measured) | 1.089 | 70.0 | 13.224 | — |
| DMA | high_eps | 38.300 (measured) | 0.920 | 70.0 | 13.664 | — |
| DMDS | pareto_other | 9.770 (measured) | 0.620 | 24.4 | — | — |
| DMF | high_eps | 38.000 (measured) | 0.802 | 136.0 | 14.051 | — |
| DMI | high_eps | 37.600 (measured) | 2.070 | 93.0 | — | — |
| DMSO | high_eps | 46.500 (measured) | 2.470 | 85.0 | 13.736 | 6.351 |
| EEE | diluent | 5.700 (measured) | 1.268 | 71.1 | — | — |
| G3 | pareto_other | 7.500 (measured) | 2.058 | 231.0 | 12.838 | — |
| MEIM | high_eps | 33.925 (**CRAFT_predicted**) | 1.770 | 92.2 | 13.742 | — |
| PRN | pareto_other | 27.950 (measured) | 0.454 | 6.0 | 15.203 | — |
| TEGDME | pareto_other | 7.790 (measured) | 3.418 | 140.6 | 12.590 | 6.580 |
| TMP | high_eps | 21.260 (measured) | 1.891 | 83.7 | 14.527 | 7.945 |

- GFN2 IP 是 `w23_redox_dscf_layer` 的垂直 dSCF IP（gas），不是 Gibbs。
- Repo A S_f 仅 3 个候选有（TMP、DMSO、TEGDME）；与 GFN2 IP 不可混用。

## 2. 分层 Pareto（无加权分数）

- **B-pure-v1**：轴（De max, FlashPoint max, Viscosity min）；复算前沿 =
  `{DBE, DMA, DMDS, DMF, DMSO, G3, PRN, TEGDME}`，与 INNOV6 v1 `in_pareto_front` 完全一致。
- **B-pure-high-eps-all**：轴（ε max, 黏度 min）；高 ε 组前沿 = `{DMA, DMF, DMSO}`。
- **B-pure-high-eps-common**（有 GFN2 IP 的 5 个公共子集）：`{DMA, DMF, DMSO}`。
- **AB-GFN2-high-eps-common**（再加 GFN2 IP max）：`{DMA, DMF, DMSO, TMP}` → TMP 进入前沿。
- **A-only-repo-a-S_f**：有 Repo A S_f 的 3 个，在（S_f max, ε max, 黏度 min）下前沿 = `{DMSO, TMP}`；
  TEGDME 被 TMP 在所有三轴支配。

**注意**：H7-2 的比较在“有 GFN2 IP 的公共子集”上进行，避免缺失值混淆；判据未改。
两个 Pareto 层不是同一物理量：B-pure 只用纯组分物性，AB-GFN2 用 GFN2 垂直 IP 代理，
A-only 用 Repo A Gibbs S_f。**不合并为一个总排序**。

## 3. 物理量边界（必须保持）

- Repo A `S_f`/`S_Li`：计算绝热 Gibbs 氧化自由能；不是实验氧化起始电位，
  不是真实电化学稳定窗口，不是液相溶剂化自由能。
- GFN2 IP：垂直 dSCF 总能差代理；不是 Gibbs；与 S_f 不可混用。
- ε、黏度、闪点、熔点、沸点：纯组分物性；不是电解液性能（电导率、循环寿命、窗口等）。
- 混合物宏观性质（若未来使用 Repo B 混合设计）必须与纯组分物性分开。
- 所有候选都是已知溶剂；本表是接口演练，不是新候选/新电解液发现。
- 未使用任何加权综合评分；只用显式轴与方向的非支配关系。

## 4. 诚实结论

1. **Repo A 的氧化自由能覆盖不足以支撑真正的 A×B 联合 Pareto**：13 个 INNOV6 候选中只有 3 个有
   S_f（TMP、DMSO、TEGDME），3 点什么也判别不了；A-only 前沿 `{DMSO, TMP}` 只是接口演示。
2. **加入 GFN2 氧化代理会改变高 ε 组前沿**（TMP 进入），说明氧化轴在下游筛选中有区分度；
   但这是 GFN2 垂直 dSCF 代理，不是 Repo A 的 Gibbs，不能当作“已验证的氧化稳定性”。
3. Pareto 实现复现了 INNOV6 v1 的 8 个前沿（H7-3），说明接口未改变 Repo B 的既有筛选口径；
   我们没有引入加权分数（H7-4）。
4. 若要让筛选决策真正包含 Repo A 的物理信息，必须先用独立样本（≥52 分子）补足 Li 态和氧化
   自由能覆盖；当前只能把 GFN2 IP 作为带警告的排序代理。
5. 未启动新计算；H701–H703、OR-P6、Gate 1、T6 历史判定不变。

## 5. 下一步接口

- **Repo B**：可读取 `innov6_joint_table_13.csv` 与 `pareto_layers.csv`，按 InChIKey join；
  不要把 GFN2 IP 与实验/Repo A 的 S_f 混为一列；MEIM 的 ε 必须保留 `CRAFT_predicted` 标记。
- **WP6 handoff**：本 WP 的候选因子与 `descriptor_catalog.csv` 的证据等级一致。
- **未来**：用 WP4 的 198 个候选池或 INNOV6 候选做独立 Li 态 Gibbs 计算（≥52 分子），
  才能进行真正包含 Repo A 氧化自由能的 Pareto 分析。
