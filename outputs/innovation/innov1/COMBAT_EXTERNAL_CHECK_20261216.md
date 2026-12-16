# COMBAT 数据集外部检验：M0 结构模型（2026-12-16）

- 数据：`data/external_raw/combat/data.csv`（56 个溶剂；`De` 列 = 相对介电常数，
  `DeT` = 对应温度，单位 °C；`Density`、`Refraction`、`Viscosity`、`FlashPoint`、
  `MeltingPoint`、`BoilingPoint` 等）。
- 脚本：`scripts/innovation/combat_external_check.py`
- 输出：`outputs/innovation/innov1/{combat_m0_external_check.json, combat_m0_predictions.csv}`

## 1. 数据盘点

| 项目 | 数量 |
|---|---:|
| COMBAT 溶剂 | 56 |
| 有 De | 29 |
| 与 dielectric_v04 重叠 | 21 |
| **与 dielectric_v04 不重叠（新分子）** | **8**（且均不在 NBS514 73 个新分子中） |

8 个新分子：DPS（1-propylsulfonylpropane, De 32.62）、EMS（1-methylsulfonylethane, 57.50）、
DMI（1,3-dimethylimidazolidin-2-one, 37.60）、DMT（1,1,1-trifluoro-N,N-dimethylmethanesulfonamide, 23.00）、
EEE（1-ethoxy-2-(2-ethoxyethoxy)ethane, 5.70）、DMS（dimethyl sulfite, 21.89）、
MTBE（2-methoxy-2-methylpropane, 4.50）、DMDS（(methyldisulfanyl)methane, 9.77）。

其中 5 个 DeT 缺失（DPS、EMS、DMI、DMT、EEE、MTBE 共 6 个缺失），统一假定 298.15 K
并标记。

## 2. 与 CORE 的一致性冲突

21 个重叠分子中 19 个的 De 与 dielectric_v04 接近，但两个差异>2：

| 缩写 | 分子 | COMBAT De | dielectric_v04 | 差（De − v04）| DeT |
|---|---|---:|---:|---:|---:|
| NMA | N-methylacetamide | 3.97 | 178.47 | −174.5 | 31 °C |
| ACN | acetonitrile | 22.23 | 37.50 | −15.27 | 25 °C |

两个值与已知物理严重不符（NMA 室温 ε 约 178；乙腈 ε 约 36–38）→ COMBAT 的 De 存在
**数据错误或不同测量条件下的值**。它们不用于任何精度结论；也提示使用 COMBAT `De` 作
外部数据必须逐条核查。

## 3. M0（n=79 训练）在 8 个新分子上的外部表现

| 分子 | De（测量）| DeT (°C) | M0 预测 | |误差| |
|---|---:|---:|---:|---:|
| DPS | 32.62 | 假定 25 | 16.24 | 16.38 |
| EMS | 57.50 | 假定 25 | 21.89 | 35.61 |
| DMI | 37.60 | 假定 25 | 23.43 | 14.17 |
| DMT | 23.00 | 假定 25 | 22.05 | 0.95 |
| EEE | 5.70 | 假定 25 | **−8.13** | 13.83 |
| DMS | 21.89 | 20 | **−0.20** | 22.09 |
| MTBE | 4.50 | 假定 25 | 11.99 | 7.49 |
| DMDS | 9.77 | 20 | **−19.08** | 28.85 |

- **MAE = 17.42**，RMSE = 20.33，bias = −15.55（n=8）
- 21 个重叠分子上 MAE = 14.85（COMBAT De 与 M0 预测）
- **8 个中有 3 个预测为负 ε**（EEE、DMS、DMDS）；全 56 个 COMBAT 溶剂中 17 个预测为负。
- 负介电常数是非物理的 → 线性 ridge 在域外（砜、亚砜、磷酸酯、缩二乙二醇/glyme 等
  n=79 训练集中缺乏的化学家族）可以产生不可用外推。

## 4. 结论与影响

- 这是 M0 的第二次外部检验：NBS514 73 分子 MAE 8.46（含灾难性域外大误差）；
  COMBAT 8 新分子 MAE 17.42（且 3/8 出现非物理负值）→ **结构模型外部可靠性差**。
- 失败模式明确：**化学家族/官能团域外**（砜、亚砜、磷酸酯、硫代化合物、glyme 等、
  高 ε 酰胺）→ 需要家族分层、特征域检查与物理约束（ε ≥ 1）。
- 数据资产：新增 8 个纯液体 De 测量（来自 COMBAT 的二级编译），与 CORE/NBS514 均不重叠；
  但其中 2 个 COMBAT 与 CORE 的冲突值说明该数据源需逐条核查，不能直接并入训练。

## 5. 诚实边界

- DeT 缺失时假定 25 °C；
- COMBAT 是二级编译（sources/year 未逐条审计）；
- n=8 的面板统计功效很低；
- 我们未对 M0 输出做任何截断/物理修正（记录原始失败）。
