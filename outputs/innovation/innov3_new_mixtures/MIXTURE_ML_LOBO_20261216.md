# INNOVATION-3：混合规则的 ML 残差修正（56 个体系 LOO，探索性）

## 1. 设置

- 数据：**dev 36 对 + 修正后全归档新 20 对 = 56 个二元体系**（2572 点；new 按 DOI+pair 聚为 20 个体系，不按温度拆分）。
- 特征：x1、φ1、ε1、ε2、ln ε1、ln ε2、water 标志、对比度 |ln(ε1/ε2)|。
- 评估：**leave-one-system-out**（每次留出一个完整二元体系），体系等权 MAE（每体系 MAE 再平均）。
- 模型：
  - `GBM_direct`：HistGradientBoosting 直接预测 ε；
  - `GBM_on_Licht_residual`：先算 Lichtenecker ε_L，GBM 拟合残差 ε−ε_L，再相加；
  - 对照：Lichtenecker、摩尔线性、Looyenga 等经典规则。
- 脚本：`scripts/innovation/mixture_ml_lobo.py`；输出：`outputs/innovation/innov3_new_mixtures/mixture_ml_lobo.json`。

## 2. 结果（体系等权 MAE）

| 模型 | 全部 56 体系 | dev 36 | new 20 |
|---|---:|---:|---:|
| Lichtenecker | 1.807 | 0.873 | 3.487 |
| Looyenga | 1.660 | **0.729** | 3.336 |
| 摩尔线性 | 2.026 | 1.493 | **2.985** |
| **GBM_on_Licht_residual** | **1.544** | 0.786 | **2.909** |
| GBM_direct | 4.023 | 1.571 | 8.437 |

- **GBM_on_Licht_residual 整体最好（1.544）**，比最佳经典规则 Looyenga（1.660）低约 7%；
  在新 20 体系上也最好（2.909 vs 2.985 mole-linear）。
- 但在 dev 36 上（0.786）仍差于 Looyenga（0.729）→ 改善主要来自新体系的强氢键/含水系统，
  **不是所有体系都变好**。
- `GBM_direct` 很差（4.02）——无物理约束的直接插值不能学好组成依赖。

## 3. 诚实边界（很重要）

1. 这 56 个体系**全部来自同一个 ThermoML 归档**（不同 DOI），不是独立实验验证；
   没有真正的外部测试。
2. `new` 20 体系中 9 个正是原冻结外部 DOI 10.1021/acs.jced.8b00755 的体系 →
   所谓"新集"不是完全独立于之前的外部冻结集（该 DOI 本来就是预注册外部集）。
3. GBM 是黑箱，没有物理机制；LOO-system 只证明**拟合/内插能力**，不代表可迁移。
4. 之前发现：模型排序对评价单位（体系/点/对数体系）与是否含水敏感；GBM 的改善幅度
   在 n=56 上误差区间宽，未做 bootstrap CI。
5. 目前仍**不能**宣称"混合介电预测被解决"或"优于传统规则"；只是提示：在经典物理
   参考上做非线性残差修正是值得进一步在真正独立数据上检验的方向。

## 4. 下一步

- 在**真正未参与开发的独立来源**（新 DOI / 新实验 / 文献未收录体系）上验证残差修正；
- 加入更多物理特征（氢键供受体计数、Kirkwood g_eff、密度/折射率）并检查增益；
- 报告固定覆盖率下的风险—覆盖率与不确定性（INNOVATION-5 框架）。
