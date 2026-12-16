# INNOVATION-2：CRAFT-ε 独立复算与 CRAFT 残差 Δ-learning 检验（2026-12-16）

## 1. CRAFT-ε 独立复算（M3 交叉检验）

- 脚本：`scripts/innovation/run_craft_epsilon_n79.py`、`analyze_craft_epsilon_n79.py`
- 输出：`outputs/innovation/innov2/craft_epsilon_n79.json`、`craft_epsilon_n79_eval.json`
- 包：`craft_epsilon 1.0.0`（xtb 6.7.1 自动下载），**298.15 K SMILES → GFN2-xTB/ALPB 构象系综**。

| 指标 | 值 |
|---|---:|
| n=79 中成功 | **77** |
| 失败（CRAFT 域外：<2 碳）| methanol、dichloromethane |
| MAE（77）| **4.823** |
| RMSE | 18.41 |
| bias（craft − exp）| −3.19 |
| 中位绝对误差 | 1.77 |
| \|err\|≤1 / ≤3 | 30 / 52 |

- 另一会话的 M3 复算为 MAE 4.799（同样 77 个分子）；差异 0.024 来自 CRAFT 构象系综/RDKit
  平台随机性（包文档说明可有几个百分点波动）。两者一致。
- 最差：N-methylacetamide（178.47→22.33，err 156）、三氟乙酸（39.5→13.78）、2-乙酰噻吩
  （29.19→16.05）、二甘醇（30.95→20.23）等强氢键/酸性体系。
- 边界：CRAFT 训练集未公开，n=79 中可能有些分子已在其 1393 种训练液体中 → 4.8 可能偏乐观；
  本报告不声称 CRAFT 与我们在独立分子上的对比是公平的。

## 2. 在 CRAFT-ε 残差上做 Δ-learning 能否改进？

- 残差 r = ε_exp − ε_CRAFT；特征：RDKit 10 描述符 + T + DFT μ + CRAFT 内部量
  （eps_inf、mu_eff、class one-hot、n_conf）；LOOCV ridge（alpha 0.1–100）。
- 脚本：`scripts/innovation/innov2_delta_craft.py`；输出：`outputs/innovation/innov2/innov2_delta_craft.json`。

| α | residual 预测相关 | M3 + 残差 MAE |
|---:|---:|---:|
| 0.1 | −0.046 | 11.99 |
| 1 | −0.041 | 11.19 |
| 10 | −0.049 | 8.98 |
| 100 | −0.058 | 6.39 |
| — | — | M3 基线 **4.80** |

**结论**：在这些特征下残差**没有可学习的信号**（相关系数≈−0.05），M3+残差的 MAE 全部差于
M3 本身（最好的 α=100 也为 6.39 > 4.80）。残差均值 3.19、中位仅 0.02，说明均值偏差由少数
强氢键异常点（NMA 等）驱动。

**诚实边界**：仅尝试了这一组特征/线性模型；更丰富特征、非线性模型或更强氢键描述符可能
有不同结果（未测试）。
