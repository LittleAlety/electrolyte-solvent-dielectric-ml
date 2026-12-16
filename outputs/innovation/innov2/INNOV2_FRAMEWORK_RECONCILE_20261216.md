# INNOVATION-2 round 7：g_eff 的“配位/取向”与“偶极定义”混淆（n=77 共同分子）

## 1. 动机

我们用 DFT 气相偶极 μ_dft 反演 Kirkwood–Fröhlich 的 g_eff；CRAFT-ε 用构象系综有效
偶极 μ_eff（片段标度 + Boltzmann 均方）且**不显式给 g**。如果 μ_eff 已经吸收了一部分
取向关联，那么

    g_tilde = g_eff · (μ_dft / μ_eff)²

应当更接近 1，且不应再有 protic/nonprotic 的巨大差异。

## 2. 结果（77 个共同分子）

| 量 | 中位 | IQR | log 标准差 |
|---|---:|---|---:|
| g_eff（μ_dft 反演） | 1.404 | [0.963, 3.264] | 0.892 |
| **g_tilde（μ_eff 归一化）** | **1.231** | **[1.020, 1.647]** | **0.499** |

- **protic vs nonprotic 的 g_eff 差异（中位 3.17 vs 1.08，Δ=2.09，bootstrap CI [0.87, 2.63]）
  在 g_tilde 中完全消失（1.235 vs 1.231，Δ=0.003，CI [−0.23, 0.19]）。**
- g_tilde 有 84.4% 落在 [0.5, 2]，66.2% 落在 |g−1|<0.5。
- μ_dft/μ_eff 的平方中位 0.83（p10 0.29，p90 2.02）；log(ratio) 与 log(g_eff) 的
  Pearson 相关 **−0.85**（秩相关 −0.82）：**g_eff 的绝大部分变异可以由 μ 的定义差
  （气相单体 vs 构象系综有效）解释**。

## 3. 这意味着什么（本轮最重要的方法论结论）

- 我们此前把 g_eff 的 protic/nonprotic 巨大差异（3.22 vs 1.08）当作“氢键网络的取向
  关联”；但换成 CRAFT-ε 的构象系综有效偶极后，两个类的 g 都变成 ≈1.23——
  **该差异主要来自“用 DFT 气相偶极去归一化”的定义效应，不完全是真实的取向关联**。
- 这解释了为什么 M4 无论如何都追不上 M3：M4 的 g_eff 里混入了 μ 定义误差；
  CRAFT-ε 的 μ_eff 已经吸收了它。
- 所以**“protic 的 g_eff 难预测”这一结论必须修正为“我们的 g_eff 里混有 μ 定义误差”**；
  要用 g 做真实取向关联，必须用一个与构象系综一致的有效偶极来定义 g。
- 也解释了 g_tilde 仍是 1.23（不是 1）：CRAFT 的 μ_eff 也不是“真实”分子偶极，是拟合量。

## 4. 诚实边界与下一步

- n=77（共同集），描述性；bootstrap 4000。
- g_tilde 的“更接近 1”不等于 CRAFT 的 μ_eff 就是物理真实偶极——它是 41 参数拟合的
  有效量；两者坐标不同，不能混用（我们已用同一 Kirkwood–Fröhlich 方程把两者都映射到
  g，比较才成立）。
- 下一步：以 g_tilde 作为“去定义混淆的”关联量，重新做家族/化学类分层；或在
  LOOCV 中用 μ_eff 训练 `g_tilde` 的预测（不走 M4 的 g_eff 路线）。

产物：`scripts/innovation/innov2_framework_reconcile.py`、`outputs/innovation/innov2/innov2_framework_reconcile.json`。
