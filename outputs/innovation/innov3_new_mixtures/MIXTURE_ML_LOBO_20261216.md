# INNOVATION-3：机器学习（GBM）能否在 leave-one-system-out 上超过经典混合规则

- 脚本：`scripts/innovation/mixture_ml_lobo.py`
- 输出：`outputs/innovation/innov3_new_mixtures/mixture_ml_lobo.json`
- 单位：59 个 (体系, DOI, T) 组：dev 36 对 + 新发现 23 组（294 点），合并后按体系留出。

## 1. 结果（体系等权 MAE）

| 模型 | 全部 59 单位均值 | 中位 | dev | new |
|---|---:|---:|---:|---:|
| **Lichtenecker** | **1.741** | 0.720 | 0.873 | **3.098** |
| Looyenga | 1.800 | 0.575 | 0.729 | 3.476 |
| mole_linear | 2.774 | 1.141 | 1.493 | 4.778 |
| GBM_direct | 3.696 | 1.142 | 1.571 | 7.023 |
| **GBM_on_Licht_residual** | **1.489** | 0.739 | 0.786 | **2.589** |

- **GBM 在 Lichtenecker 残差上的 Δ-learning 把全部体系均值 MAE 从 1.741 降到 1.489
  （−14.5%）**；dev 0.873→0.786，new 3.098→2.589（也是改善）。
- 纯黑箱 GBM_direct 明显更差（3.696）——**物理基准（Lichtenecker）是必需的**。
- 但注意：这是**留一体系（LOSO）**的结果，59 个体系中 36 个来自同一 dev 编译源；
  GBM 学习“Lichtenecker 残差”中有多少是跨体系可迁移的，还需独立来源验证。
- 中位数上 Looyenga（0.575）仍优于 GBM（0.739）：**均值vs中位、dev vs new 的排序不一致**。

## 2. 这说明什么

- **“加一个物理基准 + 残差学习”比“纯 ML”和“纯物理规则”都好**：Δ-learning on
  Lichtenecker residual 在总体均值上优于所有 4 个传统规则，包括开发集最优的 Looyenga。
- 这是 INNOVATION-3 首次出现**超过最强传统基线**的候选（虽然只在 LOSO 均值上，且
  dev 来源主导）；需要独立来源（不同 DOI/公司/实验）确认，且不能说“通过了”。
- 下一步：只在新发现 23 组（独立 DOI）上做 LOSO 训练/验证，看残差学习是否仍有效；
  用固定超参数（已在本脚本冻结）不调参。
