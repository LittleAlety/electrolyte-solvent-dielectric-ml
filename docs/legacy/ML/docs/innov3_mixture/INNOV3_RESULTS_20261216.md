# INNOVATION-3 结果：二元混合溶剂的介电混合规律与超额极化模型（LOBO/LODO/LOMO + 外部检验）

- 日期：2026-12-16
- 预注册：`docs/innov3_mixture/PREREGISTRATION_INNOV3_MIXTURE.md`
- 脚本：`scripts/b752_mixture/innov3_lobo_excess.py`
- 数据：`outputs/b752_mixture/innov3_lobo_excess.json`
- 开发集：`outputs/b750_completion/mixtures/mixture_cm_corrected.csv`
  （2,278 点、36 对、13 DOI；288–338 K；x_1∈[0,1]；PROTIC_PRESENT 1,728 / APROTIC_PAIR 550）
- 外部集：`outputs/b752_mixture/independent_mixture_points.csv`
  （55 点、5 对、1 DOI、298.15 K、全部 PROTIC_PRESENT；每对含 x=0/1 纯组分端点）

## 1. 开发集（体系等权 MAE；36 对）

| 规则 | 体系等权 MAE | 点级 MAE |
|---|---|---|
| Looyenga (α=1/3) | **0.7293** | 0.6141 |
| Bruggeman | 0.7379 | 0.6165 |
| 体积分数线性 | 0.8604 | 0.7495 |
| Lichtenecker | 0.8734 | 0.7282 |
| Clausius–Mossotti（体积分数） | 1.3129 | 1.0914 |
| 摩尔分数线性 | 1.4928 | 1.1148 |

> 上述 6 个基线是**无拟合参数**的规则，所以 LOBO/LODO/LOMO 与其 in-sample 数值相同
> （不存在泄漏；留出只对拟合型模型有意义）。

## 2. 超额极化模型（P_mix = P_ref + x(1−x)·θ，θ = w₀ + w₁·I_protic + w₂·|ln(ε₁/ε₂)|）

按预注册在两个参考坐标（ln ε、Clausius–Mossotti `(ε−1)/(ε+2)`）和 Looyenga 幂平均上
叠加，并以“二元体系等权”的最小二乘拟合；LOBO/LODO/LOMO 全部重拟合：

| 模型 | LOBO 体系等权 MAE | LODO | LOMO |
|---|---|---|---|
| excess_ln_w0+w1+w2（最佳超额模型） | 0.9043 | 0.9357 | 0.9028 |
| excess_ln_w0 | 0.9948 | 1.0100 | 1.0531 |
| excess_cm_w0+w1+w2 | 1.0839 | 1.2031 | 1.2213 |
| （对照）Lichtenecker | 0.8734 | 0.8734 | 0.8734 |
| （对照）Looyenga | **0.7293** | **0.7293** | **0.7293** |

**没有超额模型超过传统基线。** 最好超额模型在 LOBO 上仍比 Lichtenecker 差 3.5%，
比最强基线（Looyenga）差 24%。

## 3. 配对 bootstrap（按 36 对重采样 4000 次，LOBO 体系等权 MAE 差）

| 对比 | 差值 (A−B) | 95% CI |
|---|---|---|
| Looyenga − Lichtenecker | **−0.1441** | [−0.2449, −0.0592]（不含 0） |
| excess_ln(full) − Lichtenecker | −0.0198 | [−0.2355, +0.1973]（跨 0） |
| excess_ln(full) − Looyenga（最强基线） | +0.1242 | [−0.0283, +0.2889]（跨 0） |

## 4. 幂指数 α 对照（全部 36 对）

全开发集最优 α=0.40（体系等权 MAE 0.7252）；α=1/3 为 0.7293；按 LOBO 在训练折内选
α，35/36 折选 0.4、1 折选 1/3，LOBO 评价 0.7320——与 α=1/3 几乎无差别，**不构成额外改进**。

## 5. 冻结外部集（55 点，5 对，1 DOI，一次评价）

| 规则 | 体系等权 MAE | 点级 MAE |
|---|---|---|
| Lichtenecker | 0.6075 | 0.6075 |
| Clausius–Mossotti | 0.6081 | 0.6081 |
| Looyenga | 0.6154 | 0.6154 |
| Bruggeman | 0.6156 | 0.6156 |
| 体积分数线性 | 0.6454 | 0.6454 |
| excess_cm_w0+w1+w2（开发集未选出） | **0.2695** | 0.2695 |
| excess_ln_w0+w1+w2 | 0.9423 | 0.9423 |

**开发集选出的模型是 Looyenga（LOBO 最优）**：它在外部集上 0.6154 略差于 Lichtenecker
0.6075，未通过 G-I3-C。外部集只有 5 个体系、1 个 DOI、单一温度、全为 PROTIC，统计
功效极弱。

### 一个未解释的异常（只记录，不当作证据）

`excess_cm_w0+w1+w2` 在外部集上 0.2695，远好于所有基线；但它在开发集 LOBO 上是
1.0839（差于 Lichtenecker）。两者不一致，提示外部 5 对（共享同一组分的 PROTIC 对）
可能让该超额项出现有利的**外推**。在更多独立来源、更多体系上复现之前，不能据此声称
任何优势；本预注册的外部指标以“开发选出的模型”为准，结论仍是 G-I3-C 未通过。

## 6. 相对预注册门槛的判定

| 门槛 | 结果 | 判定 |
|---|---|---|
| **G-I3-A**：Looyenga 相对 Lichtenecker 体系等权 MAE 改善 ≥10% 且 bootstrap 95% CI 不含 0 | 改善 **16.5%**（0.8734→0.7293），CI [−0.2449,−0.0592] | **PASS** |
| **G-I3-B**：任一超额模型相对最佳传统基线改善 ≥10% 且 CI 不含 0 | 最好超额模型 0.9043 vs Looyenga 0.7293（更差） | **FAIL** |
| **G-I3-C**：开发选定模型在外部 5 体系上体系等权 MAE 低于 Lichtenecker | 0.6154 vs 0.6075（略高） | **FAIL** |

## 7. 结论与适用域

- 在这批 36 对/2,278 点的开发集上，**Looyenga 幂平均（α=1/3）是最好且最简单的混合规则**，
  比 Lichtenecker 稳健地低 16.5% 的体系等权 MAE（bootstrap CI 不含 0）。
- 超额极化模型（ln/CM/Looyenga 三个参考坐标、三个项子集）**没有**超过这一基线。
- 开发集以醇/醚/二醇/烷烃等 PROTIC 体系为主（PROTIC 1,728 点），仅含少量电池溶剂
  （GBL、DMC 等）；对碳酸酯/腈体系的可迁移性未验证。
- 外部集仅 1 个 DOI、5 个体系、单一温度 → 不能作为独立外部验证的强证据；按预注册如实
  记为未通过，并保留“excess_cm 外部异常”为开放问题。
