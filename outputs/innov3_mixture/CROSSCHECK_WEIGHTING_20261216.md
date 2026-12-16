# INNOV3 独立复算说明：拟合权重导致的两组结果差异（2026-12-16）

同一个预注册（`docs/innov3_mixture/PREREGISTRATION_INNOV3_MIXTURE.md`）下，本轮出现了
两份实现：

| 文件 | 实现 |
|---|---|
| `scripts/b752_mixture/innov3_lobo_excess.py` | A（另一会话；已提交） |
| `scripts/innov3_mixture/mixture_rules_evaluation.py` | B（本会话独立实现） |

**共同结论（两实现一致）**
- 开发集（2,278 点 / 36 体系 / 13 DOI）体系等权 MAE：
  Looyenga 0.7293、Bruggeman 0.7379、体积线性 0.8604、Lichtenecker 0.8734、
  CM 1.3129、摩尔线性 1.4928。
- Looyenga − Lichtenecker = −0.1441，CI [−0.2449, −0.0592]（不含 0）。
- 任何超额模型都没有超过 Looyenga；开发集最优超额模型也不优于 Lichtenecker（CI 跨 0 或更差）。
- 冻结外部集（55 点 / 5 对 / 1 DOI）：Lichtenecker 0.6075、Looyenga 0.6154，
  开发集选出的 Looyenga 没有在外部复现优势；G-I3-C 不通过。
- 外部集仅 5 对、1 DOI、全 PROTIC，功效极低。

**差异（拟合权重）**
- A 实现 `w = 1/n_pair`，再以 `Zw = Z*w, yw = y*w` 求最小二乘 → 等价于最小化
  Σ_i (1/n_i²)(resid_i)²，每个体系的总权重 = 1/n_i（**小体系权重更大**）。
- B 实现 `w = sqrt(1/n_pair)`，再以 `Zw = Z*sqrt(w)` 求最小二乘 → 最小化
  Σ_i (1/n_i)(resid_i)²，每个体系的总权重相等（**符合"体系等权"预注册**）。
- 该差异只影响**带拟合参数的超额模型**（无参数的传统规则不受影响）。
  例：CM 坐标 + h + contrast 系数在 A 权重下外部 MAE = 0.2695，
  在 B 权重下 = 0.4452；外部集只有 5 对，参数估计对权重高度敏感。
  开发集 LOBO 上，A 的 excess_ln(full) 0.9043 vs B 的 log:protic+contrast 0.801，
  两者都不优于 Looyenga 0.7293。

**结论**：权重选择会改变超额模型的数值和外部表现，但不改变本轮的主结论
（幂平均参考显著优于 Lichtenecker；化学超额项在开发集未证明优于最佳传统规则；
外部未确认开发集优势）。建议后续把"体系等权"定义固定为
Σ_system (1/n_s) Σ_i resid²（B 实现），并在正式外部测试前再冻结一次。
