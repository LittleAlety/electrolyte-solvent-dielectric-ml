# INNOVATION-4：长时 MD 的第二个种子（methanol 2 ns / bromobenzene 1 ns）

## 1. 设置

- methanol：120 分子，seed 20261221 与 20261222，2000 ps 生产（+30 ps 平衡）；
- bromobenzene：120 分子，seed 20261221 与 20261222，1000 ps 生产（+30 ps 平衡）；
- 与其它 MD 相同的固定电荷 OpenFF 2.1.0 + NAGL am1bcc、实验密度 NVT 协议。

## 2. 结果

| 体系 | 生产 | seed | ε_MD | block SD | g_MD | τ_int | n_eff | M5（g_MD） |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| methanol | 2 ns | 20261221 | 17.712 | 3.446 | 3.3196 | 645 | 77.5 | 32.02 |
| methanol | 2 ns | 20261222 | 17.121 | 4.000 | 3.2023 | 1447 | 34.5 | 30.92 |
| Bromobenzene | 1 ns | 20261221 | 3.140 | 0.458 | 0.887 | 1061 | 23.6 | 6.16 |
| Bromobenzene | 1 ns | 20261222 | 3.628 | 0.464 | 1.089 | 978 | 25.6 | 7.12 |

（ε_exp：methanol 33.6，bromobenzene 5.4；M2（g=1）：methanol 10.39，bromobenzene 6.69。）

## 3. 解读

1. **methanol 2 ns 的两种子一致**：ε_MD 17.712 vs 17.121（差 0.59，3.4%）；g_MD 3.3196 vs 3.2023
   （差 3.6%）→ 2 ns 下种子的 ε_MD 稳定性显著好于 200 ps 的 13.5–16.65。
   但仍只有实验 33.6 的 **0.52×**（固定电荷低估）。
2. **Bromobenzene 1 ns 两种子差异仍大**：3.140 vs 3.628（差 15%）；g 0.887 vs 1.089。
   结合 200 ps（2.15/3.04）与 600 ps（3.63）：跨运行 2.15–3.63 → **1 ns 仍未收敛**；
   τ_int ~20 ps、n_eff 24–26 仍偏低。
3. M5 用 MD g：methanol 30.92–32.02（exp 33.6，约 −5%~−8%）；bromobenzene 6.16–7.12（exp 5.4）。
   **n=2 体系、口径未统一**；不能当作预测结论。
4. 结论：**methanol（2 ns）在种子上基本稳定（3.4%）；bromobenzene 1 ns 还不行**；
   固定电荷低估（0.5–0.6×）与长度无关。

## 4. 下一步

- bromobenzene 更长（≥2–4 ns）与更多 seed；
- methanol 再加 seed 或更长（4 ns）；
- 有限尺寸校正的扩散；可极化力场。
