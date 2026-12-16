# INNOVATION-3：机器学习（GBM）能否在 leave-one-system-out 上超过经典混合规则

- 脚本：`scripts/innovation/mixture_ml_lobo.py`
- 输出：`outputs/innovation/innov3_new_mixtures/mixture_ml_lobo.json`
- 单位：**56 个体系（pair）**：dev 36 对 + 新发现 20 对（原 23 个 (DOI,pair,T) 组按
  pair 合并，因为同一 pair 的多个 T 必须留在同一个 fold；按 T 拆分会泄漏），2,572 点。
- 模型全部**留一体系（LOSO）**训练/预测，超参数固定，不调参。

## 1. 结果（系统等权 MAE）

| 模型 | 均值 | 中位 | dev | new |
|---|---:|---:|---:|---:|
| **Looyenga** | **1.660** | **0.529** | 0.729 | 3.336 |
| Lichtenecker | 1.807 | 0.789 | 0.873 | 3.487 |
| GBM_on_Licht_residual | **1.544** | 0.751 | 0.786 | **2.909** |
| mole_linear | 2.026 | 1.047 | 1.493 | 2.985 |
| GBM_direct | 4.023 | 0.980 | 1.571 | 8.437 |

- **GBM 在 Lichtenecker 残差上的 Δ-learning 在“全部 56 体系均值 MAE”上最优（1.544）**，
  略优于 Looyenga 1.660（−7%），且 new 集 2.909 也不错。
- 但**中位数上 Looyenga（0.529）仍明显最好**（GBM 0.751）；且 new 集里 mole_linear
  （2.985）比 GBM 略好。→ **排序依赖汇总方式**，并非稳定优势。
- 纯黑箱 GBM_direct 很差（4.023）——物理基准（Lichtenecker）是必要的。
- 这个结果比之前（按 T 拆分、n=59 单位）更保守，修正了泄漏后 GBM 的优势从 −14.5% 缩小
  到 −7%（且只在均值上）。

## 2. 结论（诚实）

- GBM-on-residual 是**第一个在某个聚合口径上超过最强传统规则**的候选，但：
  - 只在一个口径（56 体系均值）上；
  - dev（36 对）同源编译、new（20 对）也是同一 ThermoML 归档（不同 DOI）；
  - 超参数固定未在多来源上验证；
  → **不能宣称通过 G3**；只能说“用物理基准做残差学习”这条路线值得在独立来源上再检验。

## 3. 修正记录

第一版把 new 的 unit 写成 `doi|pair|T`（把同一 pair 的不同温度拆到不同 fold），
产生泄漏（n=59 单位，GBM 均值 1.489 优于 Looyenga 1.800 被夸大）。已改为
`doi|pair`（与 dev 的 `ik1|ik2` 一致）；本文件与 json 均为修正后结果。


## 4. LODO 更新（2026-12-17）

按 **DOI（来源）** 留一（leave-one-DOI-out，19 个 DOI）重做后：
GBM-on-Licht 残差模型系统等权 MAE **1.952**，差于 Lichtenecker 1.807 与 Looyenga 1.660
—— 之前 LOSO 上的提升（1.544）主要来自同 DOI 体系留在训练中的来源泄漏。
详见 `MIXTURE_ML_LODO_20261217.md`。
