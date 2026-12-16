# INNOVATION-3：混合规则 GBM 残差修正的 **LODO（留一 DOI/来源）** 检验 — 修正

## 1. 为什么做 LODO

此前 `mixture_ml_lobo.py` 得到：GBM 在 Lichtenecker 残差上做修正，56 体系 LOO-system
MAE 1.544，好于最佳经典规则 Looyenga 1.660。但其中的"留一体系"只留出一对分子体系，
**同一 DOI 的其它体系仍在训练集中**（例如 10.1021/acs.jced.8b00755 一个有 9 个体系），
可能造成来源泄漏（同一批实验/同一实验组的相似数据）。

本检验按 **DOI** 分组：每次留出该 DOI 的全部体系，训练在其余 DOI 上。
（脚本：`scripts/innovation/mixture_ml_lodo.py`；输出：`outputs/innovation/innov3_new_mixtures/mixture_ml_lodo.json`。）

## 2. 结果（19 个 DOI，56 个体系，2,572 点）

| 模型 | LODO 体系等权 MAE（均值）| 中位 |
|---|---:|---:|
| **Looyenga** | **1.660** | **0.529** |
| Lichtenecker | 1.807 | 0.789 |
| 摩尔线性 | 2.026 | 1.047 |
| GBM_on_Licht_residual | 1.952 | 1.218 |
| GBM_direct | 5.658 | 2.254 |

- 之前的 LOSO 改善（1.544 vs 1.660）在**留一 DOI** 后消失：GBM 残差模型 1.952 >
  Lichtenecker 1.807 > Looyenga 1.660，甚至差于最简单的 Lichtenecker。
- GBM_direct 更糟（5.66）。
- 说明：**LOSO 的"提升"主要是来源泄漏**（同 DOI 体系留在训练里）；严格来源分组后，
  经典规则仍然最好，ML 残差修正没有可靠优势。

## 3. 与其它结果的一致性

- 这与单分子模型的 LODO 结果一致（另一会话：M0 11→18.8、M1 9.5→24.2、M4 7.0→8.2，
  DFT 特征增益不跨来源迁移）。
- 与 INNOV3 外部结论一致：没有跨体系的统一最优混合规则；模型选择高度依赖体系/来源。

## 4. 诚实边界

- 19 个 DOI 划分不平衡（有的 DOI 1–2 个体系），LODO MAE 的方差较大；未做 bootstrap CI。
- 全部来自同一 ThermoML 归档（不同 DOI），不是独立实验。
- 结论仅对这批 56 体系及上述特征/模型成立；更丰富特征或正则化可能改变量级，但不改变
  "LOSO 改善在 LODO 下消失"这一泄漏诊断。
