# 化学家族分层分析 + Morgan 指纹模型对照（2026-12-16）

脚本：`scripts/innovation/family_analysis.py`；
输出：`outputs/innovation/innov1/family_analysis.json`、`family_analysis_predictions.csv`。

## 1. 家族分类（单优先级 SMARTS）

amide → phosphate → sulfone → sulfite → sulfoxide → carbonate → carboxylic_acid →
ester → ketone → aldehyde → nitrile → nitro → alcohol → ether → halide → disulfide →
aromatic → 其他为 alkane。每个分子归入首个匹配家族（多官能团会被归到优先级最高者）。

## 2. n=79 训练集：家族覆盖与 LOOCV MAE

| 家族 | n | M0 结构 | M1 +DFT | M4 预测 g |
|---|---:|---:|---:|---:|
| alcohol | 27 | 13.37 | 11.77 | 12.63 |
| halide | 11 | 6.59 | 7.56 | 1.56 |
| ester | 9 | 9.82 | 6.58 | 3.60 |
| ketone | 7 | 11.32 | 6.23 | 6.21 |
| ether | 7 | 4.94 | 6.54 | 1.97 |
| alkane | 5 | 10.60 | 14.26 | 2.29 |
| aromatic | 4 | 7.05 | 5.07 | 3.93 |
| carboxylic_acid | 4 | 22.75 | 16.03 | 12.74 |
| nitrile | 3 | 11.64 | 13.21 | 7.55 |
| carbonate | 2 | 14.58 | 3.84 | 0.71 |

训练集**没有** nitro、amide、sulfone、sulfite、disulfide、aldehyde、phosphate 家族；
alcohol 占 27/79。

## 3. 外部 NBS514 73 分子：按家族与覆盖度

| 家族 | n | M0 MAE | 训练集有该家族？ |
|---|---:|---:|---|
| halide | 46 | 5.27 | 是 |
| nitro | 15 | 13.57 | **否** |
| aldehyde | 4 | 10.44 | **否** |
| ether | 4 | 5.95 | 是 |
| ester | 2 | 4.13 | 是 |
| alcohol | 1 | 5.78 | 是 |
| nitrile | 1 | **92.54**（HCN）| 是 |

- 家族在训练集中：n=54 → MAE **6.90**
- 家族未见：n=19 → MAE **12.91**（约 1.9 倍）

## 4. COMBAT 8 个新分子：按家族

| 家族 | n | M0 MAE | 训练集有？ |
|---|---:|---:|---|
| ether | 2 | 10.66 | 是 |
| sulfone | 3 | 17.65 | **否** |
| sulfite | 1 | 22.09 | **否** |
| amide | 1 | 14.17 | **否** |
| disulfide | 1 | 28.85 | **否** |

- 家族在训练集：n=2 → MAE 10.66；未见家族：n=6 → MAE 19.67。

## 5. Morgan 指纹 ridge 对照（ECFP4 2048 计数 + T/100，dual ridge）

| α | n=79 LOOCV MAE | NBS514 73 MAE | COMBAT 8 MAE | 全 56 COMBAT 负预测 |
|---|---:|---:|---:|---:|
| 10 | **7.68** | 9.74 | 20.26 | 8 |
| 50 | 7.98 | 9.80 | 16.54 | 3 |
| 200 | 9.03 | 10.01 | 14.87 | 0 |

对照 M0（10 个 RDKit 描述符）：LOOCV 11.04、NBS514 8.46、COMBAT 8 17.42、全 56 中 17 个负预测。

- 指纹模型显著改善**同分布 LOOCV**（7.68 vs 11.04），但**外测试未改善**
  （NBS514 9.74 vs 8.46；COMBAT 8 16.5 vs 17.4）。
- 提高 α 可消除负预测（α=200 全 0 负），但代价是 LOOCV 与外测的平衡。
- 结论：**同分布 CV 提升不能迁移到外部**；域外问题主要由化学家族/结构覆盖缺失造成，
  单纯换分子表示不能解决。

## 6. 诚实边界

- 家族分类是启发式单标签，可能忽略多官能团结构（如酰胺/酯/硫化合物）；
- n=79 LOOCV、外部 73/8 统计功效低；家族样本量很小（多数 <10）；
- 外测 COMBAT 的 De 来自二级编译且有 NMA/ACN 冲突（见 COMBAT 报告）；
- 未做分组交叉验证（leave-one-family-out）作为主训练评估——下一步可做。
