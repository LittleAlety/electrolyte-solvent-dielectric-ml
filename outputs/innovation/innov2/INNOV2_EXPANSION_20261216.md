# INNOVATION-2 扩展：Kirkwood–Fröhlich g_eff 反演 n=18 → n=79（2026-12-16）

## 1. 做了什么

- 用已 sha256 验证的全 ThermoML 归档（11,923 XML），为 247 个 CORE 介电分子提取纯液体
  **密度**与**折射率**记录（`scripts/innovation/extract_archive_density_ri_core.py`）：
  - 有密度 180 个分子；有折射率 151 个；两者都有 **148 个**（本地 242 文档旧提取仅 ~40 个有 n_D）。
- 与 `outputs/b100/dft_descriptors_b100.csv`（DFT 气相偶极矩）按 InChIKey 匹配，
  T 匹配容差 ±5 K，μ≥0.2 D（μ→0 时 g 数学上不可辨识），得到 **n=79** 个中性分子可反演 g_eff。
- 方程与 `scripts/innovation/innov2_g_eff.py` 完全一致（SI Kirkwood–Fröhlich，ε∞=n_D²，
  μ=DFT 气相偶极矩，ρ=匹配温度密度，M=RDKit 分子量）：

  ```
  (ε−ε∞)(2ε+ε∞) / [ε(ε∞+2)²] = N_A ρ μ² g / (9 M ε₀ k T)
  ```

- 脚本：`scripts/innovation/innov2_expand_g_eff.py`
- 输出：`outputs/innovation/innov2/innov2_expanded_g_eff.csv`（79 行，含 HBD/HBA/TPSA/LogP、
  density_T/n_D_T、epsilon_g1_pred）、`innov2_expanded_g_eff.json`。

## 2. 与原 n=18 结果的一致性检查

原 `innov2_polarization.json` 的 `per_molecule`（18 个，按名称匹配）中 14 个出现在扩展集：

- **中位相对差 = 0.14%**（g_eff 几乎完全复现；个别差异来自匹配温度选择不同，
  见 csv 的 `T_K` 与 `density_T_K`/`n_D_T_K`）。
- 说明扩展集的反演实现与原实现一致、没有数值漂移。

## 3. 扩展结果

| 指标 | 值 |
|---|---:|
| n | **79**（原先 18） |
| g_eff 中位 | **1.404** |
| p10 / p90 | 0.715 / 4.293 |
| min / max | 0.306 / 25.05 |
| g>1 / g<1 | 58 / 21 |
| g=1 物理模型 ε 预测 MAE（n=79） | 7.52（bias −6.31） |

按氢键供体分组（RDKit HBD）：
- protic（HBD>0，n=35）：g_eff 中位 **3.224**
- nonprotic（HBD=0，n=44）：g_eff 中位 **1.076**

g_eff 的 Pearson 相关（探索性，n=79）：
| 特征 | r |
|---|---:|
| DFT 气相 μ | −0.392 |
| HBA | +0.322 |
| TPSA | +0.307 |
| LogP | −0.282 |
| HBD | +0.229 |
| n_D | −0.114 |
| 实验 ε | +0.107 |

**观察**：强氢键液体 g_eff 中位明显 >1（>3）；μ 与 g_eff 负相关主要是因为
g_eff 由 ε（由取向 + 电子极化共同决定）除以 μ² 反演——气相 μ 大的分子其反演 g 反而偏小，
提示 "气相 μ vs 液相有效 μ" 的模型误差。该结论仅**探索性**，未做独立验证。

## 4. 跳过的分子与分母

| 原因 | 分子数 |
|---|---:|
| 无 DFT 偶极矩（不在 b100） | 122 |
| μ<0.2 D 不可辨识 | 16 |
| 5 K 内无折射率 | 6 |
| 5 K 内无密度 | 24 |
| **合计可反演** | **79** |

（247 = 79 + 跳过；少数分子可能多重原因，分母以每步首次跳过计。）

## 5. 诚实口径

- g_eff 是**特定局域场模型（Kirkwood–Fröhlich, ε∞=n_D²）+ 气相 DFT μ** 下的**有效关联参数**，
  不是真实微观 Kirkwood 因子。
- 密度/折射率可能来自**不同 DOI / 相差 ≤5 K** 的温度；已在 CSV 中记录 `density_T_K`,
  `n_D_T_K`, `dT`。
- 含 n=79 的氢键/非氢键样本不均衡，相关分析只是探索性。
- 未做 M0/M1/M4 的重新训练（仍引用原 n=18 的 M0/M1/M4）；下一步可用 n=79 重跑并做
  化学家族分组交叉验证。
- 下一步：用 79 个分子重训 M4（预测 log g_eff → 反演 ε），并对 M0/M1 使用统一特征集与
  LOOCV / 分组 CV；对 g_eff 的预测区间做校准检验。
