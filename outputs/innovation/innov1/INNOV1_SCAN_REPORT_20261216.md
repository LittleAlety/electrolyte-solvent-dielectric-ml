# INNOVATION-1 第一轮：全 ThermoML 归档二元/纯液体静态介电扫描（2026-12-16）

## 1. 扫描口径

- 数据源：`data/raw/thermoml_full_dl/Thermoml_full.tgz`（sha256 已验证，11,923 个 XML）。
- 静态介电判定：`ePropName` 同时含 "permittivity" 与 "zero frequency"/"0 frequency"。
- 二元：2 个 Component 的 `PureOrMixtureData`，含 T 与摩尔分数。
- 纯液体：1 个 Component。
- 输出：
  - `outputs/innovation/innov1/termoml_binary_dielectric_candidates.csv` / `_scan.json`
  - `outputs/innovation/innov1/termoml_pure_dielectric_candidates.csv` / `_scan.json`

## 2. 二元混合静态介电

> **修正（2026-12-16）**：初版扫描遗漏了"温度是 ThermoML Constraint 而非 Variable"的
> 文件（ThermoML v2020 格式）。修正后重新扫描的数字如下（旧数字 3,064/43/15 已过时）。

| 指标 | 修正后数值 |
|---|---:|
| 候选数据点 | 3,737 |
| 二元体系 | 85 |
| DOI | 25 |
| 对照开发集 | 36 体系 / 13 DOI / 2,278 点 |
| 相对开发集新增体系 | 49（来自 13 个 DOI） |
| 其中有纯端点、可完整评测的新体系组 | 20 体系 / 23 个 (DOI,pair,T) 组（见 `innov3_new_mixtures`） |
| 离子体系 | 0 行 |

**新独立体系例：10.1021/je9002515**（N-methylacetamide + N,N-dimethylethanamide，
110 点、10 个温度 303.15–393.15 K、x∈[0,1]、每温度含纯端点、ε 24.9–178.5）。
另外新增有端点的体系还包括 glycerol+酰胺、DMSO+醇、水+醇/乙酸/1-甲基咪唑等
（详见 `outputs/innovation/innov3_new_mixtures/NEW_MIXTURE_EXTERNAL_20261216.md`）。

跳过计数：`binary_without_static_eps`=58,157，`binary_without_mole_fraction`=16。

## 3. 纯液体静态介电

| 指标 | 数值 |
|---|---:|
| 候选点 | 1,644 |
| 分子 | 102 |
| DOI | 34 |
| 本地 `dielectric_v04.csv` 对照 | 247 分子 / 61 DOI |
| 相对本地**新增分子** | **1** |
| 相对本地新增 DOI | 0 |
| 全新分子+全新 DOI 的数据点 | 0 |

**含义**：全 ThermoML 归档对纯液体静态介电的覆盖**基本已被本地集吸收**（唯一新增 1 个分子）。
这也说明 CORE239/本地 248 行的主要缺口不在 ThermoML 归档内，需要 OpenAlex/文献表/图数字化等来源。

属性名审计（二元+纯+三元 `ePropName` 变体计数）：
- `1comp: Relative permittivity at zero frequency` 158；`1comp: Relative permittivity at various frequencies` 146
- `2comp: Relative permittivity at various frequencies` 126；`2comp: Relative permittivity at zero frequency` 103
- `3comp: ...` 11
→ 我们只采用 zero-frequency；`various frequencies` 未被采用（属于频变数据，可另作色散分析）。

## 4. 新独立体系上的混合规则检验（追加检验，非原预注册外部集）

在全归档新发现的 `10.1021/je9002515` 体系中，取密度数据同时存在的 3 个温度
（303.15/313.15/323.15 K，33 点）；纯组分摩尔体积来自 `data/density_v01.csv`
（同温度密度，匹配 <0.6 K）。

| 规则 | MAE |
|---|---:|
| **Lichtenecker** | **0.527** |
| Looyenga (α=1/3) | 4.830 |
| power04 | 5.753 |
| Clausius–Mossotti | 11.299 |
| 体积分数线性 | 14.020 |
| 摩尔分数线性 | 17.763 |

- 该强氢键、高 ε 对比体系上 **Lichtenecker 明显最好**，开发集选出的 Looyenga 反而差 9 倍。
- 这进一步说明 INNOV3 开发集上的 Looyenga 优势**不能跨体系/跨家族迁移**；
  模型选择必须依赖体系级独立检验，不能只看开发集平均。
- 限制：单一体系、单一 DOI、3 个温度；不能作为统计结论。

## 5. 对目标覆盖度的诚实评估（INNOVATION-1 目标：≥30 新分子、≥10 新混合体系）

- 新增纯液体分子：**1**（目标 30）
- 新增可直接建模的独立混合体系：**1**（目标 10），另有 6 个缺纯端点/仅稀溶液的候选体系
- 结论：仅靠全 ThermoML 归档**远不能达到目标**；必须转向 OpenAlex 文献、NIST TRC 网页、
  图表数字化或人工整理的其他来源。现有全归档扫描已完成、可复现，后续不必重复。

## 6. 下一步

1. 用文献检索（OpenAlex/Crossref）+ 开放 PDF/补充材料获取新的二元介电数据（先登记 DOI、
   所需表/图、物理量、获取状态）。
2. 为 `10.1021/acs.jced.5b00369`（苯/四氯化碳+硝基甲烷，稀溶液）与 `je600515j`
   （胺+水）寻找同源或独立纯组分 ε/密度，判断能否补齐端点后纳入。
3. 在更多独立体系上复核 Lichtenecker vs Looyenga 的适用域（如按 ε 对比度、氢键类型分层）。
