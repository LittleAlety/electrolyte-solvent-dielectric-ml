# DATA PROVENANCE REPORT — REPO B 创新计划（2026-12-16，round 6）

本报告记录截至本轮所有被使用的数据资产：路径、规模、来源、选择口径、独立性状态与已知问题。
所有行数/分子数均来自仓内文件；可由脚本重算。

## 1. 数据资产表

| 资产 | 路径 | 规模 | 来源 | 独立性/口径 | 使用 |
|---|---|---|---:|---|---|
| CORE 静态介电 | `data/dielectric_v04.csv` | 248 行 / 247 分子 / 61 DOI | 多源汇编（ThermoML 等），零频纯组分实验 | 冻结版本（v04），member 不作改动 | INNOV2、INNOV5 |
| 全 ThermoML 归档 | `data/raw/thermoml_full_dl/Thermoml_full.tgz` | 189,433,115 B；11,923 XML | NIST ThermoML 全归档；sha256 `231161b5e443dc1ae0e5da8429d86a88474cb722016e5b790817bb31c58d7ec2` | 下载并校验（B771） | INNOV1/INNOV2 扫描 |
| 全归档密度/折射率（CORE 分子） | `outputs/innovation/innov2/archive_density_ri_records.csv` | 59,735 条；覆盖 247 中 180 密度 / 151 折射率 / 148 两者 | 全归档单组分，纯液体 | 匹配容差 ≤5 K；未逐值人工复核 | INNOV2 |
| 全归档纯液体静态 ε 扫描 | `outputs/innovation/innov1/termoml_pure_dielectric_candidates.csv` | 1,644 点 / 102 分子 / 34 DOI | 全归档 zero-frequency | 相对 `dielectric_v04` 仅新增 1 分子 | INNOV1 |
| 全归档二元混合静态 ε 扫描（2026-12-16 修正）| `outputs/innovation/innov1/termoml_binary_dielectric_candidates.csv` | **3,737 点 / 85 体系 / 25 DOI**（修正前 3,064/43/15）| 全归档（2 组分，摩尔分数；含 Constraint 温度/组成）| 相对开发集新增 49 体系/13 DOI；20 个新体系有同 T 双端点（23 组）可完整评测 | INNOV1/3 |
| 二元混合开发集 | `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | 2,278 点 / 36 体系 / 13 DOI | ThermoML 子集，纯组分同 DOI/T 匹配 | 开发集（LOBO/LODO/LOMO） | INNOV3 |
| 冻结外部混合集 | `outputs/b752_mixture/independent_mixture_points.csv` | 55 点 / 5 体系 / 1 DOI | DOI 10.1021/acs.jced.8b00755 | 独立 DOI、298.15 K、全 PROTIC | INNOV3 外部 |
| 新独立混合体系 je9002515 | 全归档扫描输出 + `je9002515_new_mixture_eval.csv` | 110 点/10 T；评测 33 点/3 T | DOI 10.1021/je9002515（NMA+DMAc） | 新 DOI；纯端点同 DOI；密度取本地 density_v01 | INNOV1/3 post-hoc |
| NBS Circ. 514 结构候选 | `data/processed/nbs514_structure_candidates.csv`（原扫描 `data/interim/nbs514_organic_part1-4.csv`，636 行/626 化合物） | 215 结构解析；121 与 CORE 重叠；73 新静态；21 新频变 | NBS Circ. 514（doi:10.6028/nbs.circ.514），PubChem/CACTUS 名称解析 | compilation-disjoint；主来源独立性未核实；化学排除标签保留 | INNOV1/5 |
| 外部基准 v2（188 新分子）| `outputs/innovation/innov1/nbs514_open_benchmark_v2.csv` | 188 分子（167 NBS514 expansion + 10 PubChem + 7 open_data_1 + 4 open_data_2）；T 289–303 K；ε 1.89–181 | `data/raw/nbs514_expansion/`、`data/raw/open_data_eps{,2}/`、`data/raw/pubchem_eps/`（W17 既有提取，含 URL/license/sha 字段）| 与 CORE、v1 均不重叠；167 与 v1 同编译；21 为开放文献/PubChem，本轮未重核原始 PDF；静态（freq NaN/0）| INNOV1（V8） |
| 密度主表 | `data/density_v01.csv` | 182,155 行 | ThermoML 子集 | 用于 je9002515 的 molar volume（≤0.6 K 匹配） | INNOV1 |
| B100 DFT 描述符 | `outputs/b100/dft_descriptors_b100.csv` | 235 行（status=OK）；125 与 dielectric_v04 重叠 | ORCA / DFT，气相偶极矩、HOMO-LUMO gap 等 | 结构来源与 CORE 对齐；μ 是气相单构象值 | INNOV2/5 |
| INNOV2 扩展 g_eff 集 | `outputs/innovation/innov2/innov2_expanded_g_eff.csv` | 79 分子 | 上五项交集（ε、T、μ、ρ、n_D） | μ≥0.2 D；T 匹配 ≤5 K；LOOCV | INNOV2/5 |
| 混合物物性支持数据 | `data/dielectric_v04.csv`, `density_v01.csv`, `viscosity_v02.csv` 等 | — | ThermoML/本地 | 作为辅助信息，未进入本轮预测特征（按协议） | — |

## 2. 关键筛选与口径

- **静态介电**：只说 `ePropName` 含 "permittivity" 且 "zero frequency"/"0 frequency"；
  `various frequencies` 全部排除。
- **二元组成**：只取摩尔分数（mole fraction）；质量/体积分数体系跳过；x 取值来自
  ThermoML `Variable`→`nOrgNum` 对应。
- **全归档去重/新增**：以 InChIKey 对（无序）与 DOI 判断，与开发集（36 体系/13 DOI）比较。
- **NBS514 frequency-dependent**：`frequency_note` 存在（3.6–5×10⁸ cycles/s）→ 视为频变，
  不进入静态基准。
- **NBS514 chemistry exclusion flags**（aliphatic halogen 49、nitro 15、aldehyde 4 等）：
  是"不适合做电解液候选"的化学筛选标签，不是介电测量无效；在基准中作为字段保留。
- **g_eff**：ε∞=n_D²；ρ、n_D 与 ε 同 T 匹配（≤5 K）；μ=DFT 气相偶极矩；
  μ<0.2 D 剔除（μ→0 数学上不可辨识）；n=79。原 n=18 的子集与之一致（14/18，中位相对差 0.14%）。

## 3. 独立性与局限性

1. **全归档与本地高度重叠**：纯液体静态 ε 仅新增 1 分子；NBS514 与 CORE 重叠 121 个
   分子（r=0.99995 → CORE 已吸收该编译）。**新数据只能靠新文献/图表**。
2. **73 个新 NBS514 分子**：compilation-disjoint，但全部带化学排除标签；主来源独立性未核实。
3. **混合数据外部性**：冻结外部只有 1 DOI/5 体系/1 温度/全 PROTIC；新 je9002515 为 post-hoc
   发现（非预注册）。
4. **温度/来源拼接**：多来源匹配（密度、折射率、ε）可能在 ≤5 K 差异内混合；
   已记录 T 与差值列。
5. **无原始扫描复核**：NBS514 数值转录来自既有处理流程（`data/processed`），本轮未重新 OCR；
   `frequency_dependent` 与 `frequency_note` 是既有标记。

## 3b. COMBAT 资产（本轮新增）

| 资产 | 路径 | 规模 | 来源 | 独立性/口径 | 使用 |
|---|---|---|---:|---|---|
| COMBAT 溶剂表 | `data/external_raw/combat/data.csv` | 56 溶剂、52 列（De=相对介电常数、DeT=°C、Density、Viscosity、FlashPoint、MeltingPoint、BoilingPoint、Refraction 等） | COMBAT 二级编译 | 29 个有 De；21 个在 dielectric_v04、**8 个新分子**（DPS、EMS、DMI、DMT、EEE、DMS、MTBE、DMDS）；与 CORE 有 2 个冲突值（NMA、ACN）| INNOV1 外部检验（V7）|
| COMBAT M0 预测 | `outputs/innovation/innov1/combat_m0_predictions.csv` | 56 行 | 同上 + M0(n=79) | 6/8 新分子缺 DeT → 假定 298.15 K；全 56 中 17 个负预测（非物理）| INNOV1/5 |

## 4. 未使用/未核实的资产

- `data/external/chodera_2015_data_dielectric.csv`（246 行）、`data/external/qm9_dataset.csv`
  （133,886 行）等尚未纳入本轮。
- CRAFT-ε 代码在 `data/external_raw/craft_epsilon/`，缺构象记录 → NOT RUN。

## 5. 复现

对应脚本见 `scripts/innovation/` 与 `scripts/innov3_mixture/`；
测试见 `tests/test_innov*.py`；所有 JSON/CSV 由脚本直接生成。
