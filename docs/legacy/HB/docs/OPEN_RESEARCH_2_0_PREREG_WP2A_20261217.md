# OPEN RESEARCH 2.0 预注册：WP2A — 电子结构计算层级与量级/排序

- 日期：2026-12-17
- 问题归属：**Q1（孤立分子电子结构性质）**
- 数据：Repo B 在锚点 `617be6c` 的已提交产物（只读）：
  - `data/processed/w21_chemical_space_metadata.csv`（246）
  - `outputs/b700/orca_r2scan3c_descriptors.csv`、`outputs/b700/B701_DFT/production_239/results_sp/jobs/*/job.out`
  - `outputs/b700/B701_DFT/production_239/results_opt/*/job.out`
  - `outputs/b700/B703_full_matrix.csv`
  - `outputs/b100/deliverables/{xtb_descriptors_b100.csv,dft_descriptors_b100.csv}`
  - `data/processed/w24_2_orca_dft_layer.csv`
  - `data/processed/redox_state_legality_registry.csv`
  - Repo A `outputs/physics_completion/open_research/wp_a1_20261217/cross_repo_export.csv`
- 性质：**对已有冻结数据的预注册确认性分析**。已检查数据结构与少量样本值，但未在冻结判据前
  计算本节的聚合检验统计量（非盲法，如实记录）。

## 0. 层级定义

| 记号 | 层级 | 方法/程序 | 几何 |
|---|---|---|---|
| L0 | GFN2-xTB | GFN2-xTB 6.7.1pre | GFN2 优化几何 |
| L1 | B3LYP/def2-SVP | PySCF（历史层） | GFN2 几何 |
| L2 | ORCA r2SCAN-3c SP | ORCA 6.1.1 r2SCAN-3c/def2-mTZVPP | GFN2 几何 |
| L3 | ORCA r2SCAN-3c Opt | ORCA 6.1.1 r2SCAN-3c | ORCA 优化几何 |
| L2w | ORCA r2SCAN-3c 垂直三态 | ORCA 6.1.1 gas/SMD(MeCN)，28 分子 | GFN2 几何 |

- 参考层（“较高层”）在 239 描述符比较中取 **L2**；几何效应用 **L2→L3**；垂直 IP/EA 用
  **L2w**（28 分子，gas/SMD）。
- `orca_r2scan3c_descriptors.csv` 的 `homo_lumo_gap_ev_v7` 实际是 GFN2 gap（处理链缺陷），
  **不**当作 ORCA gap；ORCA 的 HOMO/LUMO/gap 从已提交的 `job.out` 原始轨道块解析
  （零新计算），该解析是本 WP 的复算步骤之一。

## 1. 假设与判据（先写死）

### H2A-1（排序可迁移 vs 绝对量级）

- 样本：CORE239（239 个中性分子），L0 vs L2 同几何（GFN2 几何）。
- 量：HOMO、LUMO、gap、偶极（magnitude）、极化率。
- 指标：Spearman ρ；MdAPE = median(|L0−L2| / |L2|)（排除 |L2| < 0.1 单位的点，若适用）。
- 判据：
  - **H2A-1a**：5 个量中至少 **4 个** Spearman ρ ≥ **0.80**；
  - **H2A-1b**：5 个量中至少 **3 个** MdAPE ≥ **0.10**（绝对量级不可互换）。
  - **H2A-1 = a ∧ b**。
- 会推翻：若多数量 ρ < 0.80（排序也不可迁移），或多数量 MdAPE < 0.10（绝对量级也准确）。

### H2A-2（垂直 IP/EA 的层级迁移）

- 样本：w24_2 中 gas 下 GFN2 与 ORCA 三态均有效的分子（预期 ~27）。
- 量：垂直 IP、垂直 EA（dSCF 总能差，gas）；另有 21 个 gas 实验 IP 锚点（`anchor_ip_eV`，
  `anchor_kind=exp`）。
- 判据：
  - **H2A-2a**：ρ(IP) ≥ **0.80** 且 ρ(EA) ≥ **0.80**；
  - **H2A-2b**：对实验 IP 锚点，MAE(ORCA) < MAE(GFN2)（ORCA 绝对更准）。
  - **H2A-2 = a ∧ b**。
- 会推翻：任一相关系数 < 0.80，或 GFN2 的绝对 IP 不比 ORCA 差。

### H2A-3（电子态合法性是否层级稳健）

- 样本：`redox_state_legality_registry` 中同时有 GFN2 与 ORCA 的相同分子/介质行（预期
  22 分子 × {gas, smd_acetonitrile}）。
- 量：`legal`（0/1），辅以 `homo_bound`、`ea_positive`。
- 判据：**H2A-3** 若 GFN2 与 ORCA 的 `legal` 一致率 ≥ **0.90** 且 Cohen's κ ≥ **0.60**，
  则判定“合法性标签层级稳健（PASS）”；否则 FAIL（层级改变合法性判定）。
- 会推翻：一致率 < 0.90 或 κ < 0.60。

### H2A-4（几何效应 vs 方法效应）

- 样本：CORE239 的 B703 全矩阵（L0、L2、L3 的偶极/极化率；L2/L3 的 HOMO/LUMO/gap
  从原始 job.out 解析）。
- 定义：
  - 方法效应 = L2 − L0（同 GFN2 几何；符号取 L2−L0）；
  - 几何效应 = L3 − L2（同 ORCA 方法；符号取 L3−L2）。
- 判据：**H2A-4** 在偶极、极化率、gap 三个量中，至少 **2 个**的
  median(|几何效应|) < median(|方法效应|) → PASS（几何效应小于方法效应）；否则 FAIL。
- 注：只比较效应大小的中位数；不假定可加/独立（另作描述性分解）。

### H2A-5（描述性，不作 PASS/FAIL）

- Repo A 的绝热 Gibbs `S_f`（wB97X-D4/def2-TZVPD/SMD/AnFreq）与 Repo B 的 ORCA
  r2SCAN-3c/SMD 垂直 IP 在 18 个重叠分子上的排序/差值。两者定义不同（绝热 G vs 垂直
  dSCF），只作定义迁移的描述，不判定“哪一个对”。

## 2. 统计口径

- Spearman ρ：平均秩相关（处理 ties），n 为有效配对数；不做 p 值门槛。
- MAE/MdAPE：逐分子绝对误差；MdAPE 用较高层为分母；分母接近 0 时明确排除并记录。
- 所有统计独立复算（脚本只读 Repo B 产物与原始 job.out，不调用 Repo B 的处理脚本）。

## 3. 会推翻整 WP 的情形

- 若 H2A-1a 与 H2A-2a 均失败：不能说“排序比量级更可迁移”，应改写为“层间既不可数值
  互换、排序也需逐量检验”。
- 若 H2A-3 FAIL：态合法性必须按层级分别报告，不得合并。
- 若 H2A-4 FAIL：几何效应不可忽略，层级比较必须固定几何或显式分层。

## 4. 本轮不做

- 不启动新计算；不把 GFN2 的轨道能/垂直 IP 当作 Repo A 的 Gibbs 自由能。
- 不改写 H701–H703、OR-P6、Gate 1、T6。
- 不把“239 覆盖”当作“代表化学空间”（见 WP1）。
