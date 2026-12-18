# OPEN RESEARCH 2.0 预注册：WP2C — 还原轴状态合法性与可判定性（Q1）

- 日期：2026-12-17
- 问题归属：**Q1（孤立分子电子结构性质；还原轴）**
- 数据：Repo B @ `617be6c`（只读），零新计算：
  - `data/processed/w23_redox_dscf_layer.csv`（246 分子 × gas/thf/benzaldehyde/water，
    GFN2-xTB，中性/阳离子/阴离子）
  - `data/processed/w24_2_orca_dft_layer.csv`（28 分子，ORCA r2SCAN-3c gas/SMD(MeCN)，
    中性/阳离子/阴离子，27 个有效）
  - `data/processed/redox_state_legality_registry.csv`（GFN2 984 行 + ORCA 44 行）
  - `probes/w33_bound_state_gate.py`、`probes/w34_legality_registry.py`（定义来源；只读）
- 性质：**对已有冻结数据的预注册确认性审计**。已检查字段定义与少量样本值，未在冻结判据前
  计算本节的聚合检验统计量（非盲法，如实记录）。

## 0. 状态身份与定义（先核对，后判定）

- 电荷/多重度（来自 `w24_2_orca_dft.py`、`w23_redox_dscf.py`）：
  - 中性：charge 0，multiplicity 1；
  - 阳离子：charge +1，multiplicity 2；
  - 阴离子：charge −1，multiplicity 2。
- “束缚”操作定义：
  - `anion_unbound_<medium> = yes` 当且仅当阴离子相位（anion HOMO）> 0.0 eV；
  - `homo_bound = 1` 当且仅当 `anion_unbound = no`。
- 电子亲和能（EA）操作定义：
  - 垂直 dSCF EA = `E(neutral) − E(anion)`，在**中性几何**上单点计算；
  - 无 ZPE/热校正、无绝热弛豫、无弥散基组校正。
- 门禁（与 Repo B W33/W34 一致，但本 WP 独立复算）：
  - `geom_ok` = 阴离子相位状态 `ok`；
  - `homo_bound` = 阴离子 HOMO ≤ 0；
  - `ea_positive` = EA > 0；
  - `legal` = geom_ok AND homo_bound AND ea_positive。
- 介质：GFN2 gas(ε=1)/thf(7.58)/benzaldehyde(18.0)/water(80.4)；
  ORCA gas(1)/SMD acetonitrile(35.688)。

## 1. 假设与判据

### H2C-1（连续介质扩大“合法还原态”集合；GFN2，全 246 分子）

- 指标：每个介质的 `legal` 比例；每个介质的 `EA` 中位数。
- 判据：`legal` 比例随 ε **非减**（gas ≤ thf ≤ benzaldehyde ≤ water）**且** EA 中位数
  随 ε **非减**。
- **H2C-1 PASS** = 两个条件都成立；否则 FAIL。
- 会推翻：若合法比例或 EA 中位数随 ε 下降（例如高介电下反而更多 EA<0）。

### H2C-2（ORCA 层是否有足够的合法还原态以支持还原轴读数）

- 样本：`w24_2` 的 gas 状态（有效配对 ~27；与 22 个 paired registry 分子取交集另报）。
- 判据：**ORCA gas 的 `legal` 数 ≥ 5**（沿用 Repo B 的最小可宣读门槛），
  **且** GFN2 与 ORCA 共同分子上的 `legal` 一致率 ≥ 0.90 且 Cohen κ ≥ 0.60。
- **H2C-2 PASS** = 上述同时成立（即 ORCA 层可支撑还原轴且跨层一致）；
  否则 FAIL（记为“不可判定/拒绝宣读”）。
- 会推翻：若 ORCA 合法子集 ≥5 且跨层一致，则还原轴在 ORCA 层可建立。

### H2C-3（EA 符号与阴离子束缚态是否自洽；GFN2）

- 样本：GFN2 全部 246×4 行。
- 定义：`bound = (anion_unbound == "no")`；`ea_pos = (ea > 0)`。
- 判据：`(bound == ea_pos)` 的行比例 ≥ **0.90**。
- **H2C-3 PASS** = 自洽；FAIL = 同一（层级、介质、分子）下“阴离子 HOMO 未束缚”
  与“EA 为正”同时出现（或反之），说明操作定义/数值不自洽。
- 会推翻：若一致率 ≥0.90，则定义在本层内部自洽。

### H2C-4（弥散基组与波函数稳定性证据；不是数值假设，是证据存在性审计）

- 检查仓库是否已有：阴离子弥散基组对照、波函数稳定性分析（/STAB、二阶稳定化）、
  几何弛豫后的 EA、溶剂化对 EA 的显式评价。
- 若无 → 记录 `MISSING_NOT_COMPUTED`；**不得用别的量替代**，并在最终判定中作为
  “不可判定”的硬缺口。

### H2C-5（描述性：几何失败率）

- 各介质/层级的 `anion_status != ok` 比例；只报告，不作 PASS/FAIL。

## 2. “可靠还原轴”决策规则（先写死）

在给定（层级，介质）下，称还原轴 **可宣读** 当且仅当：

1. `legal` 子集数 ≥ **5**；
2. 与更高层（ORCA）在共同分子上：合法标签一致率 ≥0.90 且 κ≥0.60，且更高层合法数 ≥5；
3. EA 与阴离子束缚状态自洽率 ≥0.90；
4. 弥散基组与波函数稳定性证据已具备。

若有任何一条不满足 → 该（层级，介质）的还原轴 **不可判定**；不得用合法子集的间隙
去“补足”到可判定，也不得把 GFN2 的合法子集当作 ORCA 层的还原轴。

## 3. 本轮不做

- 不启动任何新计算（T6 不启动）。
- 不扩大还原轴样本以追求“合法子集 ≥5”；先解决状态身份与定义域。
- 不改写 H701–H703、OR-P6、Gate 1、T6；不把 GFN2 的 EA/IP 当 Repo A 的 Gibbs 自由能。
