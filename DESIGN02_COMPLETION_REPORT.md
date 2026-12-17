# DESIGN-02 COMPLETION REPORT

- 日期：2026-12-17；分支 `design02`（从 `design01.1` `8156ac9` 切出）。

## 1. 工作包与产物

| 工作包 | 产物 | 状态 |
|---|---|---|
| DESIGN-02A 设计精度要求 | `DESIGN02A_PRECISION_REQUIREMENT.md`、`outputs/design02/{design_precision_requirement.*, design_tolerance_by_group.csv}` | DONE |
| DESIGN-02B 目标导向获取 | `DESIGN02B_TARGET_ACQUISITION.md`、`outputs/design02/{design02b_acquisition_*, target_acquisition.py}` | DONE（负结果）|
| DESIGN-02C 多物性设计 | `DESIGN02C_MULTIPROPERTY.md`、`outputs/design02/{binary_viscosity_candidates.csv, binary_viscosity_scan.json, multiproperty_design.json, multiproperty_systems.csv}` | DONE（样本小）|
| DESIGN-02D 冻结候选 | `outputs/design02/{design02d_candidates.csv, design02d_candidates.json}` | DONE（无新实验）|

## 2. 关键数字

- **02A**：aprotic δ=0 命中 0.991（Looyenga）；80% 命中需 δ≈0.77–1.08（Lichtenecker/Looyenga），
  90% 需 δ≈0.48–0.71；protic 在 δ=0 只有 0.57 → 混合规则不足。当前 M0 端点 MAE 6–9、
  CRAFT ~4.8 均远高于阈值。
- **02B**：1 点 P1 0.934 vs P5 0.881；3 点 P1 0.999 vs P5/P6 0.934 → 目标锚定**不如**固定网格。
- **02C**：全归档二元黏度 111,664 行/2,114 对/786 DOI；与介电独立测试集同 DOI/pair/T/x
  交集仅 **7 体系/49 点**；多物性任务 21 个：ε 命中 0.571、黏度 0.095、同时 0.095。
- **02D**：13 个 aprotic 体系 × 4 个 ε 目标 = **90 个候选组成**（目标 3/5/8/10 分别 37/37/13/3 个）（x_rec Looyenga 等），
  规则间 x 散布均值 0.12；全部为已知溶剂、S1 实验端点、无新实验。

## 3. 验收对照

| 目标 | 结果 |
|---|---|
| 纯组分精度 vs 设计可靠性定量关系 | **DONE**（δ→命中曲线与 80/90% 阈值）|
| 目标导向实验选点 | **DONE（负结果）**：未超过固定等间隔 |
| 多物性（ε+黏度）设计 | **PARTIAL**：仅 7 体系可评；瓶颈转向黏度 |
| 冻结实际候选 | **DONE（组成候选）**，无新实验验证 |

## 4. 诚实边界

- 无新实验；盲测为独立 DOI 留出曲线；
- 黏度模型（log-linear 端点）在 7 体系上表现差；黏度样本仅 7 体系；
- 所有对象为已知溶剂；无盐混合物 ≠ 电解液性能；
- 3 点 RK 对 3 系数有过拟合风险；目标区间由实测曲线构造。
