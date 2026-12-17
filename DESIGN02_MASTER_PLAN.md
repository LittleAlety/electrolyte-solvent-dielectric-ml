# DESIGN-02 MASTER PLAN — from prediction accuracy to design precision, target acquisition, multi-property

- 日期：2026-12-17
- 分支：`design02`（从 `design01.1` `8156ac9` 切出）；`main` 仍为 `3f45f34`。
- 基线核验：`design01.1` 已推送（`8156ac9`）；`design01` 为 `6d78bfa`；历史冻结结论不变
  （G2 FAIL、G5/G6 NOT_ACHIEVED）。

## 工作包

| 编号 | 内容 | 状态 |
|---|---|---|
| DESIGN-02A | 纯组分预测精度 vs 组成设计可靠性：端点误差 δ → 设计命中率曲线与所需精度阈值 | **DONE** → `DESIGN02A_PRECISION_REQUIREMENT.md` |
| DESIGN-02B | 真正面向指定目标的实验选点方法（P1 固定 vs P5 目标锚定 vs P6 目标+两侧） | **DONE（负结果）** → `DESIGN02B_TARGET_ACQUISITION.md` |
| DESIGN-02C | 多物性（ε + 黏度）设计：全归档二元黏度扫描 + 同 DOI/pair/T/x 交集 | **DONE** → `DESIGN02C_MULTIPROPERTY.md` |
| DESIGN-02D | 冻结实际候选组成 + 独立验证方案 | **DONE（组成候选，无新实验）** → `design02d_candidates.csv` |

## 关键结果摘要

1. **DESIGN-02A**：无水中性体系上，端点误差 δ ≤ ~0.5–1.0 才能保持 80% 命中（δ=0 命中 0.99）；
   protic 体系即使 δ=0 命中也只有 0.57（混合规则不足）。当前 M0 端点 MAE 6–9、CRAFT ~4.8
   都远高于阈值。
2. **DESIGN-02B**：目标锚定选点（P5/P6）在 1 点（0.881 vs 0.934）与 3 点（0.934 vs 0.999）
   都不如固定等间隔策略 → 负结果。
3. **DESIGN-02C**：全归档二元黏度扫描得 111,664 行/2,114 对/786 DOI；与介电独立测试集
   同 DOI/pair/T/x 交集仅 **7 体系/49 点**。多物性设计 21 任务：ε 命中 0.571、黏度 0.095、
   两者同时 0.095 → 瓶颈转向黏度。
4. **DESIGN-02D**：冻结 13 个 aprotic 体系、4 个 ε 目标的候选组成（90 个候选），
   给出 x_rec、预测 ε、规则间 x 散布、区间与所需实验；黏度 NOT_TESTABLE（除 7 体系）。

## 诚实边界

- 无新实验；所有"盲测"来自未用于模型选择的 DOI 的实测曲线；
- 黏度同时可得体系仅 7 个；混合黏度模型（log-linear）在该 7 体系上误差大；
- 所有对象为已知溶剂；无盐混合物 ≠ 电解液性能；
- CRAFT 端点在这些分子上 MAE ~4.8（训练重叠但误差仍大）→ 端点精度是设计瓶颈。
