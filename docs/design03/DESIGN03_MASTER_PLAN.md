# DESIGN-03 MASTER PLAN — Physics-Sufficiency-Guided Reliable Inverse Design of Electrolyte Solvents

- 日期：2026-12-17
- 分支：`design03`（从 `design02` `617be6c` 切出）；`main` 仍 `3f45f34`。
- 基线核验：`design02` 617be6c、`design01.1` 8156ac9、`design01` 6d78bfa；既有测试 19 passed。
- 历史冻结结论保持：G2 FAIL、G5/G6 NOT_ACHIEVED；不覆盖旧门槛。

## 核心科学问题

Q1 小端点误差为何导致大设计误差？Q2 不同体系为何需不同物理信息层级？
Q3 能否在设计前判断任务可靠性？Q4 最少需要多少实验信息？
Q5 能否统一 ε/黏度等多物性？

## 工作包与状态

| 包 | 内容 | 状态 |
|---|---|---|
| 03A | DESIGN-02 独立审计与冻结基线 | **DONE**（审计通过；δ=σ 定义明确；多 seed 复现一致）|
| 03B | 逆向设计误差传播理论（解析灵敏度、两种可靠性、误差矩阵） | **DONE**（一阶传播中位比 0.975，corr 0.833；真实残差比高斯更差）|
| 03C | 物理信息充分性与可设计性（风险预测/选择拒绝） | **DONE**（F_x AUC 0.856；全局 risk 0.631；H301–H304 PARTIAL）|
| 03D | 最小实验需求与选点理论（多策略、RK 稳定性、留一） | **DONE**（固定网格最优；3 点 RK3 过拟合 LOO MAE 均值 0.660（中位 0.107））|
| 03E | Protic 体系非理想机制（过量介电、分类、MD 验证） | **DONE（分析）**：aprotic 过量 0.25 vs protic 3.14 vs water 16.9；无新 MD |
| 03F | ε–黏度联合设计 | **DONE（样本小）**：仅 7 体系 Tier A；联合命中 0.095 |
| 03G | 冻结回顾性盲测 | **DONE（retrospective）**：holdout 4 DOI；0 点 0.60 / 1 点 0.98 |
| 03H | 跨仓库联合预检 | **DONE（预检）**：12 候选身份映射；第一仓库证据未接入 |

## 预注册假设

H301 灵敏度+端点误差决定风险 → PARTIAL
H302 充分性体系依赖 → SUPPORTED（描述性）
H303 设计前风险指标预测失败 → PARTIAL（F_x 0.856；综合分 0.631）
H304 选择性拒绝降低失败率 → PARTIAL（低覆盖提升，0.5 覆盖未达 90%）

## 验收门

见 `DESIGN03_GATE_STATUS.csv`。
