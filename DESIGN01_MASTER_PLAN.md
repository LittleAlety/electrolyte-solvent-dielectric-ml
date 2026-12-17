# DESIGN-01 MASTER PLAN — Reliable Inverse Design of Solvent Mixtures under Limited Physical Information

- 仓库：`electrolyte-solvent-dielectric-ml`；分支 `design01`（从 `main` 的 `3f45f34` 切出）
- 基线核验（2026-12-17）：`main` HEAD `3f45f34` 已推送且与 `origin/main` 一致；
  `d005557` 是 `HEAD` 的祖先；HPC 队列为空；历史 v7.7 / INNOVATION-0…6 的冻结结论保持不变
  （G2 FAIL、G5/G6 NOT_ACHIEVED，不改写门槛）。
- 目标：针对指定介电响应（及可用时的黏度）约束，推荐实际溶剂组合与组成范围，
  并给出独立验证的设计案例。

## 0. 停止的低收益路线（本轮起不再做）

1. 无明确物理依据的 DFT 特征扩展；
2. 以全面超越 CRAFT-ε 为唯一目标；
3. 基于 g_eff 单独预测的盲目模型调参；
4. 无明确机制价值的大规模 MD；
5. 用扩大候选分子数量替代独立验证。

## 1. 工作包

| 编号 | 内容 | 产出 |
|---|---|---|
| D01-A | CRAFT-ε 训练清单（Zenodo 23485588，chcl3 列 1393 + acetone 列 1410）、Bouteloup–Mathieu 2019 追溯（RSC 全文 403，仅摘要/ESI 线索）、CRAFT/NBS514/COMBAT/CORE239/benchmark v2 身份重叠审计（A/B/C 三类） | `TRAINING_OVERLAP_AUDIT.md` |
| D01-A2 | 冻结已有混合数据为开发用途；从 ThermoML 全归档取**从未用于模型选择的新 DOI** 建立独立混合测试集（无水中性为主，水/质子分层） | `INVERSE_DESIGN_BENCHMARK.csv` |
| D01-B | 三个信息条件 S0/S1/S2；CRAFT/M0 端点 + 线性/Lichtenecker/Looyenga/CM/Jouyban–Acree/Redlich–Kister；端点误差 vs 混合修正误差分解 | `ENDPOINT_ERROR_DECOMPOSITION.md` |
| D01-C | 设计任务冻结（温度、目标 ε 区间、可允许组成、预算）+ 设计指标（命中率、偏差、约束违反、区间覆盖、有效覆盖率、实验成本） | 任务表 + 评估脚本 |
| D01-D | 有限实验信息设计：0/1/3 点；等间隔/中心/最大分歧/设计误差策略；严格隔离目标标签 | `EXPERIMENT_ACQUISITION_STUDY.md` |
| D01-E | 实际溶剂设计（碳酸酯/羧酸酯/醚/腈等），盲测组成设计；无合格候选不凑数 | `BLIND_DESIGN_RESULTS.csv`、`VALIDATED_DESIGN_CASES.md` |
| D01-F | MD 资源控制：仅分析已有 2 ns methanol 等；只有能改变设计判断时才追加计算 | 分析写入完成报告 |

## 2. 验收门槛（测试集解封前冻结）

- 主要指标：在**相同覆盖率与信息预算**下，新方法相对最强公平设计基线的
  **目标命中率**或**设计损失**改善；独立体系（pair）与原始来源（DOI）为主要统计单位；
  按 DOI/pair 分组 bootstrap 报告 95% CI。
- 若独立体系/来源样本不足，则只输出**限定范围的案例结果**，不宣称建立普适方法。

## 3. 已知边界

- CRAFT-ε 训练清单已取得（1393 液体），因此“是否训练重叠”可判定（A/B）；
  但 A/B 只覆盖 CRAFT-ε，不覆盖其他文献模型。
- 独立混合测试集来自同一 ThermoML 归档的新 DOI（未用于模型选择），不是新实验。
- 混合黏度数据在本归档中缺失 → 黏度约束标 `NOT_TESTABLE`，不得伪装为已验证。
- 已知溶剂/公开配方不是原创材料发现；无盐混合物设计 ≠ 电池性能验证。

## 4. 执行状态（随进展更新）

见 `DESIGN01_COMPLETION_REPORT.md`。
