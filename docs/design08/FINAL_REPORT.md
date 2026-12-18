# CROSS-REPO 1.1B + DESIGN-08 — FINAL REPORT

- Date: 2026-12-18T08:35:08Z. B branch `research/cross-repo-1.1b` (base `f1fe6965742da0890543c9cf12448c92df81e88e`), design08 commit merged; A v1.0 release `23149a307be304539b5921cf008c8077bfa94a62` manifest `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`; A 1A末端 `619844a`; A 2.4 `8346572` (not in v1.0); A v1.1 increment absent -> BLOCKED_INPUT. No new blind/prospective data.

## 真实例子（普通中文）

历史 D06/D07 的 1,104 个逆向设计任务，都有纯端点和一次中点测量；模型先推荐一个组成，再看该组成的实测介电是否在目标 ±1 内。我们试图用可见信息（端点、体积比、温度、目标位置、已知网格、中点残差）学一个条件误差界，只有当误差界不超过 1 才“放行”。结果 B09 条件界只在 3 个任务放行，其中 2 个实际失败；全局常数界一个也不敢放行。因此“看起来能估误差”不等于“能在看答案前可靠放行”。

## 五行表：Q1–Q5

| 问题 | 已知 | 何时足够 | 何时失效 | 能否事前判断 | 还缺什么 |
|---|---|---|---|---|---|
| Q1 廉价→目标排序/状态身份 | A 状态/排序审计；A v1.0 契约导入通过；NMA/Li/池限制明确 | 合法状态/上下文下的排序问题 | 非法 Li、NMA、未验证 2.4、簇<10 | 部分，仅带不确定性与合法性 | 新来源、A v1.1、前瞻 |
| Q2 mean shift 与 dispersion / 排序稳定 | A 历史 18 点审计 dispersion 主导；非独立 | B09/边界可计算 | 共享分子、有限样本、2.4/新对未测 | 否 | 独立样本、配对簇功效 |
| Q3 微观→宏观预测增益 | A v1.0 core：纯 ε 主面板 +19.6/18.3% CI 排除 0；覆盖 +3.74%；η/混合物 null；固定 P0 分解 ΔP4 -1.539 / rest +0.612 | 主面板 ε 且 17 core 齐、同训练样本、同折 | 覆盖/η/混合/家族；换训练总体（P0 vs P4）使 P4 符号翻转；source+identity 图 98.1% 巨分量 -> CR-H1 NOT_ESTIMABLE | 部分，仅可见特征条件性 | A v1.1/2.4、独立盲源、前瞻 |
| Q4 学习模型能否看答案前识别失效 | H801：放行 3/1104、失败 2/3、diff 0.09pp CI [0,0.32pp]、H801 FAIL；零失败用 CP 上界，不用全零 bootstrap | 仅当有限样本 90% 条件界≤τ 且校准簇足够 | 保守 q90+尺度模型导致几乎全弃权；簇交换性不可信；基线零放行 | 只可条件性校准；无保证 | 新数据、更大校准簇、不同风险模型、A v1.1 |
| Q5 可靠决策所需信息与费用 | Lipschitz 包络/见证/LP 排序/采集理论成立；b=0 无锚点无界；中点极小极大半径 L/(12√3)（经典几何） | 有可追溯 L/幅度/噪声界与相容观测 | 新体系 L 未测；成本未测；H803 未前瞻测试 | 部分（给 L_crit/边界，不给实际保证） | 实测 L/误差分布、前瞻成本实验 |

## 三个命题分开

1. **有预测增益**：纯 ε 主面板 A v1.0 core/w21 neutral 有方向性增益（+19.6/18.3%，CI 排除 0），但覆盖仅 3.74%、η 与混合物 null、换训练总体翻转、source+identity 主拆分 NOT_ESTIMABLE；**不是普适增益，不是独立验证**。
2. **达到任务精度**：H801 任务条件误差界几乎不放行（0.27%），放行中 2/3 失败；**未达到可可靠放行的任务精度**。
3. **足以保证决定**：Lipschitz/幅度/误差假设下可给数学保证/双见证；但 L 不是从有限噪声曲线测得的，H801 只是经验校准；**不把理论保证外推为实际保证**。

## 1.1B 关键结果

- 面板：eps P0=210, P1=106 (17 core 齐，不依赖 Li/W21/A6), P2=210, P3=148, P4=87；eta P0=166, P1=114, P2=116, P3=92, P4=58；P1并非预设 123；源+身份联合图 eps P0 10 分量/巨 192、P1 3 分量/巨 104（98.1%），故 CR-H1 **NOT_ESTIMABLE**。
- 分解：固定 P0 OOF（eps）MAE 7.461→7.182，ΔP0 -0.279；ΔP4 -1.539；Δrest +0.612；closure residual 0；P4-specific 重训 Δ=-0.552；用 P0 训练在 P4 测试 Δ=+0.004（符号翻转）；η ΔP0 +0.005（null）。CR113 缺 core 回退 B0，fallback 增量严格为 0（104 行回退）；CR112 训练总体切换见上。
- 17 core 块（eps P1 n=106）：dipole add Δ -2.013 CI [-2.229,-0.542]；polarizability -0.019 CI 跨 0；frontier +0.101 CI [0.002,0.988]；gap +0.075 跨 0；all core17 -1.723 CI [-1.933,-0.273]；eta 全弱；gap− (lumo−homo) 最大差 1.8e-15（精确线性冗余）；GFN2→+ORCA SP Δ -1.401 CI [-1.593,-0.066]，但实际成本未记录；模型敏感性中 Ridge/ElasticNet/PLS/GP 改善，KRR/ExtraTrees 不改善；未按冠军挑选。
- source robustness：eps DOI-grouped Δ -0.382 CI [-1.021,1.726] 跨 0；scaffold -0.193 CI [-0.990,0.671]；family 跨 0；source_quality -1.205 CI [-2.437,-0.771] 但有效簇 3.4；eta 多跨 0；不以 scaffold CI 冒充跨 DOI 验证。
- 1B-contract/sentinel：A v1.0 导入验证通过；v1.1 increment 7 个文件均缺 -> BLOCKED_INPUT；10 个合成破坏/sentinel 通过（NMA/Li/伪零/target/方法几何/重复 KEEP 等）；A_RECEIPT 2.4 明确不包含；A main 2.4 与 1A 两线已核对。
- H801：见上；H801 数据/H801_results.json、H801_predictions.csv；H802-H805：H802 描述性、H803 未测、H804 阻塞、H805 描述性。
- 理论/CLI：16 theory checks pass；同观测反证决策、包络收缩、中点极小极大、L/(12√3)、LP 排序极端见证、采集网格、b=0 无界、假设冲突、端点保守外推、交换对称、无 target 入 API；`boundary_cli.py` 六类 demo；6 图。
- 测试：design08 **10 passed**；cross_repo_v1_1 **7 passed**；cross_repo_v1（1B 回归）**11 passed**；D05 29/1 fail、D06 10/1 fail、D06.1 6/0、D07 9/1 fail（行尾 checkout，预存）；D04 无测试目录；full historical root suite 未全跑。
- 未执行/阻塞：A v1.1 增量、A 2.4 特征纳入、H804、H803 前瞻、新未接触来源、湿实验；L 实测；成本核算；完整 root suite。

## 提交与回执

- B 1.1B branch `research/cross-repo-1.1b`；design08 branch `design08`（已合并入 1.1B 并把 math/H801 docs 作为锁定输入）；A v1.0 23149a3/manifest 6fde87c3；A 1A末端 619844a；A 2.4 8346572。最终 B/remote SHA 在交付说明报告（提交后另报，避免自引用）。
- 文件：docs/cross_repo_v1_1/{CR_PREREGISTRATION.md,PANEL_MANIFEST.csv,OVERLAP.csv,IDENTITY_COLLISIONS.csv,HISTORICAL_REPLAY.csv,EFFECT_DECOMPOSITION.csv,CORE_BLOCK_ABLATION.csv,SOURCE_ROBUSTNESS.csv,BOUNDARY_EVIDENCE.csv,SENTINEL_TESTS.csv,RETURN_TO_A.csv,HYPOTHESIS_REGISTER.csv,GATE_STATUS.csv,CR_FINAL_REPORT.md,REPRODUCIBILITY.md}；docs/design08/{QUESTION_CROSSWALK.csv,D07_ERRATUM.md,PREREGISTRATION.md,THEOREMS_AND_ASSUMPTIONS.md,DATA_LINEAGE.csv,HYPOTHESIS_REGISTER.csv,GATE_STATUS.csv,REQUEST_TO_REPO_A.csv,EXPERIMENT_PROTOCOL.md,NEGATIVE_RESULTS.md,REPRODUCIBILITY.md,DESIGN08_COMPLETION_REPORT.md,FINAL_REPORT.md,RELEASE_MATRIX,DESIGN08_RELEASE_MATRIX.csv,EFFECT_DECOMPOSITION.csv,CORE_BLOCK_ABLATION.csv,SOURCE_ROBUSTNESS.csv,SHA256SUMS.txt}。
