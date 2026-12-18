# DESIGN-07 MASTER PLAN — 最少测量表示与逆向设计

## 目标与边界

- 问题：给定中性二元液体可信纯端点和一次接近等摩尔的混合介电测量，在看到目标组成实测结果之前，能否判断用哪种物理表示、是否值得加测、何时拒绝推荐？
- 数据：所有 D01-D06 数据（含 D05 external、共 37 DOI）已看过，仅作回顾/压力测试；本轮未找到未接触 DOI：blind = NOT_TESTED；无前瞻湿实验；无盐/三元/电池外推。
- 输入锁定：`outputs/design06_1/D7_INPUT_LOCK.json`（D06 曲线/点/任务/折/预测 + D06.1 修正表）；预注册冻结独立提交 `2507fcc`；本分支 `design07`。
- 90 WP 台账：`outputs/design07/state.csv`（A01–I90），记录输入、入口、命令、分母、产物、判据、状态、下一动作。

## 任务与主指标

- 主任务：x∈[0.05,0.95]（A 摩尔分数）、φ=xVa/(xVa+(1-x)Vb) 加和体积近似（不用实测混合密度）；b=1 最近中点实测；ε 容差 ±1（次 ±0.5）；目标 εB+f(εA−εB)，f=0.25/0.50/0.75；交换 A/B 同时交换 x→1−x、f→1−f。
- 主指标：真实保留实测组成网格全任务成功率（弃权=失败）；报告接受率、接受后命中率、可达上界、误弃权、不可评数；主聚合逐任务均值，另报等 DOI/等对/等家族敏感性。动态网格（D06 协议）、共同未测网格（排除 b=1..3 校准点并集）和独立连续 PCHIP 网格（保留点、禁止外推）分开报告。
- 共同决策规则（所有表示一致，无模型特异弃权阈值）：在候选网格选预测 margin 最小的 x*；反变换无效（1+λz≤0）→ ABSTAIN INVALID_INVERSE；min margin>tol → ABSTAIN TARGET_UNREACHABLE；否则 RECOMMEND。无测量且预算>0 → MEASURE_NEXT（中点）。强制推荐（无弃权）单独报告。
- 校准标准：Brier≤0.20、ECE≤0.10、slope 0.7–1.3，分预算；不满足输出 NOT_CALIBRATED，不显示可信概率。

## T1–T4 与 60 配置

- T1（R11–R20）：Box-Cox g_λ(e)=expm1(λ log e)/λ（λ=0: log e），g_λ(ε)=(1−φ)g_λ(εB)+φg_λ(εA)+x(1−x)A0；反变换仅在 1+λz>0 有效（λ=0 exp）；不裁剪；λ 网格 −2,−1,−1/2,−1/3,0,1/3,1/2,2/3,1,2。λ=1 等价于 M09（数值验证 max diff 8.5e-14）；λ=0 是 φ-Lichtenecker 基，D06 M13 是 x-摩尔对数基，不等价。R21–R25 变换（CM/KF ε∞=2/摩尔极化/平方根；RI 辅助阻塞）；R26–R30 选择/条件/双空间；R31–R40 RK/GP 等（b=1 必要条件不足者阻塞，R35–R39 映射 D06 正向）；R41–R50 选择/策略；R51–R60 信息层（R51–R54 已跑，R55–R60 缺 Repo A 2.3 特征表阻塞）。
- T2 正向/逆向分离：正向 b=1 层次 RMSE（D06.1 修正权重）；逆向动态/共同/连续网格；逐簇配对；正向选模 R41 与逆向选模 R42 同候选/同预算/同内折/同决策规则；H701 主检验 3pp 与 CI。
- T3 最少测量：b=0/1/2/3；R47 固定一点、R48 固定两点 0.5→0.25、R49 顺序 margin>0.5 加 0.25、R50 utility margin 阈值；共同验证点；不免费复用未购买观测；成本单位 ε=1、η=1、联合=1.5；η 单列，联合命中需同条件实测。
- T4 微观：Repo A 实际最新 = e245f91 OPEN RESEARCH 2.3 round 2（2.4 未见）；只读审计；2.3 只提供 L0–L4 安全子集与环境/势参考依赖，未提供各向异性张量/成对诱导偶极/非加和极化率/交换能/构象波动/三体表；R55–R60 阻塞；不使用 D05 刚性高排斥构型；无目标 ε 派生 g_eff。

## 假设与门槛

见 `docs/design07/HYPOTHESES.csv` 与 `configs/design07/gates.yaml`；H701 主检验、H702 正向、H703 风险、H704 成本、H705 微观、H706 家族。D7-G0–G11 见 `GATE_STATUS.csv`。

## 实验预算与数据独立性

- `EXPERIMENT_BUDGET.csv` 小试/主试 A/主试 B/扩展四档；参考：10–12 对×3 温度校准 30–36 点，+1 独立推荐点=60–72 点；10–12 来源×2 对×3 温度校准 60–72 点，+1 点=120–144 点；每条件三个目标另计组成并跨模型去重；端点、复测、额外加测、黏度另列；湿实验按独立实验室/批次/对记录依赖；未实际测量不标前瞻通过。
- 检索（2026-12-18）：EC/DMC 313K SI（J Phys Chem B 2017, jp6b10896 SI）候选未提取；Barthel 2000 PC+DME DOI 10.1021/je000098x 付费；Landolt-Börnstein DMC/EC 混合付费；旧 DMC/EC-chloroform JPC DOI 10.1021/j100149a005 SI 仅有限曲线。无一纳入本轮盲评；D7-G9 NOT_TESTED。

## 最终四层判定

工程完成（脚本/测试/CLI/哈希）、回顾性证据（H701–H706）、未见来源（NOT_TESTED）、前瞻实验（NOT_TESTED）分开报告；详见完成报告。figures: weight impact, per-cluster, representation error/success, forward vs inverse, grid upper bound, single-point failure note, cost-hit, family coverage
