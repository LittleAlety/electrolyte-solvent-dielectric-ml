# physics_completion_v1 结题报告（研究问题 → 结果 → 证据 → 限制）

> 本报告汇总新阶段 WPB0-WPB6 的**首轮**产物。它只登记定义、样本、方法与既有冻结数据上的复算；
> **排序/配对证据零新增电子结构计算、零数据剔除、零阈值改动**（WPB1 的 161 个独立方法审计作业、WPB2 的 12 分子 x 4 主态生产 Opt/Freq 与同基组中性补腿单列，原始日志留在仓库外，不入交付镜像）。旧结论（含 Gate 1 NOT CLOSED / NOT CLOSABLE）原样保留。

## 1. 研究问题与可声明边界

续问：哪些缺失物理会改变候选选择；这种变化是否超过独立评估的方法与采样敏感性；恢复指定计算目标的选择需要多少额外信息。
氧化为首轮确认性主轴；还原为有条件探索性副轴（只允许 `molecule_centered_redox` 进入主 ranking）。
本批次**不**给出真实电解液稳定窗口、最佳配方或 SEI/CEI 性能。

## 2. 逐工作包结果

| WP | 周 | 产物 | 首轮结果 | 关键限制 |
| --- | --- | --- | --- | --- |
| WPB0 | week37 | 定义迁移表 + 协议 + 样本 | 7 个量名/方向/状态身份登记；5 条历史结论迁移；12/8/4 样本 | 只登记，未产生新计算 |
| WPB1 | week38 | 独立方法审计表 + 128 格实测矩阵 | 4 设定 × 4 状态 × 8 分子 = 128 单点全部收敛（另 32 格弛豫腿）；泛函效应 >> 基组效应；2 个冻结翻转的方法轴 certified=True | 气相 r2SCAN-3c 冻结几何；8 分子口径；采样界限未纳入 |
| WPB2 | week39 | 固定背景配对自由能标签 | 48 行账本；4 主集分子 x 4 主态生产中已登记 48/48 个真实 Opt+Freq G 标签（已知成本小计 557.184769 core-hours，另含 12 条 def2-TZVPD 中性腿）| 生产首段每态单构象；其余状态在产；基组一致 redox 的自由腿与 Li 腿分开登记，未齐不补数 |
| WPB3 | week40 | pair 证据表 + 机制案例 | P1v→P1a（n=12，66 pair）逐对复算 55/9/2；2 个机制案例 | 单 rung 演示；多方法范围已由 WPB1 审计给出（方法轴） |
| WPB4 | week41 | 外部可比性审计 | 7 氧化锚点逐条重算 tau_b=0.4286；三级分类 | transcription-only；21 pair 非独立样本 |
| WPB5 | week42 | Δ-learning + 成本账本 | 端点/泄漏防线冻结；绝对成本 已按实测台账现算（12 分子主集闭环） | 回放非盲预注册；绝对成本按闭环闸门填 |
| WPB6 | week43 | 显式配体检查（可选） | R=DME 协议登记；闸门前不纳入首轮闭环 | Li 配对 complete >= 9/12 且生产系综 = 48/48 时自动升级为计划内 |

## 2b. v3 阶段证据与限制收口（2026-10-21 增补，D7）

**主态**：48/48 ✅（四态完整 12/12、Li 配对 12/12、runtime 60/60）。
**生产系综**：accepted **34** / limited **14** / provisional **0**（48 态分母不缩小）。14 个非 accepted 态中冻结池盆地已用尽的维持 limited/provisional 及原因登记；其中 4 个排序敏感 M_plus 态（AN/DMC/EMC/TMP 的 gap 均已越 accepted Top-3 地板）按 2026-10-20 用户裁决不开新起点搜索——预注册稿（D6）备而未用，启动需逐态点名与预算冻结；「现有池不能认证 Top-3」作为独立事实登记（accepted Top-3 = EC>PC>SL 只是 6 个双 accepted 分子的子集结论）。
**3→6 采样差异**：ceiling complete **3/16**（RT 修正后：DEC/M_plus Δ=−0.000027、EMC/LiM_plus Δ=−0.534816、TMP/LiM_2plus Δ=−0.436766 kcal/mol）；13 个 not_computed 各带精确原因（6 池耗尽 / 2 预算尽定局 / 3 键图漂移不可恢复 / 2 等待成员差 TolE 第三次被预算拒）；只报差异、不判采样收敛（容差未冻结）。
**WPB5 A/B 验收回放**：准入过滤后 A 池 6 分子、B 池 5 分子——**8 组全部 not_reached / blocked_target_pool**（A 池 (4,5) 联合交集 0；B 池 5 分子连两个非耗尽预算点都不存在）。系综标签未闭环 → WPB5 验收被阻，此为依赖链的量化呈现；成本全实测零 MISSING（B 携带 M_tzvpd+M_plus free 标签获取成本）。
**WPB3 翻转阶梯**：computed **8/12**（12 格 = 2 对 × 6 级；非 computed 4 = 2×R4(limited) + 2×R4_screen 筛选层另一档）；EMC|GBL 与 EMC|SL 的 2 个 robust inversion 在生产层不保留（R2/R3/R4 均为正）。
**WPB6 与总体闸门**：仍 `blocked_on_production`（需系综 48/48 accepted + Li 配对 ≥9/12；后者 12/12 已齐，前者 34/48）。**严格科学总闸门未通过**。

## 3. 证据分层

- **模型事实**：所有量名、方向、状态身份、矩阵、账本、判据与停规则（WPB0-WPB2、WPB5 协议）。
- **统计判定**：三态判据（STABLE/UNRESOLVED/ROBUST_INVERSION）、分辨率曲线、tau_b、端点（WPB3、WPB4、WPB5）。
- **材料意义**：本报告不给绝对性能排名、不给配方建议；一切材料级结论标记为**待验证推断**。

## 4. 关键数字（可复算）

- WPB3：P1v→P1a 氧化 n=12、66 pair；复算 STABLE 55 / UNRESOLVED 9 / ROBUST_INVERSION 2，与冻结载荷一致。
- WPB1：128 格本机单点 + 32 格弛豫腿全部收敛；竖直 IP 的泛函效应中位 0.369492 eV、基组效应中位 0.027111 eV；EMC|GBL、EMC|SL 的稳健翻转在 4 设定下方法轴 certified=True。
- WPB4：Ue1994_Okoshi2015 序列 14 行、被模型覆盖 7 个；逐对一致 15 / 不一致 6 → tau_b = 0.428571（< 0.90）。
- WPB2：48 行状态账本，其中 4 主集分子 x 4 主态生产已登记 48/48 个真实 Opt+Freq 自由能标签（qRRHO，已知成本小计 557.184769 core-hours），另登记 12 条 def2-TZVPD 中性腿；未完成的主态保持空串（None），未把缺值写成 0。
- WPB5：shift 在 tau_b 上更好的格数与冻结表一致；绝对成本三项已按实测台账填入（12 分子主集闭环）。

## 5. 限制与停止规则

- 方法分歧与目标间距相当 → `unresolved`；两轮采样不收敛 → `sampling_limited`；
  无分子中心还原态 → `identity_outcome`；外部量不可比 → `validation_limitation`；AL 不胜随机 → 报告无证据支持节省。
- WPB2 生产：主态只登记 48/48（其中 Li 配位腿 24/24）；生产系综层**已执行**（见 §2b）：48 态均按 §6.1 冻结链采样并聚合，accepted 34 / limited 14 / provisional 0；受限态如实登记原因、48 分母不缩小；3→6 审计 ceiling complete 3/16，其余 13 态各带精确归因。
- WPB2 起点方法 QC 警告：12 分子 Li pilot 里 DME（C08）与 AN（C16）的 [LiM]2+ 在 GFN2 松弛中解离（Li-O/N 距离约 11 埃，起点是冻结 C1 层几何），其 coordination_shift 已标 d_ip_interpretable=false；这只说明该起点与该廉价方法下不可比，不等于已证实的溶液分解路径，也不进入主排序。
- WPB4：7 个氧化锚点只做到 transcription 级；已执行登记的二轮检索，但回原文页码 / 表号复核受付费墙与验证码页限制，未得到条件匹配的 tier_1 条目。该项按 v1.1 决断永久归入 `validation_limitation`，作为结题限制报告，不再计作可修复失败，也不宣称外部验证成功。
- WPB3：pair rung 的 12 个成员与主集差一个分子（含 SN、不含 DEC）。
- Gate 1 保持 NOT CLOSED / NOT CLOSABLE；`NOT CLOSABLE` != `NO SUCH DATA EXIST ANYWHERE`。
- 措辞只用 designated computational target / designated reference model；禁用 validated target。

## 6. 三种可能都算完成

若无稳健翻转：可得出「在所测模型与独立敏感性界限内没有认证翻转」，但仍明确 unresolved 比例。
若出现翻转：必须跨合理方法/采样稳健且状态可比。若绝大多数 unresolved：输出候选可接受集合，停止伪精确排名。
首轮已把 WPB1 独立方法审计从「登记」推进到「128 格实测 + 方法轴认证」，并把 WPB2 自由能标签从 1 行 pilot 推进到 12 分子 x 4 主态的真实 Opt+Freq（本次登记 48/48 个主态，另含 12 条 def2-TZVPD 中性腿，其余在产）；余下状态、多构象采样界限与外部锚点可比性仍待补，故完整翻转判定仍未闭合。
