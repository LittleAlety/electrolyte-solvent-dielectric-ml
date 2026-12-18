# WPB5-FULL12 执行计划

状态：**D0–D8 全部完成**（D3.1 = PARTIAL，D5 = PARTIAL，D6/D7/D8 = COMPLETE）；G3 成本效益 NOT_ASSESSABLE
创建：2026-12-11
研究基线分支：`reorg-20261210`
研究基线 HEAD：`0c465734254d50b17418473959d12ec26cf97ae2`
WP2-STRICT-48 科学基线提交：`ffb84ddf4dfa9e6b11e4225f07c963f6975f64d8`
本计划分支：`codex/wpb5-full12-plan-20261211`
D0–D3 执行分支：`codex/wpb5-d0-d3-20261211`

### 编号约定（必读）

仓库里有两代 WP 编号，裸写 `WP5` 会有歧义，本计划统一使用：

| 代号 | 含义 | 落点 |
|---|---|---|
| `WPA5` | **旧**评审实施方案的 WP5（Δ-learning，week32） | `src/electrolyte_ranking/wp5.py`、`outputs/week32*/` |
| `WPB5` | **当前** physics_completion 的 WP5（Δ-learning 与主动查询） | `scripts/production/analysis/*wp5*`、`outputs/physics_completion/active_learning/` |

对照表见 `catalog/stages.csv`（`E2`=WPA 世代 week24–35，`E3`=WPB 世代 week37–43）。
本计划（FULL12）属于 **WPB5**；旧 `WPA5` 的产物一律不得复用为 FULL12 结果。

---

## 0. 本专项要证明什么

**目标不是把旧回放的 11/12、10/12 改写成 12/12，而是在 WP2-STRICT-48 的真实 48/48 标签上，重新建立完整 A/B 目标池，执行可审计的全 12 分子主动查询回放，并检验模型驱动策略在查询预算和真实成本约束下是否优于简单基线。**

WPB5-FULL12 分成三个不能互相替代的结论：

1. **标签与评估完成**：A、B 都在冻结的 12 分子上完成候选级评估，所有输入、模型、种子和结果均可复算。
2. **停止预算结论**：按同一批 20 次重复的联合 16/20、两个连续非耗尽预算点规则，报告每个实验轴的经验停止预算；未达到时如实报告。
3. **成本效益结论**：只有被查询的生产腿成本可追溯且总成本完整，才允许报告成本节省或成本优势。标签已经算完后的回放属于反事实成本重建，不能说成已经节省了历史计算资源。

允许的结果包括：model_v2 优于随机、与随机相当、弱于随机；部分轴达到停止预算、全部未达到；部分成本可恢复、成本效益暂不可认证。**不允许通过改阈值、删失败记录、缩小分母或重写历史产物来制造成功。**

本文件是执行计划，不构成 ORCA/WHU-HPC 新计算授权。

## 1. 事实基线（已从目标分支重新核对）

### 1.1 仓库、分支和当前生产代码入口

| 项 | 核验结果 |
|---|---|
| 仓库 | `LittleAlety/electrolyte-ranking-stability` |
| 正确研究基线分支 | `reorg-20261210` |
| 该分支 HEAD | `0c465734254d50b17418473959d12ec26cf97ae2` |
| WP2-STRICT-48 结案提交 | `ffb84ddf4dfa9e6b11e4225f07c963f6975f64d8` |
| 本计划落地分支 | `codex/wpb5-full12-plan-20261211` |
| 当前生产脚本 | `scripts/production/analysis/`、`scripts/production/validation/` |
| 旧兼容入口 | `scripts/wp_production/`，由生成器创建的 shim，不是生产实现编辑位置 |

`main` 当前指向另一条重组历史线（`a0a31de4a017277622a7eb587c8fca762878bc1d`），并不包含本次 WP2-STRICT-48 的完整结案基线。**本专项以 `reorg-20261210` 为基线，不直接向 `main` 写入，也不把旧工作区镜像当作当前源代码。**

### 1.2 WP2 标签已稳定

`outputs/physics_completion/recovery/strict48_v2/strict48_acceptance_report.md` 明确记录：

- 48 行生产系综标签，48/48 accepted；
- 15/15 验收门通过；
- provisional、limited、unresolved、blocked 均为 0；
- 12 个分子各有 M、M_plus、LiM_plus、LiM_2plus 四态；
- 298.15 K、生产协议 `wB97X-D4 def2-TZVPD`、protocol_version 1.3；
- 14 个状态仍保留历史 QC 失败记录；历史失败没有被清除；
- DMC/M_plus、DMC/LiM_2plus 由 single_basin_verified 解决；EC/LiM_2plus 由 multi_basin_coverage 解决。

当前 `production_ensemble_labels.csv` 的实际行集合为 12 × 4，四态均各 12 行，48 行 acceptance_status 全部为 accepted。该 CSV 与 strict48 报告是 WPB5 的标签源，不得从旧 **WPA5** 输出反向恢复标签。

### 1.3 旧 WPA5 产物不能作为 FULL12 结果

当前旧文件：

- `outputs/physics_completion/active_learning/blind_replay/target_pool_AB.csv`
- `outputs/physics_completion/active_learning/blind_replay/target_pool_AB_index.json`
- `outputs/physics_completion/active_learning/blind_replay/AB_*.csv`
- `outputs/physics_completion/active_learning/blind_replay_model_v2/AB_*.csv`

核验结果：

| 旧目标池 | 行数 | 旧确认性准入 |
|---|---:|---:|
| A | 12 | 11/12 |
| B | 12 | 10/12 |

旧池仍记录 DMC limited、EC provisional；旧 index 的生成时间为 2026-11-02，输入标签 SHA256 为 `c21003f5e18a2faaf4e3c8e91c379ea3ab16659706d13786ed25df0038ae0c80`。它不是 48/48 标签版本。

旧 knn_v1 结果和 model_v2 子池开发验证结果必须保留，不得覆盖，也不得重新命名成 FULL12 正式结果。旧 `plan_compliance.md` 仍记录 45/48 和子池 WPB5 数字，必须在新证据生成后由合规生成器重新派生，不能手工改表。

### 1.4 成本基线有两条不完整腿

`outputs/physics_completion/cost/production_cost_ledger.csv` 有 60 行，其中 58 行 complete、2 行 incomplete：

| 分子 | 状态 | 已知 HPC 段 | 总成本状态 | 账本解释 |
|---|---|---:|---|---|
| DEC | M_plus | 17.211738 core-hours | incomplete | 本地 Opt/NumFreq 时间未知 |
| DEC | LiM_plus | 17.452770 core-hours | incomplete | 本地 Opt/NumFreq 时间未知 |

这两项的 `hpc_core_hours` 是已知 HPC 段，不是整条腿的总成本。当前 `run_wp5_AB_replay.py::_leg_cost()` 在 `core_hours` 为空时回退到 `hpc_core_hours`，会把这两条 incomplete 腿当成可加总的完整成本。**这是正式成本回放前必须修复的真实缺陷。**

### 1.5 当前模型实现还有一个正式回放阻塞项

`outputs/week7/features_core.csv` 中目标 12 分子的 12 维 X0 特征存在明显量纲差异（例如 mw 约 41–222、tpsa 约 17–48、aux_alpha_bohr3 约 29–147）。

我按这 12 个目标分子重新计算了当前 raw-feature RBF 距离。使用 `gamma=1/12` 时，66 个分子对的核值分布为：

| 诊断量 | 当前 raw-feature 结果 |
|---|---:|
| 最小平方距离 | 43.9974 |
| 中位平方距离 | 1315.1565 |
| 最大平方距离 | 13353.8236 |
| RBF 核值中位数 | 3.4662e-42 |
| RBF 核值最大值 | 0.02557 |
| 核值低于 1e-12 的分子对 | 55/66 |

`features_core.csv` 当前共 18 行；WPB5 只能按冻结主集名称 join 其中 12 行，另外 6 行不得进入目标池或模型候选。当前 `wp5_formal_models.py` 只对 Ridge 使用 visible-only 标准化；KRR/GPR 直接把原始量纲特征送入 RBF 核。按上面的实测，KRR/GPR 核矩阵可能接近对角阵，不能未经诊断就把现有 model_v2 子池产物升级为正式模型证据。

**因此 FULL12 的正式 model_v2 回放有一个 P0 前置门：先冻结 KRR/GPR 的特征缩放契约，再跑正式结果。** 推荐候选是与 Ridge 一致的 visible-only 标准化（每次拟合只用当前可见训练行估计均值/标准差，再变换查询行），保留 gamma=1/12、Ridge lambda=1e-3、GPR noise=1e-2；但这项改动必须作为正式模型契约版本写入 manifest，并在回放前完成测试，不得在看过 FULL12 指标后调参。若预检显示该候选仍不稳定，则暂停正式 model_v2，先形成独立方法裁决，不得临时改 gamma 追结果。

## 2. 冻结科学定义与目标池准入

### 2.1 两个任务的唯一标签定义

统一从 `production_ensemble_labels.csv` 的 `g_ensemble_eh` 读取，使用：

[
S_f = G_{ens}(M^+) - G_{ens}(M)
]

[
S_{Li} = G_{ens}(LiM^{2+}) - G_{ens}(LiM^+)
]

[
D_{coord} = S_{Li} - S_f
]

- 任务 A 预测 `S_f`，即自由分子氧化位移。
- 任务 B 预测 `D_coord`，即配位诱导位移。
- B 不能把裸 `S_Li` 当成 `D_coord`。
- B 的三列 `S_f`、`S_Li`、`D_coord` 必须逐分子满足 `S_Li = S_f + D_coord`。
- Hartree 转 eV 使用冻结常数 `27.211386245988`；身份恒等式在未舍入浮点值上检查，CSV 展示精度不得代替内部检查。

### 2.2 严格准入规则

| 任务 | 参与标签 | 正式准入条件 |
|---|---|---|
| A | M、M_plus | 两态都存在、acceptance_status=accepted、G_ensemble 有限、协议/温度一致 |
| B | M、M_plus、LiM_plus、LiM_2plus | **四态全部**存在、accepted、G_ensemble 有限、协议/温度一致 |

具体要求：

1. 冻结 cohort 从 `data/metadata/physics_completion_set.csv` 的 `cohort=main` 派生，必须恰好是 12 个既定分子，不允许用输出表自身行数定义分母。
2. 每个 `(name,state)` 唯一；缺行、重复行、NaN、Inf、空 Gibbs、协议不一致、温度不一致全部 fail-closed。
3. A 的 `qc_complete_pair` 只依据 M/M_plus 两态。
4. B 的 `qc_complete_pair` 必须依据 M/M_plus/LiM_plus/LiM_2plus 四态；当前生成器只检查 Li 两态，必须修复。
5. 目标池审计 CSV 仍保留每个任务 12 行及其状态/限制原因；确认性回放只能使用准入为 True 的行。
6. 当前 48/48 基线预期 A=12/12、B=12/12。若重新生成后不是这个结果，停止正式回放，先解释标签源或生成器不一致，不准静默缩池。

## 3. 代码审计与必须完成的修复

### 3.1 只修改 canonical implementation

WPB5 的生产实现位置：

- `scripts/production/analysis/build_wp5_target_pool.py`
- `scripts/production/analysis/run_wp5_AB_replay.py`
- `scripts/production/analysis/wp5_formal_models.py`
- `scripts/production/analysis/wp5_replay_contract.py`
- `scripts/production/validation/strict_readiness_wiring.py`
- `scripts/production/analysis/build_plan_compliance.py`

`scripts/wp_production/<name>.py` 是历史兼容 shim，保留给旧路径、旧测试和已登记产物使用；不要在 shim 中复制实现或手工改生产逻辑。若测试仍经 shim 导入，应验证它确实转发到 canonical implementation。

### 3.2 目标池生成器

修复 `build_wp5_target_pool.py`：

- A 采用两态准入；B 采用四态准入。
- 输出四态 acceptance、limitation、protocol、protocol_version、temp_k 和源行身份，便于审计 B 的自由态依赖。
- 对冻结 12 分子生成 A=12 行、B=12 行；缺标签仍保留受限审计行，但不得进入正式池。
- 对 B 的三列恒等式做内部高精度验证。
- `--check` 现在只逐字节检查 CSV，不检查 index；必须扩展为同时检查 CSV 和 index 的语义一致性、输入标签 SHA256、输出 SHA256、行数和契约版本。
- `--check` 必须只读，不创建目录、不重写时间戳、不改变文件字节或 mtime。
- 正式产物使用独立 run root，不能覆盖历史 `blind_replay/target_pool_AB.csv`。

### 3.3 版本化 run root 与历史产物保护

新增正式运行根目录：

```text
outputs/physics_completion/active_learning/wp5_full12_20261211/
    target_pool_AB.csv
    target_pool_AB_index.json
    WP5_FULL12_RUN_MANIFEST.json
    knn_v1/
        AB_candidate_rounds.csv
        AB_round_summary.csv
        AB_axis_endpoint.csv
        AB_index.json
    model_v2/
        AB_candidate_rounds.csv
        AB_round_summary.csv
        AB_axis_endpoint.csv
        AB_index.json
    evaluator_truth/
        AB_evaluator_truth.csv
    cost_provenance/
        wp5_cost_reconciliation.csv
        wp5_cost_coverage.json
    independent_audit/
        wp5_full12_audit.json
        wp5_full12_audit.md
```

给目标池生成器和回放器增加显式 `--run-root`（或等价的版本参数）：

- 正式 run root 的 pool 是两种 acquisition version 共用的同一份冻结目标池。
- `knn_v1` 输出只能写入该 root 的 `knn_v1/`。
- `model_v2` 输出只能写入该 root 的 `model_v2/`。
- 原有无参数默认路径继续指向历史控制目录，保持旧脚本/旧测试兼容。
- 旧 `blind_replay/` 和 `blind_replay_model_v2/` 不得被本轮写入。

### 3.4 Run manifest 必须绑定完整来源

根 manifest 和两个子目录 index 至少记录：

- WP2 标签基线完整 commit SHA、当前代码 commit SHA、branch；
- `production_ensemble_labels.csv` SHA256；
- `target_pool_AB.csv` SHA256；
- `features_core.csv` SHA256；
- `production_cost_ledger.csv` SHA256；
- 生成器、回放器、模型、replay contract、strict readiness wiring 的源文件 SHA256；
- 12 分子名称及顺序、A/B 标签定义、准入数、协议/温度；
- 模型清单、特征列顺序、预处理版本、超参数、bootstrap 版本和种子派生规则；
- acquisition version、策略、20 repeats、初始 4 标签、预算点；
- 每张 CSV 的行数、列名、SHA256；
- learner/evaluator 隔离声明和成本口径。

manifest 中的生成时间可作为元数据，但不能成为非确定性检查的依据；`--check-run` 应比较稳定字段、输入哈希、输出哈希、行数和协议，不得写盘。

### 3.5 模型尺度与 bootstrap 种子

正式 model_v2 前必须完成：

1. KRR/GPR 的核输入预处理审计。推荐使用当前可见训练行拟合标准化参数，再应用于查询行；任何不可见标签和不可见特征统计都不能进入拟合。
2. Ridge/KRR/GPR 使用相同 12 列 X0 特征与相同可见训练集合；不新增目标派生特征。
3. RBF gamma=1/12、Ridge lambda=1e-3、GPR noise=1e-2、bootstrap 8 次先冻结；不按 FULL12 结果调参。
4. 当前 bootstrap 调用默认复用常数 seed=20261022。正式 20 repeats 应在回放前固定确定性种子派生规则，建议：
   `stable_seed("AB|"+task, repeat, "bootstrap|"+model+"|"+baseline+"|n_T="+str(n_T))`。
   这样同一 repeat/模型/策略/预算可复现，不同 repeat 和预算不会机械复用同一组 bootstrap 抽样索引。
5. 如果采纳上述缩放或 seed 修订，必须升级模型契约版本并更新测试/manifest；旧 model_v2 子池产物保留为旧实现的开发验证，不得混合或覆盖。

### 3.6 成本读取修复

`run_wp5_AB_replay.py::_leg_cost()` 必须遵守：

- `cost_status=complete` 且 `core_hours` 是有限正数，才可作为完整腿成本。
- `cost_status=incomplete` 时，不论 `hpc_core_hours` 是否有数，都不得作为完整腿成本。
- `hpc_core_hours` 只能进入单独的 `known_hpc_partial_core_hours` 字段，不能加到 measured total。
- 缺少完整腿成本时，查询成本或前置成本状态为 `MISSING`，数值留空，不补 0、不估算、不拿 p90 代替实测。
- 对 DEC 两条 incomplete 腿，先只读检查可用本地日志、ORCA 输出、任务记录和 Slurm 证据，尝试恢复本地 Opt/NumFreq 段。若无法恢复，保持原账本 incomplete，另写来源可追溯的 reconciliation 记录。
- 失败/重试作业只要实际消耗了 CPU，就计入对应腿成本；同一 JobID/共享前置作业不得重复计费；不得把父作业、`.batch`、`.extern` 重复累加。
- 不修改原始生产成本账本，不把 DEC 状态手工改成 complete。

保留现有 B 成本规则：

- A：每次查询该分子的 M_tzvpd + M_plus 两条 free 腿。
- B：先支付全池 12 个分子的 M_tzvpd + M_plus，共 24 条 free 前置腿；每次查询只增加该分子的 LiM_plus + LiM_2plus 两条 Li 腿。
- B 的 free 前置成本在每条模拟轨迹中只计一次，不得每次查询重复收取，也不得把它隐藏为免费。
- A 没有单独前置成本。

若 DEC 的完整总成本无法恢复，B 的全池 free 前置成本仍为 MISSING；B 的性能回放可以完成，但 B 的 measured cost curve 和成本优势声明必须保持 blocked/limited。

## 4. 正式回放协议（FULL12）

### 4.1 固定实验轴

| 维度 | 冻结值 |
|---|---|
| 目标分子 | 冻结主集 12 个 |
| 任务 | A、B |
| 执行模型 | knn_baseline、ridge_std、krr_rbf、gpr_rbf |
| 查询策略 | random、diversity、uncertainty、ranking_aware |
| Acquisition 版本 | knn_v1、model_v2 |
| repeats | 每轴 20 |
| 初始可见标签 | 每任务/每 repeat 4 个 |
| 查询步长 | 每轮增加 1 个标签 |
| 预算点 | n_T=4,5,...,12 |
| Top-k | k=3 |
| 主停止端点 | O_3 与 R_3_mean |

每个 acquisition version 的实验轴为：

[
2 	ext{tasks}	imes4 	ext{models}	imes4 	ext{strategies}=32
]

两个版本合计 64 轴。每个版本 20 repeats，每个 repeat 记录 n_T=4 至 12 的 9 个预算点。

### 4.2 配对与盲性

- 同一 task+repeat 的初始四个标签由 SHA256 稳定种子生成，四种策略共享同一初始集合；不同模型也使用同一 task+repeat 初始集合。
- 后续策略种子由 task、repeat、strategy 等标识稳定派生；不得使用 Python 进程盐化的 `hash()`。
- Acquirer 只能持有 visible indices 和 visible labels；不能接收完整 y、truth map 或 evaluator callback。
- Evaluator 独占完整标签，负责计算 O_3、R_3、remaining error。
- 正式候选预测表不写入未查询候选的 `true_ev`；完整真值放在独立 evaluator_truth 产物中，由评估层使用。
- 这仍然是**回顾性 learner-blind replay**：12 个真值已经由生产计算得到，研究人员也知道标签；不能称为前瞻性盲测或独立外部测试。该边界必须写进报告和 manifest。

### 4.3 两个 acquisition version 的真实含义

**knn_v1：历史控制机制**

- Random / Diversity 为 label-free。
- Uncertainty / Ranking-aware 使用内部 kNN 代理分数，不消费当前执行模型的预测。
- 四个执行模型改变 evaluator 的预测/评价结果，但对同一 task、strategy、repeat 的查询序列应保持相同。
- 必须在 index 中明确 `acquisition_uses_executed_model=false`，不能说成 model-driven。

**model_v2：模型驱动机制**

- 对 ridge_std / krr_rbf / gpr_rbf，Uncertainty 与 Ranking-aware 从当前执行模型的 visible-only bootstrap 输出计算采集分数。
- Random / Diversity 在两个版本中都保持 label-free，查询序列不依赖模型。
- knn_baseline 没有正式 predictor 接口；即使 acquisition version 是 model_v2，也必须记录它回退到内部 kNN，`acquisition_uses_executed_model=false`。
- 不得把所有 4×4 策略-模型组合都描述为模型驱动。

### 4.4 预期产物行数（12/12、4 初始标签、20 repeats 时）

每个版本：

| 产物 | 计算 | 预期行数（不含表头） |
|---|---|---:|
| AB_round_summary | 32 轴 × 20 repeats × 9 预算点 | 5,760 |
| AB_candidate_rounds | 32 × 20 × 9 × 12 候选 | 69,120 |
| AB_axis_endpoint | 32 轴 | 32 |

两个版本合计：summary 11,520 行、candidate 138,240 行、endpoint 64 行。实际验收以 manifest 和逐轴覆盖检查为准；行数不符必须解释，不能用行数替代内容检查。

## 5. 指标与停止预算（不改阈值）

### 5.1 指标定义

[
O_3=rac{|Top3_{pred}cap Top3_{true}|}{3}
]

[
R_3^{mean}=overline{y}_{Top3_{true}}-overline{y}_{Top3_{pred}}
]

- 主端点：`O_3 >= 2/3` 且 `R_3_mean_ev <= 0.10`。
- `best_selected_regret` 仅为辅助指标，不得代替 R_3_mean。
- `remaining_error_max_ev`、`remaining_error_mean_ev` 由 evaluator 计算未查询候选的绝对预测误差；不提供给 Acquirer。
- Round mean 只作描述性汇总，不可替代逐 repeat 停止预算。
- n_T=12 是池耗尽点，不得用于证明主动查询能力。

### 5.2 联合停止预算

对每个 acquisition version × task × model × strategy：

1. 每个预算点必须有完整 20 repeats，不能缺行。
2. 单次 repeat 在某点成功，当且仅当 O_3 达阈值且 R_3_mean 达阈值。
3. 比较相邻两个非耗尽预算点 n 和 n+1。
4. 必须是**同一批 repeat 的交集**至少 16/20 在两个点都成功：
   `len(S_n ∩ S_(n+1)) >= 16`。
5. 达标则报告第二个预算点 n+1；否则 `not_reached_within_pool`。
6. n_T >= n_pool 的全池耗尽点不计入成功能力；12 分子池不应产生 `blocked_target_pool`。
7. 缺 repeat、重复 (repeat,n_T)、pool size 漂移、NaN/Inf、非法模型身份或 `invalid_input` 都是实验输入无效，不是“未达到停止预算”。

阈值固定，不因模型或任务调整。

## 6. 成本解释与统计汇总

### 6.1 不能把反事实成本写成实际节省

12 个分子的完整生产标签已经存在。WPB5 回放对 20 repeats 生成的是 20 条**互相替代的模拟查询路径**，不是 20 次真实 ORCA 生产批次。

因此：

- 报告每条模拟路径的成本分布（中位数、P90、范围）；
- 可与“全池标签均已取得”的成本基线比较，说明理论上可能的查询成本差异；
- 不得把 20 repeats 的成本相加，声称实际消耗或实际节省；
- 不得把历史已完成的 ORCA 作业改写成“如果当时采用 AL 就没有发生”的事实；
- 把“已发生的真实生产成本”与“基于同一账本的反事实策略成本”分开。

### 6.2 成本报告至少分三层

1. **标签腿级**：每条分子的 free 两腿、Li 两腿、失败/重试、完整或 incomplete、证据来源。
2. **轨迹级**：每个 task/strategy/model/repeat 的前置成本、累计查询成本、总成本状态。
3. **策略级**：20 条反事实轨迹的成本分布、Top-3 恢复表现和 remaining error。

只要轨迹所需任一腿的总成本不完整，该轨迹的完整 measured total 就是 MISSING；已知 HPC 部分可单独展示为下界，但不能混入 measured total。

### 6.3 成本效益结论分级

- `MEASURED_COST_COMPARISON`：所需成本腿全部 complete，才可比较 measured cost。
- `PARTIAL_COST_EVIDENCE`：存在 incomplete 腿，只能报告已知部分与缺失范围。
- `COST_EFFECTIVENESS_NOT_CERTIFIED`：关键前置成本缺失或成本连接不完整；不得报告“节省了 x%”。
- 性能指标可独立通过，不因成本 MISSING 而伪造失败；但不能将性能通过说成成本效益通过。

## 7. 严格闸门与合规台账接线

当前 `scripts/production/validation/strict_readiness_wiring.py` 的 WPB5 接线仍读取旧的 `blind_replay/AB_axis_endpoint.csv`，并按 (task, executed_model, baseline) 检查 32 组；它没有把 acquisition_version 作为唯一键，也没有消费新 run root 的两个版本 manifest。

必须更新为：

- 从 `wp5_full12_20261211/WP5_FULL12_RUN_MANIFEST.json` 读取正式 run root；
- 分别验证 knn_v1 和 model_v2 两个子目录；
- 轴唯一键改为 (acquisition_version, task, executed_model, baseline)；
- 两个版本各 32 轴，合计 64 轴；
- 检查 12/12 pool、20 repeats、9 个预算点、完整 candidate/summary/endpoint 行数；
- 检查 model_is、prediction_model、acquisition_model、acquisition_uses_executed_model 之间的身份一致性；
- 检查所有 stop status 只能为 computed 或 not_reached_within_pool；12 分子池不允许 blocked_target_pool；
- 逐个验证两个版本 run manifest、源哈希、输出哈希和只读 check；
- 严格闸门不得仅因 endpoint 有 64 行就通过，必须能发现缺模型、重复轴、缺预算点、旧输入哈希和伪造模型身份。

成本总闸门的既有含义是成本来源可追溯，不等同于每条腿总成本完整。新增独立 `wp5_cost_effectiveness_certified` 结果，只有 WPB5 所需成本腿均 complete 时才通过；不要把 incomplete HPC 段误判为完整总成本，也不要把性能评估门与成本效益门混成一个布尔值。

更新后依次运行 canonical generators：

1. `scripts/production/analysis/build_wp5_target_pool.py --check --run-root ...`
2. `scripts/production/analysis/run_wp5_AB_replay.py --check-run --acq-version knn_v1 --run-root ...`
3. `scripts/production/analysis/run_wp5_AB_replay.py --check-run --acq-version model_v2 --run-root ...`
4. `scripts/production/validation/strict_readiness_wiring.py`
5. `scripts/production/analysis/build_plan_compliance.py --check`，确认旧快照不再被误读。
6. 正式产物生成后运行 `scripts/production/analysis/build_plan_compliance.py`，再运行 `--check`。

上面的 `--run-root` 是本计划要求新增的 CLI 契约；实现前不要假设现有脚本已经支持它。合规台账是派生产物，不手工编辑。

## 8. 分阶段执行路线

| 阶段 | 工作 | 具体动作 | 退出条件 |
|---|---|---|---|
| D0 基线接管 | 冻结输入 | 核对 branch/HEAD、strict48 报告、48 标签、主集 12 名称、标签/特征/成本哈希；重新推导 WP6 trigger | 输入与哈希可复核；不改账本 |
| D1 目标池修复 | A/B 生成器 | 修复 B 四态准入、有限数值/协议/温度检查、恒等式、index 检查、run-root 输出 | A=12、B=12；24 行可复算；负向测试通过 |
| D2 模型预检 | KRR/GPR | 审核 raw RBF 退化；冻结 visible-only 缩放；冻结 per-repeat/per-step bootstrap seed；记录模型契约版本 | 模型核诊断、有限预测、无 lookahead 测试通过 |
| D3 成本修复 | 费用证据 | 修复 incomplete fallback；只读追溯 DEC 两条腿本地段；输出 reconciliation，不覆盖原账本 | complete 与 partial 明确区分；MISSING 不携带 total 数值 |
| D4 回放器与 manifest | 版本化运行 | 新增 run-root；保留历史默认路径；输出分开保存；候选预测与 evaluator truth 分离 | 历史文件未变；两个新目录可独立 check |
| D5 knn_v1 FULL12 | 控制回放 | 20 repeats、32 轴、全 12 分子，生成候选/summary/endpoint 和 manifest | 32 轴齐全；行数和哈希一致；无 subset |
| D6 model_v2 FULL12 | 正式模型驱动回放 | 使用 D2 冻结后的模型契约；20 repeats、32 轴；保存真实 acquisition identity | 正式模型实际执行；不回退成 knn_v1；模型驱动身份逐轴一致 |
| D7 独立统计与成本审计 | 结果复核 | 重算联合停止预算、O3/R3、remaining error、成本轨迹、策略分布；挑战者复核盲性和数据泄漏 | 64 轴、所有指标和成本状态可独立复算 |
| D8 严格闸门与结案 | 研究闭环 | 更新 strict readiness；重建 plan_compliance；重算 WP6/扩池触发；生成阶段报告和哈希清单 | WPB5 性能门、成本效益门分别给出真实判定；后继任务不被自动启动 |

依赖顺序：D0 → D1 → D2/D3 → D4 → D5/D6 → D7 → D8。D2 和 D3 可并行，但 D5/D6 必须等各自输入契约冻结。不得先跑 FULL12 再修模型缩放或成本语义。

## 9. 测试计划

### 9.1 现有测试必须保留并复跑

- `tests/test_build_wp5_target_pool.py`
- `tests/test_run_wp5_AB_replay.py`
- `tests/test_wp5_v3_corrections.py`
- `tests/test_wp5_cost_semantics_handoff.py`
- `tests/test_wp5_prerequisite_cost.py`
- `tests/test_wp5_run_manifest.py`
- `tests/test_wp5_formal_models.py`
- `tests/test_wp5_acquisition_model.py`
- `tests/test_wp5_acquisition_v2.py`
- `tests/test_wp5_model_execution.py`
- `tests/test_wp5_model_axis_invariants.py`
- `tests/test_wp5_blind_replay_v2.py`

### 9.2 必须新增的负向测试

| 测试组 | 必须覆盖的反例 |
|---|---|
| 四态准入 | Li 两态 accepted、free 态一条 limited → B 不得准入 |
| 标签完整性 | 重复 name/state、缺失态、NaN/Inf、协议不一致、温度不一致 → fail-closed |
| B 恒等式 | 任一分子 `S_Li != S_f + D_coord` → 拒绝正式池 |
| index/check | 改输入 hash、CSV、index 行数、协议版本 → `--check` 非零退出且不写盘 |
| run root | 新 FULL12 不能覆盖旧 blind_replay 和 model_v2 子池 |
| 模型缩放 | 只用 visible 行拟合 scaler；改变隐藏行不改变 scaler；查询行变化只影响该查询 |
| RBF 诊断 | 原始核退化能被 preflight 捕获；修复后核值有限、非全零、正则矩阵可解 |
| bootstrap seed | 相同 task/model/baseline/repeat/n_T 可复现；不同 repeat 或 n_T 派生不同 seed |
| 盲性 | Acquirer 无完整 truth；候选预测表不携带未查询真值；Evaluator 才能读 truth |
| 成本 | incomplete + hpc_core_hours 有值 → measured total 仍为 MISSING；partial 仅单列 |
| B 前置成本 | 24 条 free 腿只计一次；每次 query 只加 Li 两腿；任一 prerequisite 缺完整成本 → B total MISSING |
| 停止预算 | 两点各 16 次成功但交集不足 16；缺 repeat；重复 (repeat,n_T)；耗尽点冒充非耗尽；NaN/Inf |
| strict wiring | 缺 acquisition version、重复轴、仅 32 轴、subset pool、旧 manifest → 总闸门失败 |

`--check` 与 `--check-run` 必须只读；测试需比较调用前后文件 bytes 和 mtime。

## 10. 验收门（全部从证据推导）

| 门 | 通过条件 |
|---|---|
| WP2 baseline gate | strict48 报告存在；标签 48 行、48 accepted、12×4 唯一、协议和温度一致 |
| target-pool gate | A=12/12、B=12/12；总表 24 行；B 四态准入正确；所有标签/哈希可复算 |
| model-contract gate | KRR/GPR 预处理和 bootstrap seed 在正式运行前冻结；核诊断与测试通过 |
| cost-provenance gate | 每条成本腿 complete/incomplete 及 scope 可追溯；partial 不冒充 total |
| knn_v1 gate | 32 轴、每轴 20 repeats、每 repeat 9 个预算点、summary 5,760、candidate 69,120、endpoint 32 |
| model_v2 gate | 同上；正式模型实际执行；不把 knn_baseline/random/diversity 误标为模型驱动 |
| stop-budget gate | 联合交集 16/20、两个连续非耗尽点；not_reached_within_pool 是合法终态 |
| candidate/evaluator gate | 预测、选择和真值评估隔离；回顾性 learner-blind 边界明确 |
| strict WPB5 gate | strict wiring 消费两套 manifest，64 轴无重复、无 subset、无 invalid_input |
| cost-effectiveness gate | 所需腿总成本完整才通过；否则成本效益结论保持 blocked/limited |
| compliance gate | 合规台账由生成器重建；不再引用 45/48、11/12、10/12 的旧状态 |
| repository gate | 旧结果未覆盖；新产物、源文件、测试和 manifest 均有哈希；`git diff --check` 通过 |

`wp5_full_target_pool_evaluated` 只表示全池性能回放已评估，不自动代表每个策略都达到了停止预算，也不自动代表成本效益认证通过。

## 11. WP6 与扩池的独立触发

### 11.1 WP6

`docs/64_week43_wp6_explicit_ligand_and_paper.md` 的既定升级条件是 Li 配对 complete ≥9/12 且生产系综 48/48。当前已核验标签为 48/48，四态均 accepted，Li 配对预期 12/12。

D0 必须重新运行 `derive_wp6_trigger()`，以函数输出的 `triggered / not_triggered / unknown` 为准。**当前预期是 triggered，但触发只表示 WP6 进入计划范围，不等于 ORCA 计算授权。** WP6 另立执行计划，不并入 WPB5-FULL12。

### 11.2 扩池

`derive_pool_extension_trigger()` 在 WPB5 全池评估完成后会重新推导扩池触发状态。触发后先做 20–24 分子扩池设计、候选来源审计、家族覆盖与新增成本预算；不自动登记、不自动启动新分子计算。

扩池触发、WP6 触发和用户对新增计算的明确授权是三个不同概念。

## 12. 结局解释与禁止事项

| 结果 | 正确解释 |
|---|---|
| model_v2 优于 random | 本 12 分子集合、冻结特征和成本口径下的支持性证据，不外推普适最优 |
| model_v2 与 random 相当/更差 | 如实报告；不通过换阈值、调 gamma、增加 repeats 追求胜出 |
| 部分轴达到停止预算 | 只报告对应 task/model/strategy/version 的预算 |
| 全部 not_reached_within_pool | 说明当前池与预算未达到联合停止条件，不伪造有限预算 |
| 成本腿仍 incomplete | 性能评估可独立完成；成本效益不认证 |
| strict readiness 仍有其他缺口 | WPB5 结案与整个项目结题分开，不把 48/48 等同于全项目结题 |

禁止：

- 不重算 48 个主态，不改 strict48 阈值，不清除历史 QC 失败；
- 不修改旧 `blind_replay/`、`blind_replay_model_v2/` 产物；
- 不使用旧 11/12、10/12 子池端点作为 FULL12 证据；
- 不在正式回放后调整模型缩放、gamma、lambda、noise、bootstrap 次数、seed 规则或停止阈值；
- 不把 partial HPC core-hours 当整腿成本；
- 不把 20 repeats 的反事实成本相加当实际消耗/节省；
- 不把回顾性 learner-blind replay 宣称为前瞻性盲测；
- 不自动扩池、不自动启动 WP6、不提交 ORCA/WHU-HPC 作业。

## 13. 结案交付清单

正式执行完成后，至少应有：

1. FULL12 target pool CSV + index；
2. knn_v1 完整三张回放表 + index；
3. model_v2 完整三张回放表 + index；
4. root run manifest（含输入/代码/输出哈希）；
5. evaluator truth 与 learner prediction 分离的证据；
6. 成本 reconciliation、partial/MISSING 说明和轨迹级成本分布；
7. 64 轴 endpoint 与逐 repeat stop-budget 复算；
8. 独立审计报告（准入、模型身份、泄漏、成本、行数、哈希、只读检查）；
9. 更新后的 strict readiness 与 plan_compliance 派生结果；
10. `docs/70_week44_wpb5_full12_report.md` 阶段结案报告及 SHA256SUMS。

**当前实际完成状态：D0–D3 已完成并通过测试；D4–D8 未执行。没有新的 WPB5 正式回放，没有新的 ORCA/HPC 作业，也没有成本节省结论。**

---

## 13. D0–D3 执行结果（2026-12-11）

分支 `codex/wpb5-d0-d3-20261211`。**未新增任何 ORCA/HPC 作业，未消耗超算预算。**

### D0 基线接管

| 项 | 值 |
|---|---|
| 基线分支 / HEAD | `reorg-20261210` / `0c46573` |
| WP2-STRICT-48 科学基线 | `ffb84dd`（48/48，15 门全绿）|
| labels 行数 / 分子 | 48 / 12，四态各 12，全部 `accepted` |
| labels sha256（前 16）| `668c96706f21be75` |
| cost ledger sha256 | `94cf07a19b1b411f` |
| strict48 gates sha256 | `29df8621cc621bfe` |
| **WP6 触发重推** | **`triggered`**（12/12 Li 对 ≥ 9；48/48 accepted）|

账本未做任何修改。

### D1 目标池修复

**B 准入缺陷**：`qc_complete_pair` 原先只看 B 的两个 Li 态。B 预测
`shift = S_Li − S_f` 并还原 `S_Li = S_f + shift`，自由腿未被接受时还原值会
继承一个未验收的 `S_f`。现改为：

| 任务 | 准入状态集 |
|---|---|
| A | `M_plus`, `M` |
| **B** | **`LiM_2plus`, `LiM_plus`, `M_plus`, `M`**（四态）|

**新增 fail-closed 校验**：重复 `(name, state)`、缺态、`g_ensemble_eh` 非数值/非有限、
空 `acceptance_status`、`temp_k` 漂移 → `SystemExit`，绝不输出半可用池。

**重生成结果**：

| 任务 | 旧（2026-11-02 池）| 新（48/48）|
|---|---|---|
| A | 12 行 / **11** 确认 | 12 行 / **12** 确认 |
| B | 12 行 / **10** 确认 | 12 行 / **12** 确认 |

池版本 `wp5_AB_target_pool_v2`，index 记录 `admission_counts` 与准入规则。

### D2 模型预检

**核退化**（实测，12 分子特征块）：

| 特征 | <1e-12 对数 | 中位数 | 最大值 | 平方距离 |
|---|---|---|---|---|
| 原始（缺陷）| **47/55** | 6.3e-49 | 0.0256 | 44 – 13354 |
| 标准化后 | **0/55** | 1.18e-01 | 0.8900 | 1.4 – 70.8 |

即原始特征下 RBF 核数值上是对角阵，KRR/GPR 退化为最近邻查找。

**修复**：`krr_predict` / `gpr_predict` 改用 `_standardise(features, visible)`
（仅 visible 行，与 ridge 一致）。**gamma / lambda / noise 保持不变**。

**bootstrap 种子**：原为单一全局常量，`default_rng(seed)` 每次重启同一状态，
20 次 repeat 与每个预算步复用**同一批重抽样索引**。现由
`bootstrap_seed_for(task, repeat, model, n_visible)` 派生（相同参数可复现，
任一参数变化则不同）。`seed=None` 回退到冻结盐值，**绝不退化为 OS 熵**。

**新增 preflight**：`kernel_diagnostics()` / `assert_kernel_usable()`，把核退化
从"看不见的建模错误"变成"运行前被拒绝的可测事实"。

### D3 成本修复

`_leg_cost` 原先在 `core_hours` 为空时回退读 `hpc_core_hours`。DEC 实况：

| 腿 | core_hours | hpc_core_hours | cost_status | 旧读数 | 新读数 |
|---|---|---|---|---|---|
| DEC `M_plus` | 空 | 17.211738 | `incomplete` | **17.21（假完整）** | **MISSING** |
| DEC `LiM_plus` | 空 | 17.452770 | `incomplete` | **17.45（假完整）** | **MISSING** |

现规则：只有 `cost_status == complete` 且存在实测值才可用；否则 `None`
（MISSING），**绝不是 0，也绝不静默携带局部值**。

因此 B 的前置成本：腿数仍是 **24**，但总额为 **MISSING**——这是当前唯一诚实的
答案，也是 D5/D6 之后"成本效益门"必须如实报告的状态。

### 测试

- 新增 `tests/test_wp5_model_preflight.py`（8 项：核诊断、visible-only 缩放、
  种子派生差异、`None` 种子确定性、冻结超参）
- 新增成本负向测试：`incomplete` + 有 `hpc_core_hours` → 总成本仍 MISSING
- 新增目标池负向测试：四态准入、malformed ledger fail-closed
- 更新 4 项基于 34/48 旧假设的断言（现在应为 48/48 语义）
- **102 项 WPB5 相关测试全绿**

### 与计划的一处偏差（必须记录）

D1 重生成池后，仓库内提交的 `blind_replay` 控制运行（knn_v1，绑定 pool v1）
的 `--check` 会**正确报漂移**。按 D4「不得覆盖旧 blind_replay」，这些历史产物
**保持原样不动**；相应测试改为断言"漂移被正确捕获且检查只读"，而不是断言
"检查通过"。新的 FULL12 运行将在 D4 的版本化 run root 中产生。
