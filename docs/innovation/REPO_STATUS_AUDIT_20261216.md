# Repo B 状态审计（2026-12-16，创新计划启动）

## 1. 仓库与同步状态

- 远端：`https://github.com/LittleAlety/electrolyte-solvent-dielectric-ml.git`（`main`），
  当前提交基线 `b5e43bb`（B779 最终核验）。
- 本地 `main` **领先 83、落后 1**：远端多 1 个提交 `7c8d714`（"Publish B750 analysis
  and validated outputs without ORCA binary working files"，2026-11-28）；本地 83 个提交
  （B776/B779 等）未推送。
- `git fetch origin main` 本次失败（`schannel: server closed abruptly` / 之前
  `invalid index-pack`），**未完成同步**；推送前需先解决（见 §5）。
- 工作区有约 690 个被 Git 视为修改的文件：主要是 `.gitattributes` 触发的 CRLF/LF
  归一化与旧会话遗留，不是本轮改动。**本轮不提交这些改动**。

## 2. HPC 状态（WHU-HPC，`pengqihang@2026...`）

- 当前队列：**空**（0 个运行/排队作业）。
- v7.7 状态文件登记的最近作业终态：
  | job | 状态 |
  |---|---|
  | 4818135 (nonimidazolium preflight) | TIMEOUT |
  | 4821687 (pilot frequencies) | COMPLETED |
  | 4830935 (proton candidate frequencies) | COMPLETED |
  | 4838542 (preflight retry) | COMPLETED |
  | 4838593 (pilot saddle remediation) | COMPLETED |
  | 4910235 (frequency coverage & BF4) | COMPLETED |
  | 4934124 (LBHL saddle repair) | COMPLETED |
  | 4982148 (torsion diversity retry) | COMPLETED |
  | 4967956 (torsion diversity initial) | FAILED |

## 3. 仓库 B 研究现状（v7.7）

- `outputs/b779_multiscale_evaluation/final/CURRENT_STAGE.json`：
  `status=IN_PROGRESS`，`goal_complete=false`，`full_QA_pass=false`，
  `legacy_contract_status=OPEN_FAILURE_PRESERVED`。
- `V77_GOAL_STATUS.json`：v7.7 科学验收 `IN_PROGRESS`，定时任务 `PAUSED`（4h 周期授权
  仍在，`stop_condition=v7.7 最终科学验收完成后停止`）；下一依赖为“回收修正 Polar 语法后
  重试 4982148 的 8 个起点”。
- 当前科学准入累计：**7 个起点、4 个盐、4 个气相极小值**；A3 方差留空，正式共同队列
  H1 与全仓门槛**未通过**。
- 2026-12-14 证据包 `evidence_package_20261214_v1/candidate_v2` 与独立复核已生成
  （`independent_review.json`）；内容仍为“部分队列可审查，科学结题未完成”。

## 4. 本轮数据盘点（与新创新计划相关）

| 资产 | 路径 | 规模 |
|---|---|---|
| 纯液体介电常数 | `data/dielectric_v04.csv` | 248 行（v01–v04 多版本） |
| 二元混合介电（开发集） | `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | 2,278 点 / 36 对 / 13 DOI |
| 二元混合外部测试集 | `outputs/b752_mixture/independent_mixture_points.csv` | 55 点 / 5 对 / 1 DOI |
| 密度 / 黏度 | `data/density_v01.csv`、`data/viscosity_v01–v02.csv` | — |
| 离子体系 | `data/ionic_database/`、`outputs/b760_ionic_data/` | — |
| ThermoML 语料 | `data/raw/thermoml_full/`、`data/processed/thermoml_*` | — |
| 外部载体 | `data/external_raw/{combat,craft_epsilon,liquidbenchmark,pubchem_b740}` | — |

## 5. 创新计划进展（本轮）

| 计划项 | 状态 |
|---|---|
| INNOVATION-0 文献查新/竞争表 | **未开始**（待做） |
| INNOVATION-1 独立实验基准 | 已有 2,278 点开发集与 55 点外部集；**新增 30 分子/10 混合体系的目标未启动** |
| INNOVATION-2 极化分解（g_eff 反演） | 未开始（纯液体数据在，但尚未建 g_eff 反演） |
| **INNOVATION-3 非理想混合预测** | **已预注册并完成第一轮 LOBO/LODO/LOMO + 外部检验（见下）** |
| INNOVATION-4 MD 验证 | 未开始 |
| INNOVATION-5 物理信息充分性分级 | 未开始 |
| INNOVATION-6 逆向设计 | 未开始 |

### INNOVATION-3 第一轮结果（`docs/innov3_mixture/INNOV3_RESULTS_20261216.md`）

- 开发集 36 对体系等权 MAE：**Looyenga (α=1/3) 0.7293**（最佳）、Bruggeman 0.7379、
  Lichtenecker 0.8734、CM 1.3129、线性 1.4928。
- **G-I3-A PASS**：Looyenga 相对 Lichtenecker 改善 16.5%，配对 bootstrap 95% CI
  [−0.2449, −0.0592] 不含 0。
- **G-I3-B FAIL**：超额极化模型（ln/CM/Looyenga 三个参考坐标）未超过最佳传统基线
  （最好超额 0.9043 vs 0.7293）。
- **G-I3-C FAIL**：开发选出的 Looyenga 在外部 5 体系上 0.6154 略差于 Lichtenecker 0.6075。
- 记录一个异常：`excess_cm_w0+w1+w2` 外部 0.2695（远好）但 LOBO 1.0839（差）→ 不一致，
  仅作开放问题，不作证据。

## 6. 需要修复 / 阻塞

1. **Git 同步阻塞**：fetch 失败，需换网络/重试/换协议后先合并 `origin/main` 的 1 个
   提交，再推送本地 83 + 本轮新提交。
2. 工作区 ~690 个 CRLF 归一化修改：不提交，需在推送前单独处置（避免把噪声带进新提交）。
3. v7.7 的定时任务 PAUSED、A3 未判定——本轮新计划不改它；如需继续 v7.7 需另行恢复。
4. INNOVATION-1 的独立数据目标（≥30 分子 / ≥10 混合体系）尚未获取。

## 7. 最接近实际成果的路径（决定）

按用户给出的优先级，**先做 INNOVATION-3**（有冻结外部测试集、有明确基线、无需新
DFT），本轮已完成第一轮实现与结果；下一步按预注册的失败项修正模型（例如做
excess 的检验在更多独立数据上、或转向 INNOVATION-2 的 g_eff 反演），不因负结果改判据。
