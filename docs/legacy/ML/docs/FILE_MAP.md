# 项目文件分类

从[项目主页](../README.md)进入。Plan B 按阶段串起方案、脚本和结果，早期研究按[周次与主题](REPORT_INDEX.md)查找。

全量本地计算数据见[数据总目录](../outputs/repository_data_catalog_20261207_final/README.md)和[离线检索页](../outputs/repository_data_catalog_20261207_final/index.html)：按工作包、用途、程序、日志标记、Git状态和SHA256检索，包含被Git忽略的本地研究文件。该目录是整理前冻结的快照；当前物理分组见[数据存放说明](../data/README.md)。来源缓存已按来源、计算中间产物按程序集中存放，旧路径以隐藏目录联接兼容。重复副本、失败和归档保留；文件数不等于合格计算数。

## 按文件用途查找

| 用途 | 目录 | 查找方式 |
| --- | --- | --- |
| 研究框架与执行方案 | [docs/](./)、[framework/](framework/)、[plan_b_v7/](plan_b_v7/) | 框架与方法口径查 framework，Plan B 预注册、方案和分析协议查 plan_b_v7。Week 0–6 文档各有周次目录。 |
| 原始输入、来源与建模数据 | [data/](../data/) | 按下面的数据分层找实验观测、来源、规范表和参考数据。 |
| 可复用 Python 包 | [src/electrolyte_ml/](../src/electrolyte_ml/) | 公共数据处理、模型和评估代码。 |
| 执行、验收与导出 | [scripts/](../scripts/)、[tools/](../tools/) | 阶段子目录按工作包编号查找，通用入口位于 scripts 根目录。 |
| 实验探针与中间产物 | [probes/](../probes/)、[probes/artifacts/](../probes/artifacts/)、[notebooks/](../notebooks/) | probes 根目录存实验入口及同名摘要，artifacts 存表、图与中间产物。 |
| 测试与样例 | [tests/](../tests/)、[tests/fixtures/](../tests/fixtures/) | 按工作包子目录或与被测脚本对应的 test 文件名查找。 |
| 计算结果与正式交付 | [outputs/](../outputs/)、[models/](../models/) | 用下方阶段表定位工作包。模型摘要与本地权重在 models。 |
| 历史报告与研究日志 | [报告索引](REPORT_INDEX.md)、[reports/](../reports/) | 按周次、专题和治理记录查找。直接浏览[周次报告](../reports/weeks/)、[研究专题](../reports/topics/)、[数据来源](../reports/sources/)、[项目台账](../reports/governance/)、[工作日志](../reports/logs/)和[历史装配片段](../reports/archive/)。 |
| 论文、发布与装配 | [paper/](../paper/) | paper_zh_draft 系列为各版正文，_v2_ 开头的是装配片段，release_notes 系列记版本发布。 |
| 环境与仓库配置 | [pyproject.toml](../pyproject.toml)、[environment.yml](../environment.yml)、[CI](../.github/workflows/) | 依赖、命令配置、持续集成与发布规则。 |
| 本地材料 | `config/`、`logs/`、`data/restricted/` | 本地配置、运行排查与受限资料。运行日志在 `logs/runtime/`，排查脚本在 `logs/diagnostics/`，文稿提取文本在 `logs/extracts/`。 |

## 数据分层

| 层级 | 位置 | 内容 |
| --- | --- | --- |
| 初始采集 | [按来源分组](../data/raw/sources/)、[历史备份](../data/raw/_archive/)、[external_raw/](../data/external_raw/) | 原始输入、外部来源快照与本地缓存。NBS等原路径继续通过兼容入口读取；含执行脚本或tracked文件的目录保留原位。 |
| 来源证据 | [external/](../data/external/)、[reference/](../data/reference/) | 外部数据集、来源记录与参考表。 |
| 清洗与派生 | [计算中间产物](../data/interim/calculations/)、[interim/](../data/interim/)、[processed/](../data/processed/) | xTB、ORCA和验证重跑缓存分组存放；清洗中的观测、标准化表、特征和诊断仍保留原建模入口。 |
| 稳定建模入口 | [data/](../data/)、[dielectric_v04.csv](../data/dielectric_v04.csv) | 带版本号的介电常数、黏度与密度数据。 |
| 离子体系 | [ionic_database/](../data/ionic_database/)、[B760 数据审计](../outputs/b760_ionic_data/) | 离子数据库输入及来源、状态和独立性审核结果。 |

## Plan B 研究阶段

关键方案和交付入口

- **v7.7** · [研究计划](plan_b_v7/PLAN_B_v7.7.md) · [阶段报告与验收目录](../outputs/b779_multiscale_evaluation/final/)
- **v7.6** · [执行计划](plan_b_v7/PLAN_B_v7.6.md) · [分析协议](plan_b_v7/V76_ANALYSIS_PROTOCOL.md) · [迁移报告](../outputs/b762_ionic_transfer/TRANSFER_REPORT.md)
- **v7.5.1** · [结案报告](../outputs/b751_closure/COMPLETION_REPORT.md) · [复现说明](../outputs/b751_closure/REPRODUCE.md)
- **v7.5** · [补算计划](plan_b_v7/PLAN_B_v7.5_COMPLETION.md) · [失败诊断](../outputs/b750_completion/failure_diagnostics/FAILURE_ANALYSIS.md)
- **v7.0–v7.4** · [ORCA239 方案](plan_b_v7/PLAN_B_V7_ORCA239.md) · [v7.2 方案](plan_b_v7/PLAN_B_v7.2.md)

### 早期 Plan B 与独立复核

| 用途 | 结果目录 | 执行脚本 | 报告入口 |
| --- | --- | --- | --- |
| 数据准入、冲突与裁决 | [`admission_v2/`](../outputs/admission_v2/) | — | [报告](../outputs/admission_v2/admission_gate_report.md) |
| 仓库与冻结资产审计 | [`b00/`](../outputs/b00/) | [`b00/`](../scripts/b00/) | [报告](../outputs/b00/b00_audit_report.md) |
| 建模数据集与测量冲突 | [`b01/`](../outputs/b01/) | [`b01/`](../scripts/b01/) | [报告](../outputs/b01/b01_gate_status.md) |
| 候选池和排除审计 | [`b04/`](../outputs/b04/) | [`b04/`](../scripts/b04/) | [报告](../outputs/b04/candidate_pool_review.md) |
| 候选池与特征复核 | [`b04_b05_review/`](../outputs/b04_b05_review/) | — | — |
| 特征注册与模型输入 | [`b05/`](../outputs/b05/) | [`b05/`](../scripts/b05/) | [报告](../outputs/b05/model_boundary_report.md) |
| 验证切分与适用域 | [`b07/`](../outputs/b07/) | [`b07/`](../scripts/b07/) | [报告](../outputs/b07/decision_value_report.md) |
| 电子结构对照与关联诊断 | [`b100/`](../outputs/b100/) | [`b100/`](../scripts/b100/) | [报告](../outputs/b100/B100_STAGE1_READINESS.md) |
| B100 复核 | [`b100_review/`](../outputs/b100_review/) | — | — |
| 独立复核与证据回补 | [`confirm_2027/`](../outputs/confirm_2027/) | [`confirm_2027/`](../scripts/confirm_2027/) | — |
| 早期 Plan B 交付与验收 | [`final/`](../outputs/final/) | — | [报告](../outputs/final/B_FINAL_REPORT.md) |

### v7.0–v7.4 · 电子结构、数据与机制

| 用途 | 结果目录 | 执行脚本 | 报告入口 |
| --- | --- | --- | --- |
| ORCA 统一计算与构象结果 | [`b700/`](../outputs/b700/) | [`b700/`](../scripts/b700/) | [报告](../outputs/b700/B700_FINAL_REPORT_v7.md) |
| 原始观测与证据审计 | [`b710_evidence/`](../outputs/b710_evidence/) | [`b710_evidence/`](../scripts/b710_evidence/) | — |
| 外部数据恢复与准入 | [`b720_external_data/`](../outputs/b720_external_data/) | [`b720_external/`](../scripts/b720_external/) | [报告](../outputs/b720_external_data/B720_external_data_recovery_report.md) |
| 来源独立性 | [`b722_source_independence/`](../outputs/b722_source_independence/) | [`b720_external/`](../scripts/b720_external/) | [报告](../outputs/b722_source_independence/B722_source_independence_report.md) |
| 筛选稳健性 | [`b723_screening_robustness/`](../outputs/b723_screening_robustness/) | [`b723_screening/`](../scripts/b723_screening/) | [报告](../outputs/b723_screening_robustness/B723_screening_robustness_report.md) |
| 醚子族复核 | [`b724_ether/`](../outputs/b724_ether/) | [`b724_ether/`](../scripts/b724_ether/) | [报告](../outputs/b724_ether/B724_ether_subfamily_report.md) |
| v7.2 证据评审与主张台账 | [`b725_final/`](../outputs/b725_final/) | [`b725_final/`](../scripts/b725_final/) | [报告](../outputs/b725_final/B725_scientific_evidence_review.md) |
| 机制对照与复现 | [`b730_mechanism/`](../outputs/b730_mechanism/) | [`b730_mechanism/`](../scripts/b730_mechanism/) | — |
| ThermoML 扩展与物性提取 | [`b740_expansion/`](../outputs/b740_expansion/) | [`b740_expansion/`](../scripts/b740_expansion/) | — |

### v7.5–v7.5.1 · 补算与复验

| 用途 | 结果目录 | 执行脚本 | 报告入口 |
| --- | --- | --- | --- |
| 生产补算、失败诊断与科学更正 | [`b750_completion/`](../outputs/b750_completion/) | [`b750_completion/`](../scripts/b750_completion/) | [报告](../outputs/b750_completion/COMPLETION_REPORT.md) |
| v7.5.1 结案与复现 | [`b751_closure/`](../outputs/b751_closure/) | — | [报告](../outputs/b751_closure/COMPLETION_REPORT.md) |
| 电子结构迁移 | [`b751_transfer/`](../outputs/b751_transfer/) | [`b751_transfer/`](../scripts/b751_transfer/) | — |
| 混合物设计与混合规则 | [`b752_mixture/`](../outputs/b752_mixture/) | [`b752_mixture/`](../scripts/b752_mixture/) | — |
| 液相物性与温度匹配 | [`b753_liquid/`](../outputs/b753_liquid/) | [`b753_liquid/`](../scripts/b753_liquid/) | — |
| 四极矩试点 | [`b754_multipoles/`](../outputs/b754_multipoles/) | [`b754_multipoles/`](../scripts/b754_multipoles/) | — |
| 极化 MD 预检 | [`b755_polarizable_md/`](../outputs/b755_polarizable_md/) | [`b755_polarizable_md/`](../scripts/b755_polarizable_md/) | — |

### v7.6 · 离子体系数据与迁移

| 用途 | 结果目录 | 执行脚本 | 报告入口 |
| --- | --- | --- | --- |
| 离子体系数据与来源审计 | [`b760_ionic_data/`](../outputs/b760_ionic_data/) | [`b760_ionic_data/`](../scripts/b760_ionic_data/) | [报告](../outputs/b760_ionic_data/primary_sources_audit.md) |
| 盐体系身份、表示与试点 | [`b761_ionic_representation/`](../outputs/b761_ionic_representation/) | [`b761_ionic_representation/`](../scripts/b761_ionic_representation/) | [报告](../outputs/b761_ionic_representation/IDENTITY_REPORT.md) |
| 离子体系迁移与结案验收 | [`b762_ionic_transfer/`](../outputs/b762_ionic_transfer/) | [`b762_ionic_transfer/`](../scripts/b762_ionic_transfer/) | [报告](../outputs/b762_ionic_transfer/TRANSFER_REPORT.md) |

### v7.7 · 多尺度离子体系

| 用途 | 结果目录 | 执行脚本 | 报告入口 |
| --- | --- | --- | --- |
| 几何与离子身份修复 | [`b770_geometry_remediation/`](../outputs/b770_geometry_remediation/) | [`b770_geometry_remediation/`](../scripts/b770_geometry_remediation/) | [报告](../outputs/b770_geometry_remediation/GEOMETRY_ERRATA.md) |
| 独立数据来源与抽取审计 | [`b771_independent_data/`](../outputs/b771_independent_data/) | [`b771_independent_data/`](../scripts/b771_independent_data/) | — |
| 多构象 ORCA 与预检 | [`b772_multiconformer_orca/`](../outputs/b772_multiconformer_orca/) | [`b772_multiconformer_orca/`](../scripts/b772_multiconformer_orca/) | — |
| 修正特征的迁移评估 | [`b773_corrected_transfer/`](../outputs/b773_corrected_transfer/) | [`b773_corrected_transfer/`](../scripts/b773_corrected_transfer/) | [报告](../outputs/b773_corrected_transfer/A0_A6_PREREGISTRATION.md) |
| 多尺度离子表示 | [`b774_ionic_descriptors/`](../outputs/b774_ionic_descriptors/) | [`b774_ionic_descriptors/`](../scripts/b774_ionic_descriptors/) | — |
| 介电谱与拟合对照 | [`b775_dielectric_spectra/`](../outputs/b775_dielectric_spectra/) | [`b775_dielectric_spectra/`](../scripts/b775_dielectric_spectra/) | [报告](../outputs/b775_dielectric_spectra/B775_FINAL_REPORT.md) |
| 离子液体物性验证 | [`b776_liquid_properties/`](../outputs/b776_liquid_properties/) | [`b776_liquid_properties/`](../scripts/b776_liquid_properties/) | — |
| 离子簇预检 | [`b777_ionic_clusters/`](../outputs/b777_ionic_clusters/) | — | — |
| MD 能力与作业预检 | [`b778_md_preflight/`](../outputs/b778_md_preflight/) | [`b778_md_preflight/`](../scripts/b778_md_preflight/) | — |
| 多尺度评估、阶段报告与验收 | [`b779_multiscale_evaluation/`](../outputs/b779_multiscale_evaluation/) | [`b779_multiscale_evaluation/`](../scripts/b779_multiscale_evaluation/) | [报告](../outputs/b779_multiscale_evaluation/final/COMPLETION_REPORT.md) |

早期 [轮次执行报告](../outputs/archive/round-execution/) 和 [B100 阶段报告](../outputs/b100/reports/) 已按项目阶段归档。

## 文件归位

- 同一工作包沿用相同编号。执行入口放入 `scripts/`，验收和运行结果放入 `outputs/`，科学定义或预注册放入 `docs/`。
- 工作包中的报告、输入表、运行元数据和哈希清单一起保管，便于从报告追到复现所需文件。
- 周次报告和专题报告统一从[报告索引](REPORT_INDEX.md)进入。部分报告在旧脚本、预注册和哈希检查中使用原始路径。它们保留在 reports 根目录，并在报告索引中按题目或周次列出。
