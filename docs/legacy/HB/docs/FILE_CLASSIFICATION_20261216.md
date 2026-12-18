# 仓库文件分类总表（2026-12-16）

- 范围：`git` 跟踪的全部 **11,654** 个文件；另注 `work/` 本地层（gitignored，约 109,805 个文件）。
- 机读清单：`catalog/file_inventory.csv`（`path, category, subcategory, size_bytes`）、
  `catalog/file_inventory_summary.json`。
- **未移动任何已有文件**：脚本、测试、注册表和 `catalog/` 都引用现有路径；分类以本表与
  `file_inventory.csv` 为准，不改变可复现性。

## 1. 顶层分类总表

| 分类 | 目录 | tracked 文件数 | 内容 |
|---|---|---|---|
| 入口/导航 | 根目录 5 个 md | 5 | `00_START_HERE.md`（人读唯一入口）、`README.md`（脚本生成）、`FINAL_CONCLUSIONS.md`、`计划.md`、`资料导航.md` |
| 计算产物 | `outputs/` | 8,315 | 各周/各 WPB 的输出（见 §2） |
| 交付物 | `deliverables/` | 1,286 | `part1`（893）与 `part2`（393）两套评审交付材料 |
| 文档 | `docs/` | 954 | 阶段报告、周报、handoffs、导航（见 §3） |
| 代码 | `scripts/` | 486 | 生产/分析/验证脚本（见 §4） |
| 测试 | `tests/` | 239 | pytest 测试 |
| 证据 | `evidence/` | 103 | 来源哈希/证据链 |
| 目录/通讯录 | `catalog/` | 83 | 计算通讯录（`index.csv`、`views/`）＋本分类表 |
| 结构 | `structures/` | 57 | 分子结构（xyz 等） |
| 工作层 | `work/` | 56（tracked）+ 本地约 10.9 万 | gitignored 本地层：计算包、原始日志、中间产物；干净克隆没有 |
| 数据 | `data/` | 20 | 元数据、锚点、文献 |
| 源码 | `src/` | 19 | 包源码 |
| 计算分类 | `computations/` | 12 | 新分类骨架（wp0–wp6、recovery、accounting、evidence、_incoming） |
| 配置/冻结协议 | `config/` | 12 | 科学定义、方法冻结 |
| 归档 | `archive/` | 2 | 历史周报等归档 |
| 其它 | 根目录 | 4 | `pyproject.toml`、`.gitignore`、`.gitattributes`、`.env.example` |
| 工具 | `tools/` | 1 | 辅助工具 |

## 2. 计算产物 `outputs/`（8,315）

按阶段/批次分目录（`file_inventory.csv` 的 `subcategory` 即 `outputs/` 下第一级）：

| 批次 | 文件数 | 说明 |
|---|---|---|
| `week15` / `week4` / `week5` / … | 最大 2006（week15） | 历史周次产物（`weekNN` 是工作轮次，不是日历周） |
| `physics_completion` | 721 | 物理补全阶段的当前主目录：ensembles、method_audit、active_learning、cost、explicit_solvation、wpb5_* 扩展、wpb7_20261216 等 |
| `physics_completion_v2` | 154 | 物理补全 v2 相关 |
| `phase2_p1a`、`gate1`、`state_identity`、`decision_state`、`research_master`、`figures` | 63 / … | 其他专项与图表 |
| `week22_hardening`、`week24_corealign`、`week25`、`week33–35` | 10–20 | 后期专项 |
| `_*_scratch`、`_tools` | 少量 | 临时/工具目录 |

> 这一阶段的最终结果（v2）都落在 `outputs/physics_completion/` 下的分目录里（见 §5）。

## 3. 文档 `docs/`（954）

| 子目录 | 文件数 | 内容 |
|---|---|---|
| 根目录 | 105 | 阶段/周报（`00_stage0…` 起）、各类计划与结论报告 |
| `handoffs/` | 608 | 各批次交接报告（含 `wpb5_d3_1_d4_20261211/` 本阶段全部结果与结题） |
| `资料分类导航/` | 164 | 既有资料导航 |
| `assets/` | 70 | 图片等素材 |
| `progress/`、`plans/` | 6 / 1 | 进度与计划 |
| 关键索引文件 | — | `docs/65_repo_layout.md`（骨架图）、`docs/V2_FINAL_ACCEPTANCE_20261216.md`、`docs/index.html` |

## 4. 代码 `scripts/`（486）

| 子路径 | 文件数 | 内容 |
|---|---|---|
| `scripts/wp_production/` | 108 | 旧主干生产脚本（含 `strict_readiness_wiring` 等） |
| `scripts/production/validation/` | 46 | 校验脚本（WPB6 打包、strict 复核等） |
| `scripts/production/analysis/` | 40 | 分析脚本（含 `build_wp5_uncertainty.py`、`run_wp5_AB_replay.py`、本次新增的 `build_wpb7_*.py`、`run_wp5_price_aware_replay.py` 等） |
| `scripts/production/ensembles/` | 36 | 系综构建 |
| `scripts/production/jobs/` | 26 | 作业/解析 |
| `scripts/production/wp3/` | 15 | WP3 计算 |
| `scripts/wp4_li_coordination/` | 13 | Li 配位 |
| `scripts/production/ingest/`、`release/`、`extension/` | 8 / 8 / 4 | 摄入、发布、扩展包 |
| `scripts/v2/` | 2 | v2 脚本 |

注册表：`scripts/production/registry.json`（脚本唯一权属来源）、`scripts/production/SCRIPT_INDEX.md`。

## 5. 本阶段（v2 / WPB）关键文件索引

按工作线列（全部在 `outputs/physics_completion/` 与 `docs/` 下）：

| 工作线 | 关键产物 |
|---|---|
| 主集 48 态 / 系综 | `outputs/physics_completion/ensembles/{production_ensemble_labels.csv, production_ensemble_structures.csv}` |
| 方法审计（WPB1） | `outputs/physics_completion/method_audit/wp1_audit_2026/`、`method_audit/anfreq_paired_audit.md` |
| 排序与不确定性（WPB3 / wp5_v3） | `outputs/physics_completion/active_learning/wp5_v3/`（含 `uncertainty_index.json`、`independent_uncertainty_pairs.csv`）；旧版备份 `wp5_v3_frozen_20261126/` |
| 外部锚点（WPB4） | `outputs/physics_completion/anchor/`（`anchor_source_verification_20261216.{md,json}`、`anchor_tier_summary.csv`）、`outputs/week41/wp4_anchor_comparability.json` |
| 主动学习（WPB5） | `outputs/physics_completion/active_learning/wpb5_full12_20261211/`（`knn_v1/`、`model_v2/`、`price_aware/`）、`outputs/physics_completion/cost/` |
| 扩池 P0–P3 | `outputs/physics_completion/wpb5_p0_extension_20261214/`、`wpb5_p1_li_20261215/`、`wpb5_p2_extension_20261215/`、`wpb5_p3_extension_20261215/`；汇总表 `wpb5_extension_23_molecules_20261216.csv` |
| 显式微溶剂化（WPB6） | `outputs/physics_completion/explicit_solvation/`（含 `liMR_ensemble/CONCLUSIONS_S_LiR_ENS.md`、`tier1_package/...`） |
| WPB7 理论 | `outputs/physics_completion/wpb7_20261216/`（`electronic_features.csv`、`coordination_decomposition.{csv,json}`、`decision_model.json`、`replay_validation.json`、`h701_lofo.json`、`h702_pairs.json`、`h703_policy.json`） |
| 结题 | `docs/V2_FINAL_ACCEPTANCE_20261216.md`、`docs/handoffs/wpb5_d3_1_d4_20261211/FINAL_CLOSURE_20261216.md`、`outputs/physics_completion/final_acceptance_20261216.json` |
| 专项追踪 | `docs/V2_SCIENTIFIC_GAP_CLOSURE_20261216.md`、`docs/V2_UNIFIED_FRAMEWORK_20261216.md`、`docs/WPB7_T0_SOURCE_TAXONOMY_20261216.md`、`docs/WPB7_PREREGISTRATION_20261216.md`、`docs/WPB7_RESULT_T0_T4_20261216.md`、`docs/WPB7_H701_H703_RESULTS_20261216.md`、`docs/WPB7_H702_RESULT_20261216.md` |
| 测试 | `tests/test_wpb7_closure.py`、`tests/test_wpb7_hypotheses.py`、`tests/test_wp6_s_lir_consistency.py`、`tests/test_repo_layout.py`、`tests/test_wpb5_p0_extension.py`、`tests/test_wpb5_cost_basis.py` |

## 6. 本地工作层 `work/`（gitignored，约 109,805 个文件）

- 存放计算包（如 `_pkg_p0_extension`、`_pkg_p2_fourstate`、`_pkg_p3_fourstate`）、取回的
  HPC 日志（`_p2_results/`、`_p2_fix_results/`、`_p3_results/`、`_p1_results/`、`_p0_results/`）、
  原始 ORCA 文件等。
- **不进 git、干净克隆没有**；依赖它的脚本会明确拒绝，测试会带理由跳过。
- `work/` 里只有 56 个 tracked 文件（被强制纳入的小文件），其余均为本地。

## 7. 怎么找

| 想找… | 去哪 |
|---|---|
| 全部文件的类别 | `catalog/file_inventory.csv`（按 `category`/`subcategory` 过滤） |
| 某次计算（按分子/态/方法） | `catalog/views/` 或 `catalog/index.csv` |
| 主集当前数据 | `outputs/physics_completion/ensembles/` |
| 本阶段结论 | `docs/V2_FINAL_ACCEPTANCE_20261216.md`、`docs/handoffs/wpb5_d3_1_d4_20261211/` |
| 脚本位置 | `scripts/production/SCRIPT_INDEX.md`、`scripts/production/registry.json` |
| 冻结协议 | `config/` |
| 交付件 | `deliverables/part1`、`deliverables/part2` |

## 8. 说明

- 本表是**分类**，不是移动：现有文件路径保持不动（测试/注册表/`catalog` 引用它们）。
- 新增分类产物：`catalog/file_inventory.csv`、`catalog/file_inventory_summary.json`、
  本文件。
