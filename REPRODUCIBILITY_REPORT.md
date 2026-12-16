# REPRODUCIBILITY REPORT — REPO B 创新计划（截至 2026-12-16，round 14）

**仓库**：`electrolyte-solvent-dielectric-ml`（`main`），基线提交 `3c561c6`（本报告写下时）。
**工作根目录**：`E:\Claude Code\电解质ML\电解质ML`。
**说明**：本报告记录截至当前所有创新计划分析的输入、脚本、命令、测试与已知缺口。
          未运行/无法复核的项目已明确标注。

## 1. 环境

| 环境 | 组件 | 版本 |
|---|---|---|
| 主分析（`python`） | Python / numpy / pandas / rdkit / scikit-learn / matplotlib / scipy | 3.10.11 / 1.26.4 / 2.1.4 / 2026.09.2 / 1.7.2 / 3.7.5 / 1.15.3 |
| MD（`E:/conda_md/python.exe`）| OpenMM / openff-interchange / rdkit | 8.6.1 / 0.5.5 / 2026.09.2 |

（OpenMM 在 `Reference`/`CPU`/`OpenCL` 平台可用；CPU 平台用于本报告 MD。）

## 2. 数据输入（sha256 前缀）

| 文件 | sha256 (前 16) |
|---|---|
| `data/dielectric_v04.csv` | `e046a3831630e36a` |
| `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | `5148e4189df0f7d3` |
| `outputs/b752_mixture/independent_mixture_points.csv` | `d6a018543349ace2` |
| `data/processed/nbs514_structure_candidates.csv` | `a787c39f0bd96d2d` |
| `outputs/b100/dft_descriptors_b100.csv` | `41228de41222c1c2` |
| `data/external_raw/combat/data.csv` | `e38be2eff1995420` |
| `data/raw/thermoml_full_dl/Thermoml_full.tgz`（gitignored）| `231161b5e443dc1a…`（完整：`231161b5e443dc1ae0e5da8429d86a88474cb722016e5b790817bb31c58d7ec2`）|

其他重要派生文件：`outputs/innovation/innov1/termoml_binary_dielectric_candidates.csv`（修正后
3,737 行/85 体系/25 DOI）、`outputs/innovation/innov2/archive_density_ri_records.csv`
（59,735 条）、`outputs/innovation/innov2/innov2_expanded_g_eff.csv`（79 分子）、
`outputs/innovation/innov1/nbs514_open_benchmark_v2.csv`（188 分子）等。

归档下载：`data/raw/thermoml_full_dl/`（gitignored；重新获取后需核对上面的 sha256）。

## 3. 脚本 → 输出 一览

| 主题 | 脚本（`scripts/innovation/` 或 `scripts/innov3_mixture/`）| 主要输出 |
|---|---|---|
| INNOV1 全归档纯液体 ε 扫描 | `scan_full_archive_pure_dielectric.py` | `outputs/innovation/innov1/termoml_pure_dielectric_*` |
| INNOV1 全归档二元混合 ε 扫描（修正后，含 Constraint-T）| `scan_full_archive_binary_dielectric.py` | `termoml_binary_dielectric_*`（3,737 行）|
| INNOV1 NBS514 基准 v1 | `build_nbs514_benchmark.py` | `nbs514_independent_benchmark_v1.*` |
| INNOV1 M0→NBS514 外部 | `evaluate_structure_model_nbs514.py` | `structure_model_on_nbs514.*` |
| INNOV1 COMBAT 外部（V7）| `combat_external_check.py` | `combat_m0_*` |
| INNOV1 基准 v2（188 分子）| `build_benchmark_v2.py` | `nbs514_open_benchmark_v2.*`、`m0_on_benchmark_v2.*` |
| INNOV2 density/RI 抽取 | `extract_archive_density_ri_core.py` | `outputs/innovation/innov2/archive_density_ri_*` |
| INNOV2 g_eff 扩展 | `innov2_expand_g_eff.py` | `innov2_expanded_g_eff.*` |
| INNOV2 n=79 模型 | `innov2_models_n79.py` | `innov2_models_n79.json` |
| INNOV3 混合规则（开发集）| `scripts/innov3_mixture/mixture_rules_evaluation.py` | `outputs/innov3_mixture/*` |
| INNOV3 新体系 je9002515 | `evaluate_new_mixture_je9002515.py` | `outputs/innovation/innov1/je9002515_new_mixture_eval.*` |
| INNOV3 修正后新二元体系 | `evaluate_new_mixture_systems_v2.py` | `outputs/innovation/innov3_new_mixtures/*` |
| INNOV4 MD 预检（甲醇/溴苯）| `innov4_md_small.py`（conda_md）→ `innov4_analyze_md.py` | `outputs/innovation/innov4/*` |
| INNOV5 不确定性/风险覆盖 | `innov5_sufficiency_prototype.py` | `outputs/innovation/innov5/innov5_sufficiency_prototype.json` |
| INNOV5 LOFO/家族门控 | `innov5_lofo_policy.py` | `outputs/innovation/innov5/lofo_family_policy.json` |
| 化学家族（共享）| `family_analysis.py` | `outputs/innovation/innov1/family_analysis.*` |
| INNOV6 初步筛选/混合设计 | `innov6_screen.py` | `CANDIDATE_SOLVENTS.csv`、`MIXTURE_DESIGN_REPORT.md`、`outputs/innovation/innov6/*` |
| 图 | `make_publication_figures.py` | `PUBLICATION_FIGURES/*.png` |

## 4. 重跑命令（示例顺序）

```bash
# 0) 环境与测试
python -m pytest tests/test_innov3_mixture.py tests/test_innov1_scan.py \
  tests/test_innov1_nbs514.py tests/test_innov2_expansion.py tests/test_innov2_models_n79.py \
  tests/test_innov5_prototype.py tests/test_combat_external.py tests/test_family_analysis.py \
  tests/test_deliverables_round6.py tests/test_innov4_md_pair.py tests/test_innov6_screen.py \
  tests/test_innov5_lofo.py tests/test_benchmark_v2.py tests/test_new_mixture_external.py -q

# 1) 全归档扫描（约 5 分钟, tar 189 MB）
python scripts/innovation/scan_full_archive_binary_dielectric.py \
  --tgz data/raw/thermoml_full_dl/Thermoml_full.tgz
python scripts/innovation/scan_full_archive_pure_dielectric.py \
  --tgz data/raw/thermoml_full_dl/Thermoml_full.tgz

# 2) INNOV1 基准/外部
python scripts/innovation/build_nbs514_benchmark.py
python scripts/innovation/evaluate_structure_model_nbs514.py
python scripts/innovation/combat_external_check.py
python scripts/innovation/build_benchmark_v2.py

# 3) INNOV2
python scripts/innovation/extract_archive_density_ri_core.py --tgz data/raw/thermoml_full_dl/Thermoml_full.tgz
python scripts/innovation/innov2_expand_g_eff.py
python scripts/innovation/innov2_models_n79.py

# 4) INNOV3
python scripts/innov3_mixture/mixture_rules_evaluation.py
python scripts/innovation/evaluate_new_mixture_je9002515.py
python scripts/innovation/evaluate_new_mixture_systems_v2.py

# 5) INNOV4 (conda_md has OpenMM 8.6.1)
"E:/conda_md/python.exe" scripts/innovation/innov4_md_small.py \
  --config outputs/innovation/innov4/md_pair_methanol_bromobenzene.csv \
  --out outputs/innovation/innov4/md_pair_200ps.json --n-molecules 120 \
  --production-ps 200 --equil-ps 30 --seeds 20261216 --save-series
python scripts/innovation/innov4_analyze_md.py

# 6) INNOV5 / 家族 / INNOV6
python scripts/innovation/family_analysis.py
python scripts/innovation/innov5_sufficiency_prototype.py
python scripts/innovation/innov5_lofo_policy.py
python scripts/innovation/innov6_screen.py
python scripts/innovation/make_publication_figures.py
```

## 5. 测试状态（本轮实测）

上述 14 个创新相关测试文件 → **45 passed**（2026-12-16）。
（仓库其他测试不在本报告范围。）

## 6. 已知缺口 / 未完成（如实记录）

| 项目 | 状态 |
|---|---|
| INNOVATION-0 六篇竞争文献 | 仅摘要/检索片段级（ACS 403；CRAFT-ε/Nature MI 未逐条全文核验）|
| INNOVATION-1 新二元体系（目标 ≥10）| 修正后全归档新增 49 体系；20 个可完整评测（多为 ThermoML 同源）|
| INNOVATION-1 新分子（目标 ≥30）| v1 73 + v2 188（其中 167 同 NBS514 编译；21 开放文献/PubChem 来自 W17 提取，未重新核对原文）|
| INNOVATION-2 M3 CRAFT-ε | **NOT RUN**（缺 xtb 构象记录）|
| INNOVATION-2 M5 MD 增强 | **NOT RUN**（无匹配中性 MD 数据）|
| INNOVATION-4 MD | 仅 200 ps 预检；n_eff 8.5/15.1，**未收敛**；无有限尺寸/无 RDF/无扩散 |
| INNOVATION-6 | 初步筛选演示；COMBAT 数据冲突 NMA/ACN；无实验验证 |
| 独立外部验证 | **目前没有任何模型通过预注册 ≥10% 门槛**（见 EXTERNAL_VALIDATION_REPORT） |

## 7. 数据许可与再分发

- ThermoML 归档：NIST/TRC 开放档案；原始 tgz 不入 git（.gitignore）。
- NBS Circ. 514：US Government public domain。
- COMBAT：见 `data/external_raw/combat/LICENSE`。
- 开放文献提取（open_data_eps/eps2）：CC BY 4.0 / CC0（逐行 license 字段）。
- PubChem PUG-View：PubChem public domain。

## 8. 提交记录（创新计划相关，近期）

- `3c561c6` INNOV3 corrected archive scan (Constraint-T) + 20 new systems external eval
- `382d495` INNOV1 benchmark v2 (188 molecules)
- `421fa20` INNOV5 LOFO + family gate
- `6c10ca3` INNOV6 preliminary screening
- `5840c06` INNOV4 MD preflight
- `321228f` INNOV1/5 family analysis
- `0bd0fc6` COMBAT external check (V7)
- `c77859e` Round 6 deliverables
- `f082a59` INNOV5 prototype
- `505fd4d` INNOV1 NBS514 benchmark v1
- `f169620` INNOV2 n=79 models
- `a5faef4` INNOV2 g_eff expansion n=18→79
