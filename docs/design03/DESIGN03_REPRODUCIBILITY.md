# DESIGN-03 REPRODUCIBILITY

- 日期：2026-12-17；分支 `design03`；基线 `design02` `617be6c`。
- 所有计算均在本地 CPU（Windows 11）完成；**无 HPC 作业、无 MD、无网络抓取、无新实验**。

## 1. 环境

| 项 | 值 |
|---|---|
| Python | 3.12.14（`.venv/Scripts/python.exe`） |
| numpy / pandas / scipy | 2.5.3 / 3.0.6 / 1.18.1 |
| scikit-learn | 1.9.1 |
| RDKit | 2026.03.6 |
| OS | Windows-11-10.0.26100 |
| git | 分支 `design03`（从 `design02` 617be6c 切出） |

建议使用仓库自带 `.venv`，不要升级依赖后对比数字。

## 2. 运行顺序（全部从仓库根目录执行）

```bash
PY=.venv/Scripts/python.exe
$PY scripts/design03/audit_baseline.py > outputs/design03/audit_baseline.log 2>&1
$PY scripts/design03/inverse_error_theory.py > outputs/design03/inverse_error_theory.log 2>&1
$PY scripts/design03/error_propagation_matrix.py > outputs/design03/error_propagation_matrix.log 2>&1
$PY scripts/design03/designability_theory.py > outputs/design03/designability_theory.log 2>&1
$PY scripts/design03/min_experiments.py > outputs/design03/min_experiments.log 2>&1
$PY scripts/design03/nonideal_mechanisms.py > outputs/design03/nonideal_mechanisms.log 2>&1
$PY scripts/design03/joint_design.py > outputs/design03/joint_design.log 2>&1
$PY scripts/design03/blind_validation.py > outputs/design03/blind_validation.log 2>&1
$PY scripts/design03/cross_repo.py > outputs/design03/cross_repo.log 2>&1
$PY scripts/design03/bootstrap_summary.py > outputs/design03/bootstrap_summary.log 2>&1
```

依赖关系：`bootstrap_summary.py` 读取 03B/03C/03D/03G 的输出，必须在它们之后运行；
其余脚本相互独立（03B 的 `error_propagation_matrix.py` 仅读 `outputs/design01`；03C 依赖
`design_benchmark_results.csv`；03F 依赖 `outputs/design02/binary_viscosity_candidates.csv`）。

脚本说明：

| 脚本 | 作用 | 主要输出 |
|---|---|---|
| `audit_baseline.py` | 03A 基线审计、δ=σ 定义、多 seed 复现 | `design02_reproduction.csv` 等 |
| `inverse_error_theory.py` | 03B 解析灵敏度、一阶 vs MC、任务精度需求 | `analytic_sensitivity.csv`、`task_precision_requirements.csv` 等 |
| `error_propagation_matrix.py` | 03B 10 种误差模型 × 2 规则 MC | `error_propagation_matrix.csv` |
| `designability_theory.py` | 03C 设计前风险特征、风险—覆盖、消融 | `designability_scores.csv` 等 |
| `min_experiments.py` | 03D 11 种获取策略 × 预算 0/1/3、RK 稳定性 | `acquisition_strategy_benchmark.csv` 等 |
| `nonideal_mechanisms.py` | 03E 过量介电与相互作用分类 | `excess_dielectric_analysis.csv` |
| `joint_design.py` | 03F ε–黏度联合数据/模型/可行域 | `joint_property_dataset.csv` 等 |
| `blind_validation.py` | 03G 4 DOI holdout 冻结/解封评估 | `blind_validation_results.csv` |
| `cross_repo.py` | 03H 身份映射、鲁棒 Pareto、信息缺口 | `cross_repo_identity_map.csv` 等 |
| `bootstrap_summary.py` | DOI 聚类 bootstrap 置信区间（探索性） | `bootstrap_summary.csv` |

注：`audit_baseline.py` 把数据哈希写入 `design02_reproduction.csv`，把多 seed 结果写入
独立的 `multiseed_reproduction.csv`（均覆盖写）。`inverse_error_theory.py` 与
`min_experiments.py` 的随机种子已改为 **SHA-256 派生**（见下），保证跨进程确定。

## 3. 确定性

- 主种子 `20261217`（`numpy.random.default_rng`）。
- 03B 逐任务 MC 种子 = `20261217 + sha256("task_id|rule|delta")[:8] % 10000`。
- 03D 随机策略种子 = `seed(0..4) + sha256(task_id)[:8] % 1000`。
- 03B 误差矩阵使用单一 `default_rng(20261217)` 顺序生成（脚本顺序固定）。
- 03E/03C/03G 无随机性；03A 多 seed 用 `default_rng(1..5)`。
- 03D 的 bootstrap / 03H 无随机性（Pareto 为确定性支配）；`bootstrap_summary.py` 固定
  `default_rng(20261217)`、`n_boot=2000`。
- **注意**：Python 内置 `hash()` 对字符串按进程随机化，因此脚本中不使用它；若改动脚本
  请保持 `stable_seed`/`stable_int` 的 SHA 实现。
- 修种子前后 03B 验证数字有微小变化（corr 0.834→0.833、p10 0.325→0.320）与 03D 随机策略
  命中（0.866→0.862、0.940→0.944）；当前 docs 中的数字均为修复后、当前脚本的输出。

## 4. 测试

```bash
.venv/Scripts/python.exe -m pytest tests/test_design01.py tests/test_design01_1.py \
  tests/test_design02.py tests/test_design03.py -q
```

- 既有 19 个测试（DESIGN-01/01.1/02 契约测试）必须继续通过；
- `tests/test_design03.py` 检查：产物存在与形状、关键数字与门槛、δ=σ 定义、数据哈希、
  回顾性盲测性质、无新实验声明、不修改 DESIGN-02 冻结结果。
- 测试不重跑 MC（只读产物），秒级完成。

## 5. 哈希与兼容性

- 输出/脚本/文档哈希：`docs/design03/SHA256SUMS.txt`（`sha256sum -c` 可校验）。
  注意：哈希按当前 Windows 工作区（CRLF 换行，`core.autocrlf=true`）计算；在 Linux/LF
  检出下文本文件字节不同，需先统一换行或对 `git show HEAD:<path>` 归一化后校验。
- 关键输入哈希（sha256 前 16）：见 `outputs/design03/design02_reproduction.csv` 与
  `DESIGN03_DATA_PROVENANCE.md`。
- 任何上游 `outputs/design01` 或 `outputs/design02` 重生成都会改变输入哈希并可能改变数字；
  本报告绑定当前哈希。
- 运行时依赖：`scripts/design01/mix_utils.py`（`rules`、`rk_basis`、`fit_rk`、`apply_rk`、
  `phi_from_x`）未修改；`tests/test_design01*.py` 覆盖其行为。

## 6. 已知限制

- MC 结果依赖环境版本（浮点/随机数实现）；跨平台重跑可能有末位差异。
- 03G 的 holdout 选择是确定性字典序（最后 4 个 DOI），不是随机划分；重跑结果一致。
- 无 HPC/GPU 依赖；`DESIGN03_HPC_REGISTER.csv` 记录本会话未提交 HPC 作业。
