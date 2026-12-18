# DESIGN-04 REPRODUCIBILITY

- 日期：2026-12-17；分支 `design04`（基线 `design03@0e048bc`）。
- 环境：Windows 11；`.venv/Scripts/python.exe`（Python 3.12.14；numpy 2.5.3、pandas 3.0.6、
  scipy 1.18.1、scikit-learn 1.9.1、RDKit 2026.03.6、matplotlib 3.11.2）。
- 全部在本地 CPU 完成；**无 HPC 作业、无 MD、无新实验、无网络数据抓取进入数值结果**。
- 主种子 `20261217`；涉及随机性的脚本使用 SHA-256 派生逐任务种子（跨进程确定）；
  无 Python 内置 `hash()` 用于种子。
- 输出/脚本/文档/图哈希：`docs/design04/SHA256SUMS.txt`（按当前 Windows checkout CRLF 计算；
  跨平台请先统一换行）。输入哈希见 `DESIGN04_DATA_PROVENANCE.md` 与
  `outputs/design04/cross_repo/cross_repo_audit.json`。

## 1. 运行顺序（从仓库根目录）

```bash
PY=.venv/Scripts/python.exe
$PY scripts/design04/common_data.py                 # 统一 dev/test 帧 + dev 任务
$PY scripts/design04/audit_design03.py              # WP04A 审计
$PY scripts/design04/error_theory.py                # WP04B 理论 + 误差矩阵 + D4-G1
$PY scripts/design04/risk_model.py                  # WP04B 风险/校准（D4-G3）
$PY scripts/design04/nonideal_models.py             # WP04C M0–M8
$PY scripts/design04/viscosity_data.py              # WP04D 数据分层
$PY scripts/design04/viscosity_models.py            # WP04D 模型/H403/联合（依赖上一步）
$PY scripts/design04/acquisition_conformal.py       # WP04E 获取 + 共形 + 命中概率
$PY scripts/design04/cross_repo_ablation.py         # WP04F A0–A7 消融（约 9 分钟）
$PY scripts/design04/evaluate_multiproperty.py      # WP04G 联合设计评估（依赖 WP04D）
$PY scripts/design04/freeze_candidates.py           # WP04I 冻结 + 回顾性评分（依赖 WP04D/G）
$PY scripts/design04/make_figures.py                # 图（依赖以上输出）
```

说明：
- `nonideal_models.py` / `cross_repo_ablation.py` / `acquisition_conformal.py` 只依赖
  `outputs/design01`、`outputs/design04/common`（或自身读取 design01 冻结数据）；可与其他
  独立脚本并行，但为可重复性请按上表顺序。
- `error_theory.py` 依赖 `common/dev_tasks.csv`；`risk_model.py` 同样依赖 common 帧与 dev 任务；
- `multiproperty_design.py` 是库/CLI，被 `evaluate_multiproperty.py` 与
  `freeze_candidates.py` 导入；不需要单独运行（演示命令见 `MULTIPROPERTY_DESIGN_REPORT.md`）。

## 2. 确定性

- `common_data.py`：确定性任务构造（与 DESIGN-01 规则一致）。
- WP04A：确定性；有限差分步长固定。
- WP04B：`stable` 种子来自 `zlib.crc32` 或 `hashlib.sha256`；`bootstrap` 固定 2,000 次；
  误差矩阵/场景 MC 固定种子逐 (task, rule, scenario) 派生。
- WP04C/D/F/G：所有 bootstrap/CV 固定种子；模型超参数按分组 CV 在 dev/训练内选择，
  不使用测试集调参；`viscosity_models.py` 用 DOI/pair 与测试集不相交的数据训练。
- WP04E：固定种子与逐任务 SHA 派生；2,000 次 DOI 聚类 bootstrap。
- 重复运行可能有浮点末位/平台差异；关键输出哈希以本机当前输出为准。

## 3. 自动化测试

```bash
.venv/Scripts/python.exe -m pytest tests/test_design01.py tests/test_design01_1.py \
  tests/test_design02.py tests/test_design03.py tests/test_design04.py -q
```

- 既有 33 个测试继续通过（契约测试）；新增 `tests/test_design04.py` 覆盖：
  16 项规定交付物存在；D4-G0…G9 与历史负结果；审计 findings/有限差分；WP04B 验证与
  D4-G1 场景；风险模型关键值；M0–M8 与 D4-G2 FAIL；黏度分层/联合/H403；获取与共形；
  跨仓库 A0–A7；多物性程序 API 与冻结候选；MD BLOCKED；查新来源；图存在。
- 测试只读产物（除一个多物性 API 冒烟调用），秒级完成。

## 4. 主要运行时间（本机，参考）

| 脚本 | 约时间 |
|---|---:|
| common_data / audit_design03 | < 1 min / ~1 min |
| error_theory（含 4 场景 MC + 10×2 修正误差矩阵） | ~5–10 min |
| risk_model | ~1 min |
| nonideal_models（含 1,737×多个模型的 DOI-cluster bootstrap） | ~15–25 min |
| viscosity_data + viscosity_models | ~10–15 min（含多次 bootstrap） |
| acquisition_conformal（2,000 bootstrap × 策略 × 0–3 预算 + 共形） | ~10–20 min |
| cross_repo_ablation | ~8.7 min（脚本记录 519 s） |
| evaluate_multiproperty / freeze_candidates / make_figures | < 1 min / < 1 min / ~10 s |

## 5. 已知限制

- `inverse_error_theory` 的 D4-G1 场景使用**残差池**（CRAFT/M0 端点在测试纯组分上的残差，
  5/95 截尾）；这是理论评估的误差分布，不是可部署校准，也不是前瞻实验。
- 误差矩阵/验证样本量有限（435 任务子样本；10 模型 × 2 规则全 1,737 任务重算耗时但已做）；
- 黏度 Tier A 只有 1 个内点（其余 48 为端点），因此 Tier A 指标几乎由端点决定；
- dev 与 test 分布不同（失败率 0.144 vs 0.443；test max ε 169.76 vs dev 79.98），
  这是 D4-G3 校准失败的主要原因；
- 第一仓库 handoff 文件是只读副本；原仓库 HEAD 已到 2.2 (`c21d441`)，本工作使用 2.1 WP1
  表（哈希已记录）；若原仓库更新需重跑 WP04F；
- 新增 5 个图在 `docs/design04/figures/`（PNG 200 dpi + SVG），由 `make_figures.py` 生成。
