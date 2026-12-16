# PREDICTIVE MODEL CARD — REPO B 创新计划（2026-12-16，round 6）

状态：**研究原型，非生产模型**。所有指标来自小样本（n=18–79）内部交叉验证与
3 次外部尝试；**没有任何模型通过预注册的外部 ≥10% 改善门槛**。

## 1. 模型清单

| 模型 | 层级 | 输入 | 输出 | 训练/评估数据 | 主要指标 |
|---|---|---|---|---|---|
| **M0** | L0 结构 | RDKit 10 描述符 + T | ε | n=79 LOOCV；外测 73 NBS514 | LOOCV MAE 11.04；外测 8.46（均值基线 9.67） |
| **M1** | L1 结构+DFT | M0 + DFT 气相 μ + HOMO-LUMO gap | ε | n=79 LOOCV | MAE 9.53（vs M0 Δ −1.51，CI 含 0） |
| **M2** | L2 物理（g=1）| ε∞=n_D²、实验 ρ、DFT μ、T、M | ε（Kirkwood–Fröhlich 解） | n=79（条件场景）| MAE 7.52，bias −6.31 |
| **M4** | L2 预测 g | 结构+μ+gap → log g_eff → 方程反演（需 ρ、n_D） | ε | n=79 LOOCV | MAE **6.96**（vs M1 Δ −2.56，CI 不含 0；vs M2 Δ −0.56，CI 跨 0） |
| **M3** | L2（文献强基线）| SMILES → GFN2-xTB 构象系综 → CRAFT-ε 有效偶极/ε∞ → ε | ε（298.15 K） | 77 共同分子（LOOCV 对照）| **MAE 4.799**；显著优于 M0/M1/M2/M4（配对 CI 均不含 0） |
| **M5** | L3 MD 关联（探索）| MD 的 g_MD + ε∞=n_D²、实验 ρ、DFT μ | ε（Kirkwood–Fröhlich 解）| 2 体系（methanol 2 ns；bromobenzene 1 ns），各 2 seed | 初步（n=2，未收敛）：methanol **30.9–32.0**（exp 33.6）；bromobenzene **6.16–7.12**（exp 5.4）；MD 直接 ε 仅 0.5–0.6× 实验；**不能作为预测结论** |
| **Looyenga / power04 / Bruggeman / Lichtenecker / CM / 线性** | 混合规则 | 纯组分 ε（同 DOI/T）、体积分数 φ、摩尔分数 x | 二元混合 ε(x) | 2,278 点/36 体系/13 DOI LOBO；外部 5 体系 + 1 新体系 | 开发集 Looyenga 0.729、Lichtenecker 0.873；外部 **Lichtenecker 更好** |
| **超额模型** | INNOV3 | P_ref + x(1−x)θ（protic、|ln ε1/ε2|） | 二元混合 ε(x) | 同上 | 未超过最佳传统规则；外部未确认 |

## 2. 适用场景（必须分开报告）

- **结构部署场景**（只有 SMILES/结构+计算描述符）：M0、M1。
- **条件预测场景**（已知纯组分/纯液体实验 ε、或 ρ 与 n_D）：M2、M4、混合规则。
  **不得把条件场景精度当作结构筛选精度**。
- M4 的输入需要实验密度 n_D（ε∞=n_D²），属条件场景。

## 3. 数据与划分

- 单分子：`data/dielectric_v04.csv`（248 行/247 分子）∩ DFT（125 分子）∩ 全归档重采
  密度/折射率（148 分子）∩ μ≥0.2 D → **n=79**（INNOV2 扩展集）。
- 外部单分子：NBS514 73 个 compilation-disjoint 分子（仅 M0 可测）。
- 二元混合：开发 2,278 点/36 体系/13 DOI；预注册冻结外部 55 点/5 体系/1 DOI；
  新发现体系 je9002515 33 点（3 T，post-hoc）。
- 划分单位：LOBO（二元体系）、LODO（DOI）、LOMO（分子）/ LOOCV（单分子）；
  **未做**化学家族分组外部验证。

## 4. 已知失效与限制

1. **外部失败**：Looyenga 相对 Lichtenecker 的开发集优势在冻结外部（0.615 vs 0.607）
   与新体系（4.83 vs 0.527）均未复现；模型排序跨数据集反转。
2. **M0 外部域外失效**：HCN（误差 92.5）、四硝基甲烷（79.8）、硝化甘油（18.8）；
   AD 距离不能识别这些分子（Spearman −0.02）。
3. **g_eff 口径**：Kirkwood–Fröhlich 有效关联参数，ε∞=n_D²、DFT 气相 μ；
   不是真实微观 g；与 MD 的 g 不可直接比较（μ 定义不同）。
4. **条件场景依赖**：M2/M4 依赖实验 ρ、n_D；无 ρ/n_D 时不能使用。
5. **统计功效**：n=79 的 MAE CI 仍宽（M4 [4.0, 11.4]）；多组对比未做多重比较校正。
6. **数据独立性**：NBS514 与 CORE 重叠 121 个分子（r=0.99995），新 73 分子为
   compilation-disjoint、主来源独立性未核实；全归档与本地集高度重叠。
7. **L3/L4**：无匹配 MD 数据（NOT TESTED）；L4 判据仍只有原型，无可靠 AD。
8. **M3=CRAFT-ε 强基线**（round 3）：77 共同分子 MAE 4.799 vs 我们最好 7.03（M4），
   配对 ΔMAE 均显著；其优势主要来自构象系综有效偶极 μ_eff（2×2 归因）；把 μ_eff
   直接搬进我们的模型无效（已吸收取向关联，会与 g_eff 重复计入）。
8b. **CRAFT-ε 外部（2026-12-17）**：NBS514 v1 的 65 个 in-domain 分子上 CRAFT MAE 2.451
    vs 我们 M0 6.455（Δ−4.00 CI [−4.99,−3.06]，52/65 更好）；benchmark v2 的 148 个
    heavy≤12 分子上 CRAFT MAE 1.693 vs M0 7.496（Δ−5.92 CI [−7.99,−4.47]，129/146 更好）。
    **边界**：CRAFT 训练集未公开，benchmark 分子可能部分位于其训练集内（分数可能偏乐观）；
    它仍是我们目前尚未超过的最强基线。见 `EXTERNAL_VALIDATION_REPORT.md` V15/V16。
9. **H 键分层**（round 4）：nonprotic（n=44）g=1 物理模型 MAE 1.89（已基本解决）；
   protic（n=35）所有模型 12–15 都差 → 表面看难点集中于 protic 的 g_eff。
10. **g_eff 的 H 键差异主要是偶极定义产物**（round 7，重要更正）：用 CRAFT-ε 的
   构象系综 μ_eff 归一化后 g_tilde = g_eff·(μ_dft/μ_eff)²，protic/nonprotic 中位
   3.17/1.08（Δ=2.09，CI [0.87,2.63]）→ **1.235/1.231（Δ=0.003）**，log 标准差
   0.892→0.499。**此前“protic g_eff 难预测”的结论要修正为“我们的 g_eff 里混有
   μ 定义误差”**；g_tilde 残差仍不可由 10 个 RDKit 描述符预测（常数中位 0.342 最好，
   ridge 0.392）。要前进需换物理输入（H 键网络/结构因子/MD）。

## 4b. Leave-one-family-out（LOFO）与家族门控（round 11 更新）

- LOFO（n=79，留出整族）：M0 16.23、M1 12.17、M4 8.07（LOOCV 参考 11.04/9.53/6.96）
  → 同分布 LOOCV 显著乐观；物理层级更高者跨族更稳健。
- 家族门控（"家族在训练集出现才接受"，外部 M0）：
  - NBS514 73：接受 54（74%），MAE 6.90（接受全部 8.46），|err|>10 占比 9.3%（17.8%）；
    仍无法阻止同家族 HCN 的 92.5 大误差。
  - COMBAT 8：接受 2（25%），MAE 10.66（接受全部 17.42）。
- 证据文件：`outputs/innovation/innov5/lofo_family_policy.json`。
- 结论：报告模型性能必须同时给 LOFO；家族门控可作为 L4 触发之一，但不能替代子结构级
  与物理合理性检查（ε≥1 等）。

## 5. 不应做出的声称

- 不使用本模型声称任何材料/电解液性能或设计成功；
- **已实测**：CRAFT-ε（M3）在 77 个共同分子上 MAE 4.799，显著优于我们的 M0/M1/M2/M4；
  不得声称我们的结构→ε 模型优于 CRAFT-ε（见 `INNOV2_M3_CRAFT_EPSILON_20261216.md`）；
- 不声称 g_eff 可以跨家族预测，或可解释为真实分子间关联；
- 不将条件场景（ρ、n_D 已知）的精度当作结构筛选精度；
- 不把混合规则（Looyenga）的开发集优势当通用结论；
- 不把 M5 的 30.9–32.0 / 6.16–7.12 当作模型性能：仅 2 个体系、bromobenzene 1 ns 种子差 15%、
  固定电荷力场低估 ε ~0.5×、且 M5 的 MD g 与 DFT μ 口径未统一。

## 6. 复现

脚本：`scripts/innovation/{innov2_expand_g_eff.py, innov2_models_n79.py,
innov5_sufficiency_prototype.py, scan_full_archive_binary_dielectric.py,
scan_full_archive_pure_dielectric.py, evaluate_new_mixture_je9002515.py,
build_nbs514_benchmark.py, evaluate_structure_model_nbs514.py,
make_publication_figures.py}`；混合规则：
`scripts/innov3_mixture/mixture_rules_evaluation.py`。
全部输出在 `outputs/innovation/`、`outputs/innov3_mixture/`；测试 `tests/test_innov*.py`。

## 7. 可调用预测程序（CLI）

`scripts/innovation/predict_dielectric.py`（三种模式，研究原型，不是生产模型）：

```
python scripts/innovation/predict_dielectric.py --smiles "CCO" --mode structure
python scripts/innovation/predict_dielectric.py --smiles "CCO" --mode conditional \
    --mu-d 1.69 --density 789 --n-d 1.361
python scripts/innovation/predict_dielectric.py --smiles "CCO" --mode g-predicted \
    --mu-d 1.69 --gap 7.5 --density 789 --n-d 1.361
```

- `structure` = M0（结构描述符+T→ε）；`conditional` = M2（g=1 物理方程，需实验
  ρ、n_D、DFT μ）；`g-predicted` = M4（预测 log g_eff 再反演）。
- 每个模式打印 `epsilon_hat` 与训练集 LOOCV MAE（M0 11.04 / M2 7.52 / M4 6.96）。
- 测试：`tests/test_predict_dielectric_cli.py`（3 项，通过）。
- 未包含在 CLI 中的模型：CRAFT-ε（M3，外部包）与 MD（M5，无收敛数据）。
