# REPO B 创新计划完成报告（Physics-Sufficiency-Guided Prediction and Design of Electrolyte Solvents）

- 日期：2026-12-17
- 仓库：`LittleAlety/electrolyte-solvent-dielectric-ml`（`main`）
- 说明：本文件总结七个工作包（INNOVATION-0 … INNOVATION-6）的产物与状态，
  以及必须保留的诚实边界。所有数字均可在仓库对应文件复核；未执行/未通过项如实标注。

## 1. 工作包与产物

| 工作包 | 主要产物（repo 内） | 状态 |
|---|---|---|
| INNOVATION-0 文献/竞争基线 | `NOVELTY_MAP.md`、`EXTERNAL_VALIDATION_REPORT.md`(V15–V17) | **DONE（摘要级）**；ACS 全文 403 未核 |
| INNOVATION-1 独立实验基准 | `outputs/innovation/innov1/*`（NBS514 v1 73、benchmark v2 188、全归档扫描 85 体系/25 DOI） | **DONE（有独立性 caveat）** |
| INNOVATION-2 极化分解与 g_eff | `outputs/innovation/innov2/*`（n=79 g_eff、M0–M4、M3=CRAFT-ε、M5 首次尝试） | **DONE（M5 仅 n=2 未收敛）** |
| INNOVATION-3 非理想混合 | `outputs/innov3_mixture/*`、`outputs/innovation/innov3_new_mixtures/*` | **DONE（负结果：无统一最优规则）** |
| INNOVATION-4 MD 机制 | `outputs/innovation/innov4/*`（200 ps–4 ns、种子、有限尺寸、RDF/氢键/扩散） | **PARTIAL**：未收敛；固定电荷低估；可极化 MD BLOCKED |
| INNOVATION-5 物理信息充分性 | `outputs/innovation/innov5/*`（LOFO/家族门控/LODO/共形/风险-覆盖/排序可靠性） | **DONE（原型）** |
| INNOVATION-6 逆向设计 | `CANDIDATE_SOLVENTS.csv`、`MIXTURE_DESIGN_REPORT.md`、`outputs/innovation/innov6/*` | **PARTIAL**：仅筛选；无实验验证；未达 10–20 单分子目标（严格 8 含 1 预测） |

## 2. 必需交付物

| 交付物 | 状态 |
|---|---|
| `RESEARCH_MASTER_PLAN.md` | 存在（§6 状态更新 2026-12-17） |
| `HYPOTHESIS_REGISTER.md` | 存在（§2a–§2i，含撤回与更正） |
| `NOVELTY_MAP.md` | 存在（已更新 CRAFT-ε/Angew 细节） |
| `DATA_PROVENANCE_REPORT.md` | 存在（含修正后扫描数字） |
| `EXTERNAL_VALIDATION_REPORT.md` | 存在（V1–V17） |
| `MIXTURE_DESIGN_REPORT.md` | 存在（§8 CRAFT 排序可靠性/筛选 v2） |
| `CANDIDATE_SOLVENTS.csv` | 存在（12 候选；SCREENING_ONLY） |
| `PREDICTIVE_MODEL_CARD.md` | 存在（M0–M5 行 + caveats） |
| `PUBLICATION_FIGURES/` | 存在（9 张：01–09） |
| `REPRODUCIBILITY_REPORT.md` | 存在（§1–§10；72 tests passed） |

## 3. 关键正结果

1. **数据扩展**：n=79 g_eff 集（原 18）；NBS514 v1 73、benchmark v2 188 新分子；全归档二元混合
   85 体系/25 DOI（修正 Constraint-T 后），20 个新体系（23 组/294 点）可完整评测。
2. **物理分解**：Kirkwood–Fröhlich g_eff 反演可用；M0–M4 基线（n=79 LOOCV：M0 11.04、M1 9.53、
   M2 7.52、M4 6.96）；**M3=CRAFT-ε 4.80**（77 共同分子）为最强基线；其外部结果
   NBS514 v1 2.451 vs M0 6.455、benchmark v2 1.693 vs M0 7.496、COMBAT 3.63 vs 14.90（27 个）。
3. **非理想混合**：dev LOBO Looyenga 0.729 最好；冻结外部与新 20 体系 Lichtenecker 最好
   （但含水体系摩尔线性最好）→ 无统一最优规则；ML 残差增益在 LODO 消失。
4. **MD**：200 ps–4 ns；methanol 2 ns 两种子 17.712/17.121（3.4%）、4 ns 18.582（n_eff 114.8）；
   bromobenzene 1 ns 3.140/3.628、2 ns 3.514（n_eff 43.8）；RDF O–O 0.27 nm、H-bond 0.79/分子、
   D 1.99e-9 m²/s（100 ps）；M5（MD g）methanol 30.9–33.6 vs exp 33.6、bromobenzene 6.16–7.12 vs 5.4。
5. **分级/不确定性**：LOFO（M0 16.23/M1 12.17/M4 8.07）、家族门控、LODO、共形外覆盖
   （M0 92.9%、CRAFT 97.3%）、排序可靠性（CRAFT τ 0.738 vs M0 0.217）。
6. **设计筛选**：COMBAT 12 候选 + 5 二元设计区间；筛选 v2 严格 6+2=8（含 MEIM 预测 ε 33.9）。

## 4. 负结果 / 未达成（必须如实保留）

- **没有任何模型通过预注册的外部 ≥10% 门槛**（G2 FAIL）；CRAFT-ε 仍是我们尚未超过的强基线
  （且其训练集未公开、可能重叠 → 外部数字可能偏乐观）。
- **G5/G6 NOT_ACHIEVED**：候选无预测区间→已补但区间过宽（±18）；无独立实验/盲测。
- **INNOVATION-4 未收敛**：固定电荷力场系统性低估 ε（0.5–0.65×）；bromobenzene 1–2 ns 仍有 ~15% 波动；
  可极化 MD（B755）仍 BLOCKED。
- **INNOVATION-0**：仅摘要/片段级；ACS 全文 403、未逐篇核正文。
- **INNOVATION-1**：NBS514/CORE 同编译（r=0.99995）；benchmark v2 的 21 个开放文献分子来自 W17 提取，
  未重核原始 PDF；MTBE 文献 2.6 vs 4.5 分歧已标注。
- **INNOVATION-3**：新体系均来自同一 ThermoML 归档（不同 DOI），非独立实验。
- **INNOVATION-6**：全部候选为已知溶剂，未作电解液实验验证；纯溶剂物性 ≠ 电解液性能。

## 5. 复现

- 测试：创新相关测试 72 passed（`test_innov*`、`test_md*`、`test_craft*`、`test_mixture*` 等）。
- 见 `REPRODUCIBILITY_REPORT.md` 的命令与哈希（ThermoML 归档 sha256 `231161b5…7ec2` 等）。
- 主要提交记录：`git log --oneline`（到 2026-12-17 的 `main`）。
