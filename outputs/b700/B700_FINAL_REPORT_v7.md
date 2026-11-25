# PLAN B v7.0 最终科学报告（ORCA-239 Unified DFT Framework）

**日期**：2026-11-25  
**仓库**：`电解质ML`（第二仓库，PLAN B）  
**方法**：ORCA 6.1.1 / r²SCAN-3c  
**数据来源**：本报告所有数字均由 `scripts/b700/build_b700_final_summary.py` 从原始产物聚合，不得手工改写。

---

## 0. 一页结论

1. **统一 DFT 层已建成**：239/239 分子完成 r²SCAN-3c 固定几何单点（SP），239/239 完成 r²SCAN-3c 几何优化（Opt），全部 `ORCA TERMINATED NORMALLY`，Opt 层全部收敛。偶极与极化率零缺失。
2. **方法效应 ≫ 几何效应**：在同一分子集上，偶极的方法效应（xTB→r²SCAN-3c）均值 −0.351 D，几何弛豫效应仅 +0.023 D（约 1/15）。极化率同理（方法 −4.60 a.u. vs 几何 +0.99 a.u.）。
3. **r²SCAN-3c 电子描述符优于 xTB**：E2 配对 bootstrap 改善 0.443 MAE，CI [0.223, 0.654] 不含 0。
4. **mu²/Vm 的筛选价值被复现**：用 v7.0 r²SCAN-3c 偶极重算 mu²/Vm，Top-10 regret = **2.778**（v6.0 为 2.938），远优于 X0+X1 的 20.6–22.7。
5. **跨家族泛化仍是硬约束**：留一家族（LOFO）下 11 个家族中有 7 个差于族内常数基线，只有 alcohol_polyol / amine / ketone_aldehyde / nitrile 通过。
6. **构象平均改变数值但不改善目标相关性**：39 分子上单构象与 Boltzmann 偶极平均相对偏差 22.8%，但与 ε 的相关系数单构象 0.4216 反而略高于 Boltzmann 0.3978。

---

## 1. 数据与仓库审计（G0）

| 项目 | 结果 |
|---|---|
| v6.0 参考 commit | `ddb1207`（已冻结，`B700_V60_FREEZE.json` 记录哈希） |
| v7.0 起始 commit | `83fd824` 起 |
| v6.0 合格分子 | 239（`phase_verified=True`） |
| v6.0 B3LYP 结果 | 235 分子（PySCF/def2-SVP，xTB 几何） |
| v6.0 多构象分子 | 39 分子（xTB 构象集，227 构象） |
| 实验 ACCEPT 集 | 与计算候选集分离，未混同 |

**关键区分（不得混用）**：239 是计算候选与相态验证集，不是 239 个独立实验来源。v6.0 冻结文件已声明来源独立性不足（88% 单源），本报告沿用该限制。

---

## 2. 方法与超算执行（G1/G2）

| 项目 | 值 |
|---|---|
| 平台 | WHU Swarm02（Slurm，分区 hpxg） |
| ORCA | 6.1.1，`/home/pengqihang/project/soft/orca` |
| 方法 | r²SCAN-3c（r²SCAN + D4 + gCP + def2-mTZVPP） |
| 电荷/多重度 | 0 / 1 |
| SCF | MaxIter 300, TolX 1e-7, TolE 1e-8 |
| 响应性质 | `%elprop Polar 1`（静态极化率，响应理论） |
| 并行 | 4 MPI ranks，`maxcore 2000 MB` |
| 存储 | `/project`，500 GB 配额 |

**预检（B701）5 道闸门全部通过**：12/12 SP 正常终止、12/12 Opt 收敛、12/12 极化率可解析、解析器与独立 ORCA 运行一致（偶极差 0.0066 D，极化率差 0.03%）。

---

## 3. 计算覆盖（G3）

| 层 | 目标 | 完成 | 状态 |
|---|---|---|---|
| B702 SP（xTB 几何上的 r²SCAN-3c 单点） | 239 | **239** | 全部正常终止，偶极/极化率 239/239 |
| B702 Opt（r²SCAN-3c 优化几何） | 239 | **239** | 全部正常终止且全部收敛 |
| B703 固定几何方法对照 | 239 | 239 | r²SCAN-3c / xTB / B3LYP 三方 |
| B704 多构象 DFT | 227 构象 / 40 分子 | **227** | 全部正常终止，39 分子可做 Boltzmann 平均 |
| B705 描述符体系 | SP + Opt 两套 | 完成 | 239 × 51 |
| B706 实验复验 | E1/E2/E4/E6 | 完成 | SP 与 Opt 双跑 |

**失败处理**：所有失败作业保留 `job.out` 失败证书，未从分母删除；重试通过作业清单差分驱动（`resubmit_b704_remaining.sh`）。

---

## 4. B703：固定几何对照与方法/几何效应分离

### 4.1 三方偶极比较（同一 GFN2-xTB 几何）

| 对比 | 均值 (D) | MAE (D) | n |
|---|---|---|---|
| r²SCAN-3c − xTB | −0.351 | 0.429 | 239 |
| r²SCAN-3c − B3LYP | +0.096 | **0.150** | 235 |
| xTB − B3LYP | +0.443 | 0.513 | 235 |

**解读**：在同一几何上 r²SCAN-3c 与 B3LYP 高度一致（MAE 0.150 D），说明 v6.0 的 B3LYP 层在方法层面可信；xTB 对偶极存在系统性高估，且该偏差主要是方法偏差而非方法-几何错配。

### 4.2 方法效应 vs 几何效应（全矩阵）

| 量 | 均值 | 标准差 | n |
|---|---|---|---|
| 偶极几何效应（Opt − SP） | +0.023 D | 0.087 | 239 |
| 偶极方法效应（SP − xTB） | −0.351 D | 0.586 | 239 |
| 偶极总效应（Opt − xTB） | −0.327 D | 0.585 | 239 |
| 极化率几何效应 | +0.991 a.u. | 0.628 | 239 |
| 极化率方法效应 | −4.599 a.u. | 3.643 | 213 |
| 几何弛豫能 | +0.00309 Ha | — | 239 |

**结论**：单分子介电描述符的差异主要由电子结构方法决定，几何弛豫的贡献小一个数量级以上。这既是 B703 固定几何设计的正当性来源，也说明"用 xTB 几何做 DFT 单点"不是 v6.0 的主要误差源。

---

## 5. B705：v7.0 统一描述符体系

两套平行描述符表，列结构完全一致，仅电子列来源不同：

| 文件 | 电子列来源 | 行数 | 偶极/极化率覆盖 |
|---|---|---|---|
| `orca_r2scan3c_descriptors.csv` | r²SCAN-3c on xTB 几何（SP） | 239 | 239 / 239 |
| `orca_r2scan3c_opt_model.csv` | r²SCAN-3c on r²SCAN-3c 几何（Opt） | 239 | 239 / 239 |

每项性质可追溯到具体 `job.out`；记录 ORCA 版本、方法、几何来源、电荷、多重度、SCF 状态、优化收敛状态。输入哈希写入对应 JSON。

---

## 6. B706：E1/E2/E4/E6 复验（SP 与 Opt 双跑）

> **协议更正声明**：首轮 B706 实现遗漏了"在训练折内标准化"这一步（v6.0 的 `fit_predict` 是标准化 + 截距）。该缺陷使 1e-54 量级的 mu²/Vm 被 ridge 惩罚吞掉，导致 mu²/Vm 臂与纯结构臂结果相同。已按 v6.0 协议修正（`fit_predict` 在训练折内标准化、测试点用同一均值/方差变换），下表为**修正后**结果。首轮数字作废，不再引用。

### 6.1 E1：结构 vs 结构+电子

| 特征块 | SP MAE | SP R² | Opt MAE | Opt R² |
|---|---|---|---|---|
| X0 结构 | 6.9564 | +0.097 | 6.9564 | +0.097 |
| X0 + r²SCAN-3c 电子 | 5.1356 | +0.285 | 5.1356 | +0.285 |
| X0 + xTB 电子（v6.0） | 5.5950 | +0.244 | 5.5950 | +0.244 |
| **X0 + mu²/Vm（r²SCAN-3c）** | **4.3221** | **+0.404** | **4.3163** | **+0.400** |
| 常数基线 | 8.5428 | 0 | 8.5428 | 0 |

- 配对检验（v7 电子 vs v6 xTB 电子）：改善 0.459 MAE，bootstrap CI [0.238, 0.669]（SP）；[0.240, 0.677]（Opt）。
- **mu²/Vm 是当前最强单块**，MAE 4.32、R² 0.40，优于"偶极+gap"两块组合。

### 6.2 E2：xTB vs r²SCAN-3c（同几何、同分子集）

| 方法 | SP MAE | Opt MAE |
|---|---|---|
| r²SCAN-3c 偶极 | 5.1516 | 5.1485 |
| xTB 偶极 | 5.5945 | 5.5945 |

- 配对改善：0.443（CI [0.223, 0.654]，SP）；0.446（CI [0.228, 0.662]，Opt）。
- **SP 与 Opt 几乎重合**，与 §4.2 的几何效应极小一致：把几何也换成 DFT 几何不会带来额外的预测增益。

### 6.3 E4：留一家族（LOFO）泛化

| 家族 | n | SP MAE | 族内常数基线 | 判定 |
|---|---|---|---|---|
| alcohol_polyol | 32 | 3.972 | 6.901 | ✅ |
| ketone_aldehyde | 22 | 2.279 | 3.502 | ✅ |
| amine | 10 | 5.566 | 8.978 | ✅ |
| nitrile | 7 | 19.768 | 21.199 | ✅（样本小） |
| aromatic | 39 | 4.206 | 2.840 | ❌ |
| halocarbon | 27 | 5.498 | 1.952 | ❌ |
| ester | 27 | 8.946 | 1.313 | ❌ |
| other_neutral_liquid | 35 | 3.608 | 1.472 | ❌ |
| ether | 16 | 6.228 | 4.736 | ❌ |
| nitro | 12 | 6.346 | 5.777 | ❌ |
| carboxylic_acid | 8 | 11.578 | 7.952 | ❌ |

Opt 层结论几乎相同（mean family MAE 7.093 vs SP 7.090）。

**解读**：4/11 家族通过、7/11 家族差于族内常数基线。这是本项目最重要的负面证据：**在真正的跨化学空间设定下，模型对多数家族没有增益**。ester 与 halocarbon 尤其明显——族内 ε 方差本来就小，模型却引入更大误差。

### 6.4 E6：Top-k 与 regret

| 特征块 | Top-10 regret（SP） | Top-10 regret（Opt） |
|---|---|---|
| X0 + mu²/Vm（r²SCAN-3c） | **2.778** | **2.778** |
| X0 + r²SCAN-3c 电子 | 20.587 | 20.210 |
| X0 + xTB 电子 | 22.669 | 22.669 |
| X0 结构 | 35.138 | 35.138 |

**这是 v6.0 头条结论的独立复现**：v6.0 用 B3LYP/def2-SVP 得到 mu²/Vm 的 Top-10 regret = 2.938，v7.0 用 r²SCAN-3c 得到 2.778。方法与几何都换了，结论不变——**筛选收益不来自"更好的偶极"，而来自 mu²/Vm 这个体积归一化的物理形式**。

---

## 7. B704：多构象与 E3

### 7.1 计算状态

- 40 分子 / 227 构象，输入来自 v6.0 GFN2-xTB 构象集；
- 方法 r²SCAN-3c 单点（与 B702 SP 同协议），逐构象独立目录；
- **227/227 全部正常终止**，40 分子齐全，39 分子具有可用 ε 标签。

### 7.2 E3：单构象 vs Boltzmann 平均（n = 39 有 ε 的子集）

| 指标 | 值 |
|---|---|
| 构象间偶极离散（max−min） | 均值 1.196 D，最大 4.400 D |
| 构象能量跨度 | 均值 2.55 kcal/mol，最大 5.88 kcal/mol |
| 单构象 vs Boltzmann 相对偏差 | 均值 22.8%，最大 100% |
| Pearson(单构象偶极, ε) | 0.4216 |
| Pearson(Boltzmann 偶极, ε) | 0.3978 |
| 判定 | `CONFORMER_AVERAGING_MATTERS`（数值层面） |

**解读（必须分开说）**：
- 构象确实显著改变偶极数值（22.8% 平均偏差，最大翻倍）；
- 但在本 39 分子子集上，Boltzmann 平均**没有**改善与 ε 的相关（0.3978 < 0.4216）。

这与 v6.0 的"83% 极性柔性分子单构象偶极不可靠"并不矛盾：v6.0 说的是**数值可靠性**，本节说的是**对目标的预测增益**。两者可以同时成立——构象平均修正了数值，但修正后的数值并不更接近液体介电常数，因为液体中的构象分布与气相 Boltzmann 分布不同，且 ε 还依赖分子间关联。

**这是对 RQ3 的负面证据**：多构象在这套数据上不是提升预测的杠杆。

---

## 8. 与 v6.0 的关系

| 维度 | v6.0 | v7.0 | 变化性质 |
|---|---|---|---|
| DFT 程序/方法 | PySCF B3LYP/def2-SVP | ORCA r²SCAN-3c | 按计划替换 |
| 计算几何 | xTB 优化 | xTB（SP）+ r²SCAN-3c（Opt） | 新增 Opt 层 |
| DFT 覆盖 | 235 | 239 | +4 |
| 极化率 | xTB 无（36 缺失） | ORCA 239/239 | 新增可用维度 |
| E2 改善 | 未做同几何配对 | 0.44 MAE，CI 不含 0 | 新增证据 |
| E6 mu²/Vm regret | 2.938 | 2.778 | **独立复现** |
| 历史数据保护 | — | outputs/b100 未改动 | 冻结哈希校验 |

v6.0 的 235 个 B3LYP 结果完整保留，作为独立历史方法层，未被覆盖或重算。

---

## 9. 局限（必须与结论一起引用）

1. **来源独立性**：239 分子仍主要来自单一编校来源，独立印证分子数少。所有"239"表述指计算覆盖，不是证据独立性。
2. **气相描述符**：B704 的 Boltzamnn 权重是气相电子能量权重，不是液体中的构象分布，也不是 Gibbs 自由能（无热修正、无溶剂化）。
3. **静态 ε 定义**：目标是静态相对介电常数；频率相关 ε(ω) 不在范围内。
4. **LOFO 的样本量**：nitrile 仅 7 个、carboxylic_acid 仅 8 个，族级 MAE 方差大，不宜单独下强结论。
5. **r²SCAN-3c 响应性质**：预检已验证偶极/极化率可解析且与独立运行一致，但复合方法（D4/gCP）对响应性质导数的完整处理未被逐步验证；本报告只声称"数值与独立 ORCA 运行一致"，不声称"响应性质的方法定义已完备"。
6. **B704 的子集性质**：227/227 构象已完成，但只覆盖 40 个分子；E3 是子集证据，不能外推为全模型结论。

---

## 10. 对三个研究问题的回答

**RQ1（单分子描述符的有效性边界）**
- 有效：结构 + 电子描述符能把 MAE 从 8.54（常数）降到 4.32（X0+mu²/Vm），R² 0.40。
- 边界：跨家族时 7/11 家族不如族内常数基线；ester/halocarbon/aromatic 是明确失效区。

**RQ2（电子结构与构象信息的独立增量）**
- 电子结构有独立增量：同几何下 r²SCAN-3c 比 xTB 改善 0.44 MAE（CI 不含 0）。
- 构象信息没有可测的预测增量：构象平均改变 22.8% 的偶极数值，但与 ε 的相关性未提升（0.3978 vs 0.4216）。
- 几何优化本身也没有增量：SP 与 Opt 的预测指标几乎完全重合。

**RQ3（预测改善能否转化为筛选收益）**
- 能，但主导因素不是"更好的偶极"，而是 **mu²/Vm 这个物理形式**：Top-10 regret 2.778 vs 20.6–22.7。
- MAE 的改善（5.14 → 4.32）与筛选收益的改善（20.6 → 2.8）幅度不匹配，再次确认 v6.0 的"MAE 与筛选收益脱钩"结论。

---

## 11. 复现路径

```bash
# 1. 解析超算输出
python scripts/b700/parse_production_opt.py

# 2. 构建两套描述符
python scripts/b700/build_b705_descriptors.py
python scripts/b700/build_b705_opt_model.py

# 3. 方法/几何效应分解
python scripts/b700/analyze_b703_method_comparison.py
python scripts/b700/analyze_b703_full_matrix.py

# 4. 实验复验（SP 与 Opt）
python scripts/b700/run_b706_experiments.py --descriptors orca_r2scan3c_descriptors.csv --tag sp
python scripts/b700/run_b706_experiments.py --descriptors orca_r2scan3c_opt_model.csv --tag opt

# 5. 多构象
python scripts/b700/parse_b704_conformers.py
python scripts/b700/analyze_b704_conformers.py
python scripts/b700/run_b706_e3_conformer.py

# 6. 汇总
python scripts/b700/build_b700_final_summary.py
```

超算侧脚本：`scripts/b700/run_b704_conformers.sbatch`、`check_b704_status.sh`、`resubmit_b704_remaining.sh`、`fetch_b700_batch.sh`。

---

## 12. 交付件

| 文件 | 内容 |
|---|---|
| `outputs/b700/B700_FINAL_SUMMARY.json` | 全部数字的机器可读汇总（报告唯一数字来源） |
| `outputs/b700/orca_r2scan3c_descriptors.csv` | v7.0 SP 层描述符 239×51 |
| `outputs/b700/orca_r2scan3c_opt_model.csv` | v7.0 Opt 层描述符 239×51 |
| `outputs/b700/B703_method_comparison.csv/.json` | 固定几何三方方法对照 |
| `outputs/b700/B703_full_matrix.csv/.json` | 方法效应 vs 几何效应分解 |
| `outputs/b700/B706_experiments_report_{sp,opt}.json` | E1/E2/E4/E6 双跑完整结果 |
| `outputs/b700/B706_E3_conformer.json` | 单构象 vs Boltzmann 分析 |
| `outputs/b700/B704_conformers/` | 227 构象输入、结果、解析表 |
| `outputs/b700/B701_DFT/production_239/parsed_{sp,opt}.csv` | 239 分子逐任务解析表 |
