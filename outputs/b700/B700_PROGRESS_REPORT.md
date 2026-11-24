# PLAN B v7.0 执行进展报告

**生成时间**: 2026-11-24  
**仓库**: `E:\Claude Code\电解质ML\电解质ML`  
**当前 commit**: `35388c8` (B702 SP层完成)  
**HEAD**: `35388c8`

---

## 一、已完成工作

### G0：仓库与数据审计 ✅
- Git 状态：`main` 分支，本地领先 4 commits，工作区干净
- 分子注册表：428 行，239 phase_verified，208 has_xtb
- 实验数据：`dielectric_v04.csv` 248 行，240 model_ready
- v6.0 冻结产物完好：13 个交付件，含 dft_descriptors、xtb_descriptors、model_matrix

### G1：12 分子 ORCA 技术预检 ✅
- ORCA 6.1.1 安装确认：`/home/pengqihang/project/soft/orca`
- 12 分子 SP + Opt 全部通过（5 道预检闸门）
- 解析器 fixture 验证：偶极 4.0547 vs 4.0613（差 0.0066），极化率 26.82 vs 26.81（差 0.03%）
- 方法冻结：`B701_DFT/method_freeze_v2.json`

### G2：生产资源与输入冻结 ✅
- ORCA 6.x + r²SCAN-3c 方法冻结
- 239 分子输入生成完毕（SP + Opt）
- Slurm 批量提交脚本就绪

### B702 SP 层 ✅
- **239/239 全部完成**，parsed_sp.csv 含偶极、极化率、能量
- 覆盖：dipole 239/239，polarizability 239/239，terminated_normally 239/239

### B702 Opt 层 🔄
- **170/239 已完成**（4 作业运行中，3 作业排队）
- 作业 8 已运行 2h29m（大分子优化，12h walltime 限制）
- 其余作业正常推进

### B703：固定几何单点对照 ✅
- **239 分子**，三种方法在同一 GFN2-xTB 几何上比较
- 偶极比较（D）：
  - r2SCAN-3c vs xTB：mean=-0.35, MAE=0.43（r2SCAN-3c 系统性偏低）
  - r2SCAN-3c vs B3LYP：mean=+0.10, MAE=0.15（**两者高度一致**）
  - xTB vs B3LYP：mean=+0.44, MAE=0.51（xTB 高估偶极）
- 家族分析：卤代烃 xTB 高估最严重（-0.85 D），nitrile 方向相反

### B704：多构象输入准备 ✅
- 40 分子，227 个构象
- 输入文件已全部生成并上传至 `/project/pengqihang/b700/B704/`
- 等待 hpxg 队列资源释放后提交

### B705：统一描述符体系 ✅
- `orca_r2scan3c_descriptors.csv`：239 行 × 51 列
- 覆盖：dipole 239/239，polarizability 239/239，mu²/Vm 239/239，alpha/Vm 239/239
- 14 个化学家族

### B706：E1/E2/E4/E6 实验 ✅

#### E1：结构描述符 vs 电子描述符

| 特征块 | MAE | R² | Top-10 Regret | λ |
|--------|-----|-----|---------------|---|
| X0 结构 | 6.6332 | +0.044 | 34.81 | 10 |
| X0 + r2SCAN-3c | 4.8906 | +0.297 | 32.91 | 100 |
| X0 + xTB (v6) | 5.2338 | +0.278 | 33.23 | 100 |
| X0 + μ²/Vm | 6.6332 | +0.044 | 34.81 | 10 |

- **配对检验**：r2SCAN-3c 比 xTB 改善 MAE 0.34（bootstrap CI [0.11, 0.57]，**统计显著**）
- 电子描述符提供独立增益，R² 从 0.04 提升到 0.30

#### E2：xTB vs r2SCAN-3c（同几何同分子集）

| 方法 | MAE | R² | beats_const |
|------|-----|-----|-------------|
| r2SCAN-3c | 4.8747 | +0.304 | ✅ |
| xTB | 5.1963 | +0.287 | ✅ |

- **配对检验**：r2SCAN-3c 改善 MAE 0.32（CI [0.08, 0.55]，99.5% bootstrap 样本为正）
- **结论**：r2SCAN-3c 电子描述符显著优于 xTB

#### E4：Leave-One-Family-Out

| 家族 | n | MAE | 常数基线 | 判断 |
|------|---|-----|---------|------|
| aromatic | 39 | 2.34 | 2.84 | ✅ 优于基线 |
| alcohol_polyol | 32 | 3.96 | 6.90 | ✅ 大幅优于 |
| halocarbon | 27 | 3.50 | 1.95 | ⚠️ 差于基线 |
| ketone_aldehyde | 22 | 2.79 | 3.50 | ✅ 优于基线 |
| ester | 27 | 7.69 | 1.31 | ❌ 显著差于基线 |
| nitrile | 7 | 17.55 | 21.20 | ⚠️ 样本太小 |
| nitro | 12 | 8.70 | 5.78 | ❌ 差于基线 |
| carboxylic_acid | 8 | 10.48 | 7.95 | ❌ 差于基线 |

- **关键发现**：4/11 家族差于常数基线，说明模型在部分化学家族上**过度拟合**
- ester 家族常数基线仅 1.31，模型 MAE=7.69 → 模型完全失败

#### E6：Top-k 与 Regret

| 特征块 | k | Regret |
|--------|---|--------|
| X0 + μ²/Vm (v7) | 10 | 34.81 |
| X0 + μ²/Vm (v7) | 5 | 61.03 |
| X0 + r2SCAN-3c | 10 | 32.91 |
| X0 + xTB | 10 | 33.23 |
| X0 + r2SCAN-3c | 5 | — |
| X0 + r2SCAN-3c | 15 | 26.97 |

- Top-10 排名：r2SCAN-3c (32.91) 略优于 xTB (33.23)
- μ²/Vm 单独使用时 regret 更高（34.81）

### 超算使用情况

| 项目 | 值 |
|------|-----|
| 平台 | WHU Swarm02 (202.114.96.180) |
| ORCA 版本 | 6.1.1 |
| 分区 | hpxg (4 CPU/task, 22.5 GB/task, 12h walltime) |
| SP 作业 | 239/239 完成 |
| Opt 作业 | 170/239 完成，7 作业运行/排队 |
| 存储 | /project (500GB 配额，充足) |

---

## 二、关键科学结论

### 已有证据（v6.0 + v7.0 合并）

1. **r2SCAN-3c 电子描述符显著优于 xTB**（E2 配对检验 CI 不含 0）
2. **电子描述符提供独立增益**：R² 从 0.04 → 0.30
3. **固定几何下 r2SCAN-3c 与 B3LYP 高度一致**（MAE=0.15 D），说明 v6.0 的 DFT 结果在方法层面可接受
4. **xTB 系统性高估偶极**（mean +0.44 D vs B3LYP），卤代烃最严重

### 新增证据

5. **部分化学家族上模型失效**（E4：ester/nitro/carboxylic_acid 差于常数基线）
6. **r2SCAN-3c 在家族间表现不均匀**：芳香族最好（MAE=2.34），nitrile 最差（MAE=17.55）

### 未解决假设

- RQ3（Top-k/regret 改善）：v6.0 发现 mu²/Vm 改善 Top-10 regret 从 29.9→2.9，但 v7.0 的 μ²/Vm 单独使用时 regret 反而升高
- 构象信息的独立贡献（E3）等待 B704 完成

---

## 三、当前阻塞项

1. **Opt 层作业 8** 已运行 2h29m，需完成或超时
2. **B704 排队**：hpxg QOS 限制，等 opt 作业释放资源
3. **剩余 69 个 opt 结果**待 fetch 和解析

---

## 四、文件清单

| 路径 | 说明 |
|------|------|
| `outputs/b700/orca_r2scan3c_descriptors.csv` | v7.0 统一描述符 (239×51) |
| `outputs/b700/orca_r2scan3c_descriptors.json` | 描述符清单 |
| `outputs/b700/B703_method_comparison.csv` | 固定几何对照 |
| `outputs/b700/B703_method_comparison.json` | B703 清单 |
| `outputs/b700/B706_experiments_report.json` | E1/E2/E4/E6 结果 |
| `outputs/b700/B706_experiments_summary.csv` | 实验汇总 |
| `scripts/b700/build_b705_descriptors.py` | 描述符构建脚本 |
| `scripts/b700/analyze_b703_method_comparison.py` | B703 分析脚本 |
| `scripts/b700/run_b706_experiments.py` | B706 实验脚本 |
| `scripts/b700/build_b704_conformers.py` | B704 输入构建 |
| `scripts/b700/parse_production_opt.py` | Opt 输出解析器 |
| `outputs/b700/B704_conformers/` | 227 构象输入文件 |
