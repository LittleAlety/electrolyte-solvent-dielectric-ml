# v7.7 恢复运行手册（RESUME RUNBOOK）

**用途**：v7.7 的非计算部分已交付；核心（B772/B773/B777/B778）因资源阻塞未做。本手册给出**资源一旦可用即可执行的精确步骤**，供人或后续代理直接接手。

---

## A. 解除集群阻塞后 —— 跑 B772（多构型 ORCA）

前置：确认 `QOS normal cpu=16` 有余量（`squeue -u pengqihang`；wp6 项目 `hpc_wp6_tier1/DEC_LiMR` 不得占满）。

```bash
# 1) 预检（4 非咪唑鎓 × 3 起点 = 12）已在队列，若被杀则重提：
ssh -i ~/.ssh/id_ed25519_whu pengqihang@202.114.96.180 \
  "cd /project/pengqihang/b770/preflight_nonimidazolium && sbatch --array=1-3 run_batch.sbatch"

# 2) 预检通过（每 job.out 含 ORCA TERMINATED NORMALLY 且源图键完整）后，
#    上传并提交剩余 42 个咪唑鎓起点（18 盐 ×3，去掉已试点的 3 盐）：
tar czf - -C outputs/b770_geometry_remediation optimization_inputs | \
  ssh -i ~/.ssh/id_ed25519_whu pengqihang@202.114.96.180 "mkdir -p /project/pengqihang/b770 && tar xzf - -C /project/pengqihang/b770"
#   （optimization_inputs/manifest.json 含 54 起点；用 joblist 分批 --array）

# 3) 频率校验（9 个代表构型，NumFreq）：
tar czf - -C outputs/b770_geometry_remediation frequency_inputs | \
  ssh -i ~/.ssh/id_ed25519_whu pengqihang@202.114.96.180 "tar xzf - -C /project/pengqihang/b770"
```

**回收与后处理**（本地，已就绪）：
```bash
# 把结果目录拉回 outputs/b770_geometry_remediation/results_opt/
python -X utf8 scripts/b772_multiconformer_orca/postprocess_orca.py --scan <结果目录>
#  -> 统一提取能量/偶极/极化率/收敛 + 源图键完整性检测（broken==0 才可用）
```

## B. B773 A2–A6 消融（预注册已冻结）

参考 `outputs/b773_corrected_transfer/A0_A6_PREREGISTRATION.md`。
```bash
# A0/A1 已跑：scripts/b773_corrected_transfer/run_a0_a1.py
# A2–A6 需先把 postprocess 的偶极/极化率并入特征表，再按同一预注册跑：
#   A2 = A0 + 修正后单构型偶极；A3 = +多构型统计(μmin/μmax/μ̄/σμ)；
#   A4 = +极化率/各向异性；A5 = +离子对相互作用；A6 = 综合。
# 判定阈值(冻结)：配对差 95% CI 上界<0 且 |Δ|>1.0 才算改善。
```

## C. B778 MD（需先装依赖并获授权）

实测三缺口（`outputs/b778_md_preflight/md_capability_audit.json`）：
1. **BF₄⁻ 缺 B–F 键参**（openff-2.2.0 0/4）→ 需专用 IL 力场或补参数；
2. **am1bcc 不可用**（无 AmberTools/sqm、NAGL 无 .pt）→ `conda install ambertools` 或装 NAGL 模型；
3. **无极化力场** → 介电目标需 Drude/涨落电荷 FF。

装齐后：2–3 体系先做密度/RDF/扩散可行性预检；**导电液体必须用电流/极化时间相关分析，禁用中性总偶极涨落公式**；短轨迹不作生产结果。

## D. 其余已就绪的复现入口

| 内容 | 命令 |
|---|---|
| B770 化学完整性 | `python -X utf8 scripts/b770_geometry_remediation/build_chemical_integrity.py` |
| B771 清单/发现/抽取审计 | `scripts/b771_independent_data/{inventory_bennett_salts,oa_extraction_audit,figure_digitisation_poc}.py` |
| B773 描述符位移/A0A1 | `scripts/b773_corrected_transfer/{analyze_descriptor_shift,run_a0_a1}.py` |
| B774 描述符/电荷 | `scripts/b774_ionic_descriptors/{build_ionic_descriptors,charge_delocalization}.py` |
| B775 a–g | `scripts/b775_dielectric_spectra/*.py` |
| B776 输运 | `scripts/b776_liquid_properties/*.py` |
| B779 台账/验证/H判定 | `scripts/b779_multiscale_evaluation/{build_ledgers,verify_v77,ionicity_vs_deficit}.py` |
| 全量验证 | `python -X utf8 scripts/b779_multiscale_evaluation/verify_v77.py`（12/12） |
| 契约测试 | `python -m pytest tests/test_b700_orca tests/test_b710_evidence tests/test_b720_external tests/test_b730_mechanism tests/test_b740_expansion tests/test_b770_remediation -q`（222 通过） |

## E. 关键约束（不得违反）

- 27 盐历史离子描述符全部隔离（B770），不得复用。
- 频率相关 ε 不冒充静态；Bennett 外推零频不可用（B775c）。
- 混合物记录不入单分子静态训练集。
- 判定阈值 1.0 介电单位 < 实测跨团队离散（B779c），单盐 ~1.0 增益不可判。
- 数据不足标 `NOT_TESTABLE`/`BLOCKED` 并保留分母。
