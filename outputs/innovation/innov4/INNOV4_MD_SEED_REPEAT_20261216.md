# INNOVATION-4：MD 预检的独立种子重复（methanol / bromobenzene，200 ps）

- 协议与第一轮完全相同（OpenFF 2.1.0 + NAGL am1bcc、固定实验 V_m 的 NVT、120 分子、
  30 ps 平衡 + 200 ps 生产、2 fs 步长、20 fs 采样），**只换初始种子**：
  种子 20261216 → 20261217。
- 脚本：`scripts/innovation/innov4_compare_seeds.py`
- 输出：`outputs/innovation/innov4/md_pair_seed_comparison.json`、
  `md_pair_200ps_seed20261217.json`（及对应 m2 *.npy）。

## 结果对照

| 体系 | ε_MD seed1 | ε_MD seed2 | 均值 | 差 | 相对差 | n_eff (s1/s2) | τ (s1/s2, 样本) | g_MD (s1/s2) | ε_exp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| methanol | 16.653 | 15.947 | 16.30 | 0.706 | **4.33%** | 8.5 / 10.0 | 590 / 502 | 3.109 / 2.969 | 33.6 |
| Bromobenzene | 2.145 | 3.040 | 2.593 | 0.895 | **34.52%** | 15.1 / 5.0 | 331 / 1005 | 0.474 / 0.845 | 5.4 |

## 解读

1. **methanol**：两种子结果较一致（16.65 vs 15.95，Δ 4.3%）；但两次 n_eff 都只有 8.5–10，
   自相关 τ≈10–12 ps → 200 ps 只含 ~10 个独立样本。
2. **Bromobenzene**：两种子相差 **34.5%**（2.15 vs 3.04）；第二次 τ 长达 20.1 ps、
   n_eff 只有 5.0 → 200 ps 远未采样到足够独立事件。
   - 种子间差（0.90）远大于 block SD（0.18–0.27）——再次说明**分块误差低估真实不确定度**。
3. 合并两 seed 平均后：methanol ≈ 16.3（exp 33.6，比值 0.49）；bromobenzene ≈ 2.59（exp 5.4，
   比值 0.48）；比值 methanol/bromobenzene 6.3 vs 实验 6.2 —— **排序被保留**，但绝对 ε 仍被
   固定电荷力场系统性低估约 50%。
4. 结论：INNOVATION-4 的第一轮 MD 结果**只能作为 PREFLIGHT / 定性机制**；要获得收敛的 ε_MD
   需要远长于 200 ps 的生产轨迹（按 n_eff 需求，例如 n_eff>100 需 ≥约 2–4 ns 每体系，
   对 bromobenzene 可能更长）与多独立种子。

## 下一步

- 对 bromobenzene/methanol 做 ≥1–4 ns 生产 + 多 seed；
- 有限尺寸（60/120/240 分子）；
- RDF / 氢键 / 配位 / 扩散；
- 可极化力场（B755）解除后重试。
