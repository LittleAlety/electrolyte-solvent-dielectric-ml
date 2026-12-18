# OPEN RESEARCH 2.1 / WP9 报告：开放性探索与新假设生成

- 日期：2026-12-17
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp8_wp9.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp9_20261217/`
  与根目录 `OPEN_QUESTIONS_AND_NEXT_RESEARCH.md`
- 性质：持续开放探索；不产生确认性结论。

## 1. 新问题（10 条）

P0：
- Q2.1-1 为什么 cation/LiM+ SOMO 响应为正（+4.5/+3.4 eV）而 IP 为负（−2.26 eV）？
  是 SMD/轨道弛豫/轨道能 vs 总能量的问题，还是 xTB 伪影？
- Q2.1-2 如何用同电荷/同电子态对照分离 Li 特异性与静电场？
- Q2.1-4 W21 Li 态的自动 QC（donor_atoms、Li 电荷、键图、自旋/电荷局域化）。
- Q2.1-6 DEC LiMR+ 与 C2 完整 method audit。

P1：
- Q2.1-3 极化率在家族/尺寸匹配后是否仍控制 Li 响应？
- Q2.1-5 完整构象搜索后 C_stat 是否仍小？
- Q2.1-7 还原轴的 diffuse/STAB/adiabatic EA 诊断。
- Q2.1-8 C1→C2 第二壳层 vs 非加和/配位数阈值。
- Q2.1-9 参考构象选择是否进入 Repo B 的 ML 标签/不确定性？

P2：
- Q2.1-10 响应 SNR 能否作为无过拟合的筛选无量纲量？
- 以及带电态响应与液相离子输运/Q3 的接口（不声称液相性质）。

## 2. 新假设（PROPOSED）

- H2.1-15：带电态 HOMO/SOMO 的 SMD 响应不是溶剂化自由能，可为正。
- H2.1-16：家族/尺寸匹配后，极化率可能是 Li 响应的负向指标。
- H2.1-17：参考构象选择是历史系综标签的一阶误差源。
- H2.1-18：donor-free/负 Li 电荷的 W21 Li 态需要 QC 剔除/重分类。
- H2.1-19：C2 的 S2/S4 方法敏感性需要完整 AnFreq/ensemble audit。

## 3. 下一步

1. 先做可复用/零新计算的检查（ORCA 22 paired cation/Li HOMO；Li QC；Repo B 标签审计）。
2. 小规模区分性计算（需授权）：点电荷/Na+/冻结几何；DEC LiMR+；C2 method audit；
   diffuse/STAB/adiabatic EA 诊断。
3. 冻结协议与预算后，才做 ≥77 独立 Li-Gibbs 确认。

## 4. 诚实结论

WP9 是持续过程，不是一次性任务；本阶段只登记新问题和假设，不声称解决它们。
新假设需要独立证据，不能用 2.1 的同一批数据自我确认。
