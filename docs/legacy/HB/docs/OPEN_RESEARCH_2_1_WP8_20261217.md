# OPEN RESEARCH 2.1 / WP8 报告：独立物理预测与跨家族验证准备

- 日期：2026-12-17
- 脚本：`scripts/production/analysis/build_open_research_2_1_wp8_wp9.py`
- 输出：`outputs/physics_completion/open_research_2_1/wp8_20261217/`
  与根目录 `INDEPENDENT_PREDICTION_REGISTER.csv`
- 性质：**前瞻性冻结预测**；2.1 内**未验证**（无新计算/无独立 Li 数据）。

## 冻结的 9 条预测

1. **P2.1A**：独立 GFN2/ALPB 样本中，|SNR|<1 且 |rδ|<0.3 的配对 → 静态 |ρ|>0.8、
   响应 |ρ|<0.5（Pair A 的反例应复现）。
2. **P2.1B**：|SNR|>2 的配对 → 响应 |ρ|>0.8（Pair C 的正例应复现）。
3. **P3.1**：外部 +1 点电荷（同 Li 位置/几何）比真实 LiM+ 的 HOMO 响应小 ≥1 eV。
4. **P3.4**：剔除 donor-free/负 Li 电荷后，Li 电荷/距离与 D_orb/Li 响应仍 |ρ|<0.4。
5. **P4.1**：独立严格系综中，大 primary offset 分子 ≥70% 为 |C_ref_D|>|C_stat_D|。
6. **P4.2**：独立严格系综中 ≥75% 分子 |C_stat_D|<0.05 eV。
7. **P5.1**：≥77 独立 Li-Gibbs 样本将显示 r<0.6 且 ratio>1.15（OR-P5 模式）。
8. **P6.1**：22 paired 分子补 diffuse+STAB+adiabatic EA 后，≥5/22 的 EA 符号/legal
   标签会改变。
9. **P7.1**：完整 AnFreq method audit 下，DEC|SL C2 的 |D(S4)−D(S2)| 仍 >0.2 eV。

每条均有物理基线、替代解释、测试数据、指标、门槛、失败条件（详见 CSV）。
**这些预测不是已确认结果**；未查看未来结果前已冻结。

## 跨家族验证准备

- 2.0 候选池 198 缺少 A23 碳酸酯；WP5 从外部 Batt/RX 找到 552 个新中性碳酸酯候选。
- 独立确认须分子级分离发现集；不能把 WP8 的预测当作 2.1 结果。
- 若未来预测失败，应修改/否定对应候选理论，而不是修改门槛。

## 内部跨家族稳健性（不是独立验证）

- 输出：`wp8_cross_family_robustness.csv`。
- 电荷态对照：7 个家族（n≥5）中，**全部** 都满足 cation 与 Li 的 HOMO 响应高于中性；
  neutral 接近 0、cation >4 eV、Li >2.8 eV（见 CSV）。
- Pair A leave-one-family-out：静态 Pearson 保持 −0.944 至 −0.984，响应保持 −0.315 至 −0.414；
  Pair C 保持静态 0.94+、响应 0.92+。
- 这说明 2.1 的电荷态/静态-响应模式不是单一 family 驱动；但仍是**同一 W21 数据内的
  内部稳健性**，不是独立外部验证。WP8 的 9 条预测仍未验证。

## 诚实边界

- WP8 没有做新的独立验证；2.1 内没有“已确认”的新物理预测。
- 与 2.0 的外部轨道→IP→自由能排序链（A 级）不同：那是已确认的排序链，不是 Li 配位。
