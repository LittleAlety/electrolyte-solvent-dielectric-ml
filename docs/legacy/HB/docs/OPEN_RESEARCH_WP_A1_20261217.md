# WP-A1 报告：历史物理信息再利用 —— 统一物理响应数据库（零新计算）

- 日期：2026-12-17
- 脚本：`scripts/production/analysis/build_open_research_wp_a1.py`
- 输出：`outputs/physics_completion/open_research/wp_a1_20261217/`
- 输入：全部为仓库已冻结表（未重算任何 ORCA 作业）

## 1. 做了什么

把 23 个合格中性溶剂（12 主集 + 11 扩展）的全部已有物理响应量汇入**一张表**，
并给每一列标注 **kind**（direct / derived / predictor / uncertainty）与定义：

| 类别 | 列（示例） |
|---|---|
| 氧化/配位响应（derived，精确恒等式） | `S_f_ev`, `S_Li_ev`, `D_coord_ev`, `D_electronic_ev`, `D_thermal_ev`, `D_ens_ev`, `dG_attach_neutral_ev`, `dG_attach_cation_ev` |
| 直接计算量（direct，来自 ORCA 日志解析） | `E_el_*_eh`, `G_*_eh`, `HOMO_*_ev`, `LUMO_*_ev`, `gap_*_ev`（四态各一），`Li_min_donor_*_ang`, `Li_n_donors_*`, `Li_closest_donor_*` |
| 身份/电荷/自旋（direct） | `Li_charge_Mulliken_*`, `spin_share_Li_2plus`, `denticity_*` |
| 独立预测量（predictor，xTB 层） | `xtb_dipole_debye`, `xtb_alpha_bohr3`, `xtb_p0_ox_ev`, `xtb_p0_red_ev`, `xtb_hl_gap_ev`, `xtb_homo_ev`, `xtb_lumo_ev` |
| 配体交换（derived，Li⁺ 抵消） | `c1_d_bind_exchange_DME_ev`（vs 参考 DME） |
| 不确定性锚 | `functional_effect_ev`（方法审计），`D_ens_ev`（系综项），`closure_identity_ev` |

**23 行 × 62 列**；`response_catalog.json` 逐列给出 kind/definition/协议/来源；
`error_propagation.json` 逐分子给出可用的方法带/系综带；`build_manifest.json` 记录生成器。

## 2. 关键口径（已在 catalog 写死）

- 主集 12 的 `S_f`/`S_Li` 用**系综 Gibbs 能**（`ensemble_labeled=yes`）；扩展 11 是单构象。
- `dG_attach_*` = G(附着 Li⁺ 的复合物) − G(自由分子)；**Li⁺ 的电子能在差值中抵消**
  （`dG_attach_exchange = D_coord` 精确成立，见下），但绝对值不是配体结合能——
  配体交换项用 `c1_d_bind_exchange_DME_ev`（Li⁺ 完全抵消）。
- 精度：`D_elec + D_thermal = D_coord` 闭合误差 0（`closure_identity_ev` 全为 0）。
- 四态严格区分；扩展集没有 Li 配位身份/电荷（仅主集有 `c1_leg_evidence`）。

## 3. 自检（写入脚本，可复跑）

- `dG_attach_exchange_ev == c1_d_coord_g_ev`（主集 12）：DMC 0.525285 vs 0.525285；一致。
- `S_f`/`S_Li`/`D_coord` 与 `wpb5_extension_23_molecules_20261216.csv` 逐分子一致
  （系综主集；单构象扩展）。
- 与 `wpb7` T1 的 `E_el/G/HOMO/LUMO/gap` 逐分子一致。

## 4. 本轮的结论（可复核）

1. **物理响应可以统一为同一张表**，且每个量都能追到冻结来源；**无需新计算**。
2. **依赖图**（见 `docs/OPEN_RESEARCH_WP_A1_20261217.md` §2）：
   - 直接量 → （恒等式）→ S_f / S_Li / D_coord → （恒等式）→ D_elec + D_thermal；
   - 独立预测量（xTB dipole/alpha、RDKit 描述符）**不进入**恒等式链，只能作预测输入；
   - 事后解释量（相关分析）不得当预测器。
3. **可识别性**：主集 Li 态的电荷/自旋/配位几何齐全（60 腿）；扩展集只有几何与电子能级，
   **不能**对扩展集做身份/电荷类分析——这是明确的适用边界。
4. **误差传播**：每分子可用的方法带（functional_effect）与系综带（D_ens）已逐分子列出；
   扩展集没有方法带/系综带（单构象、未做四设定审计），这是后续任何“误差区间”结论必须声明的。

## 5. 下一步（WP-A2 的入口）

- 用统一表做**匹配分子对 / 局部结构干预**分析（同系物链长、羰基 vs 醚氧配位、单齿 vs 多齿、
  支化/位阻），检验 `D_coord` 的物理驱动；
- 复盘 H701–H703 的失效原因（见 `HYPOTHESIS_REGISTER.md` §A2）。
