# WP-A1 物理量关系与依赖图（2026-12-17）

所有箭头都对应**精确恒等式**（闭合误差 0，已写入 `closure_single_ev` / `closure_identity_ev`）
或**明确标注的独立/事后关系**。

## 1. 恒等式链（derived；闭合误差 0）

```
E_el(state), G(state)                      ← direct (ORCA 日志解析)
   │
   ├─ S_f   = G(M_plus) − G(M)             [主集用系综 G；扩展用单构象]
   ├─ S_Li  = G(LiM_2plus) − G(LiM_plus)   [同上]
   └─ D_coord = S_Li − S_f
        = dG_attach(cation) − dG_attach(neutral)      [Li⁺ 电子能在差中抵消]
        = D_electronic + D_thermal                    [单构象层级，闭合 0]
        = D_single + D_ens                            [D_ens = D_coord_single − D_coord_ensemble]
```

- `D_electronic = (E(LiM_2plus)−E(M_plus)) − (E(LiM_plus)−E(M))`（把 G 换成 E_el）。
- `D_thermal = D_coord_single − D_electronic`。
- **层级纪律**：主集 12 的 `S_f`/`S_Li`/`D_coord` 是系综值；`D_electronic`/`D_thermal` 是
  单构象值（`G_eh` 来自 `g_single_eh`）。所以 `D_coord_ev` 与 `D_electronic+D_thermal`
  的差就是 `D_ens`（真实系综项），**不是误差**。

## 2. 独立预测量（predictor；不进恒等式）

| 特征 | 来源 | 独立于响应？ |
|---|---|---|
| `xtb_dipole_debye`, `xtb_alpha_bohr3` | GFN2-xTB（`wp2_p0_pool`） | 是（另一计算层级） |
| `xtb_p0_ox_ev`, `xtb_p0_red_ev`, `xtb_hl_gap_ev` | GFN2-xTB 代理量 | 是 |
| `donor_count`, `rotatable_bonds`, `family` | 结构元数据 | 是 |
| `Li_min_donor_*`, `Li_n_donors_*` | 配位几何（来自 ORCA 几何） | **半独立**：与 `D_coord` 共享同一批几何，但属于不同的物理量 |
| `Li_charge_*`, `spin_share_Li_2plus`, `denticity_*` | Mulliken/Löwdin 布居 | 是（主集 12 才有） |

## 3. 禁止当作“预测规律”的代数耦合（必须显式声明）

| 关系 | 为什么不能当预测器 |
|---|---|
| `D_coord = dG_attach_cation − dG_attach_neutral` | 恒等式；用两个分量“预测”D 是同义反复 |
| `D_coord = D_electronic + D_thermal` | 恒等式 |
| `D_coord = D_single + D_ens` | 恒等式 |
| `D_coord = S_Li − S_f` | 恒等式 |

## 4. 事后解释量（posthoc；不进模型）

- 与 `D_coord` 的相关性（如 `c1_shift_correlates.csv`）是描述性分析；
  **相关本身不构成预测能力**。
- 与 `D_coord` 的相关若由恒等式直接推出（例如用 `dG_attach_*` 分量），必须标注“代数耦合”。

## 5. 可识别性边界（WP-A1 的结论）

- 主集 12：`D_coord` 的**电子项 + 热项 + 系综项**都可识别（分别来自 E、thermal、ensemble labels）。
- 扩展 11：只有电子项 + 热项（单构象），**没有系综项**（`D_ens=0` 是构造上的 0，不是“实测为 0”）。
- 扩展 11：**没有** Li 电荷/自旋/配位身份（`c1_leg_evidence` 只覆盖主集）。
- 方法带（functional effect）只有 8 个主集分子有；系综带只有主集 12 有。
