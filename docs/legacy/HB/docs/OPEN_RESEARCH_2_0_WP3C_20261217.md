# OPEN RESEARCH 2.0 / WP3C 报告：OR-P6 的 66 对系综边界与状态会计（Q2）

- 日期：2026-12-17
- 问题归属：**Q2（构象系综如何改变电子结构响应排序）**
- 预注册：`docs/OPEN_RESEARCH_2_0_PREREG_WP3C_20261217.md`
- 数据：Repo A 已冻结的主集 12 数据（`unified_physical_response.csv`、
  `production_ensemble_labels.csv`、`production_ensemble_weights.csv`、
  `electronic_features.csv`）；零新计算
- 脚本：`scripts/production/analysis/build_open_research_2_0_wp3c_orp6_pairs.py`
- 输出：`outputs/physics_completion/open_research_2_0/wp3c_20261217/`
- **OR-P6 总判定保持 FAIL**；本 WP 只做后续机制分析，不改写判据/负结果。

## 0. 判定汇总

| 假设 | 判据 | 结果 | 判定 |
|---|---|---|---|
| **H3C-1** E→S 翻转是少数 | ≤10/66 | **6/66** | **PASS** |
| **H3C-2** S→Ens 翻转是少数 | ≤10/66 | **8/66** | **PASS** |
| **H3C-3** Li 配位态主导 D_ens | ≥6/12 分子的主导状态 ∈ {LiM+,LiM2+} | **9/12** | **PASS** |
| H3C-4 TMP/SL 机制 | 描述性 | 见 §4 | 不作判定 |

## 1. 排序转移（12 分子；Top-6/Top-3）

| 转移 | Spearman | Top-6 Jaccard | Top-6 改变 | Top-3 Jaccard | Top-3 改变 |
|---|---:|---:|---|---:|---|
| E→S（电子→单构象） | 0.951 | 1.000 | 否 | 0.500 | 是 |
| S→Ens（单构象→系综） | 0.839 | 0.714 | 是 | 1.000 | 否 |
| E→Ens（电子→系综） | 0.902 | 0.714 | 是 | 0.500 | 是 |

- **E→S 翻转对（6/66）**：DEC|DME、DMSO|GBL、DOL|EC、EMC|PC、EMC|TMP、PC|TMP。
- **S→Ens 翻转对（8/66）**：DEC|DME、DMC|SL、DMC|TMP、DOL|TMP、EC|TMP、EMC|TMP、
  PC|TMP、SL|TMP。
- 结论：排序变化是**少数边界对**，不是全局洗牌；但 Top-6 在 S→Ens 确实改变
  （Jaccard 0.714），对应 OR-P6 已记录的 TMP/SL 换位。

## 2. D_ens 的逐状态会计恒等式（精确核算，非预测理论）

`D_ens = δ_M − δ_Mp − δ_Li1 + δ_Li2`，其中
`δ_s = G_primary(s) − G_ensemble(s) = offset(primary−min) + lowering(min−ensemble)`。

- 12 分子最大恒等式残差：**4.9e-7 eV**。
- S→Ens 翻转与恒等式条件（`|ΔD_ens|>|m_single|` 且同号）不一致数：**0**。
- 再次强调：**这是精确会计/恒等式，不是独立预测规律**；不能把翻转条件包装成预测理论。

| 分子 | D_ens (eV) | δ_M | δ_Mp | δ_Li1 | δ_Li2 | 主导状态 |
|---|---:|---:|---:|---:|---:|---|
| AN | −0.017 | 0.000 | 0.000 | 0.017 | 0.000 | LiM_plus |
| DEC | 0.037 | 0.034 | 0.000 | 0.001 | 0.004 | M |
| DMC | −0.000 | 0.000 | 0.000 | 0.000 | 0.000 | LiM_plus |
| DME | 0.147 | 0.015 | 0.012 | 0.000 | 0.144 | LiM_2plus |
| DMSO | 0.012 | 0.000 | 0.000 | 0.004 | 0.016 | LiM_2plus |
| DOL | −0.006 | 0.002 | 0.016 | 0.008 | 0.016 | LiM_2plus |
| EC | 0.002 | 0.002 | 0.017 | 0.000 | 0.018 | LiM_2plus |
| EMC | −0.029 | 0.026 | 0.046 | 0.009 | 0.000 | M_plus |
| GBL | 0.045 | 0.018 | 0.000 | 0.003 | 0.029 | LiM_2plus |
| PC | −0.012 | 0.000 | 0.017 | 0.010 | 0.015 | M_plus |
| SL | 0.053 | 0.000 | 0.018 | 0.003 | 0.073 | LiM_2plus |
| TMP | −0.242 | 0.026 | 0.000 | 0.350 | 0.081 | LiM_plus |

**主导状态计数**：LiM_plus 3、LiM_2plus 6、M 1、M_plus 2 → **Li 配位态主导 9/12**
（H3C-3 PASS）。D_ens 不是“自由分子柔性”的单一量：它主要由 Li 配位态（尤其
LiM+ / LiM2+）的构象偏移与 ensemble lowering 决定。

## 3. 系综修正与排序裕量（66 对）

- 对每一对：`margin_single = |D_single,i − D_single,j|`；
  `|ΔD_ens| = |D_ens,i − D_ens,j|`。
- 翻转仅在 `|ΔD_ens| > margin_single` 且同号时发生（恒等式）；`ratio>1` 不必然翻转。
- 典型翻转对：
  - `SL|TMP`：margin_single=0.204 eV，|ΔD_ens|=0.295 eV，ratio=1.447 → S→Ens 翻转。
  - `DEC|DME`：margin_single=0.001 eV，|ΔD_ens|=0.109 eV，ratio=124.7 → E→S 与 S→Ens 都翻转。
  - `DMC|TMP`：margin 0.176、|ΔD_ens| 0.242、ratio 1.374 → S→Ens 翻转。
  - `DOL|TMP`、`EC|TMP`、`PC|TMP`、`EMC|TMP` 均由 TMP 的大 D_ens 拉动。
- 反向：`DMSO|GBL`、`DOL|EC`、`EMC|PC` 的 E→S 翻转由热项（D_thermal）造成，
  与系综项无关（它们的 ratio 都 <1）。

## 4. TMP / SL / DME 的逐状态统计（重点）

δ 的单位为 kcal/mol；`offset = G_primary − G_min`，`lowering = G_min − G_ensemble`。

### TMP

| 状态 | n | offset | lowering | δ | Q | n_eff |
|---|---:|---:|---:|---:|---:|---:|
| M | 2 | 0.331 | 0.268 | 0.599 | 1.572 | 1.862 |
| M_plus | 3 | 0.000 | 0.000 | 0.000 | 1.000 | 1.000 |
| LiM_plus | 3 | **7.656** | 0.407 | **8.063** | 1.988 | 2.000 |
| LiM_2plus | 3 | 1.492 | 0.386 | 1.878 | 1.918 | 2.154 |

- TMP 的 LiM+ 单构象 primary 比最低构象高 **7.656 kcal/mol**；光 lowering 只有
  0.407 kcal。因此 D_ens 的主要来源不是“配分函数 lowering”，而是**primary 构象远离
  最低构象**（单构象参考点的选择）+ 少量 ensemble lowering。
- 在 D_ens 的组合中，LiM+ 的 δ 以负号进入（`c_Li1 = −δ_Li1`），给出约 −0.350 eV，
  与其余状态部分抵消后得到 D_ens(TMP)=−0.242 eV。

### SL

| 状态 | n | offset | lowering | δ | Q | n_eff |
|---|---:|---:|---:|---:|---:|---:|
| M | 1 | 0.000 | 0.000 | 0.000 | 1.000 | 1.000 |
| M_plus | 2 | 0.000 | 0.406 | 0.406 | 1.986 | 2.000 |
| LiM_plus | 1 | 0.000 | 0.000 | 0.000 | 1.000 | 1.000 |
| LiM_2plus | 2 | 1.657 | 0.035 | 1.692 | 1.061 | 1.122 |

- SL 的 LiM_2+ δ=1.692 kcal（主要来自 offset 1.657，lowering 仅 0.035），以正号进入
  D_ens；M+ 的 δ=0.406 以负号进入；合成 D_ens(SL)=+0.053 eV。
- SL 的 rigid（n_eff≈1–2）与 TMP 的多构象/大 offset 形成对比。

### DME

| 状态 | n | offset | lowering | δ | Q | n_eff |
|---|---:|---:|---:|---:|---:|---:|
| M | 3 | 0.000 | 0.346 | 0.346 | 1.794 | 2.057 |
| M_plus | 3 | 0.000 | 0.270 | 0.270 | 1.577 | 2.089 |
| LiM_plus | 1 | 0.000 | 0.000 | 0.000 | 1.000 | 1.000 |
| LiM_2plus | 2 | 3.308 | 0.002 | 3.311 | 1.004 | 1.008 |

- DME 的 LiM_2+ 同样由 **primary 远离最低构象**（offset 3.308 kcal）主导，
  δ=3.311 kcal；以正号进入 D_ens（+0.144 eV），与 TMP 的 LiM+ 负号贡献相反。
- 这说明 D_ens 的符号/大小取决于**哪个 Li 态、primary 是否接近最低构象、以及该态在
  D_coord 组合中的系数**，而不是单一柔性指标。

## 5. TMP|SL 对

- 单构象：SL 0.5531 eV > TMP 0.3492 eV（margin 0.2039 eV）。
- 系综：TMP 0.5914 eV > SL 0.5003 eV（margin 0.0911 eV）。
- `|ΔD_ens| = |−0.2422 − 0.0528| = 0.2951 eV > 0.2039` 且同号 → S→Ens 翻转
  （恒等式），对应 TMP 的 LiM+ 大 δ 与 SL 的 LiM2+ δ 的差。
- **机制**：TMP 的 LiM+ primary 远离最低构象（offset 7.66 kcal），使其系综修正
  −0.242 eV 足以越过 TMP/SL 的单构象 margin；SL 的修正较小（+0.053 eV）。
  这不是“TMP 更柔性所以必然翻转”的简单叙事：DME 同样柔性，但 δ 主要来自 LiM2+
  且符号为正，导致 D_ens 方向相反。

## 6. 诚实结论与限制

1. E→S 与 S→Ens 的翻转都是少数（6/66、8/66，H3C-1/2 PASS）：排序变化集中在边界对，
   不是全局洗牌；但 Top-6 在 S→Ens 确实改变（TMP/SL 换位）。
2. Li 配位态主导 9/12 的 D_ens（H3C-3 PASS）；D_ens 不是单纯的“中性分子柔性”。
3. 精确会计恒等式解释了 TMP/SL 的翻转：关键不是“构象数”，而是
   **单构象 primary 相对最低构象的 offset** 与**该状态在 D_coord 中的符号系数**。
4. 该会计关系是恒等式，不是预测理论；**OR-P6 的 FAIL（三项量级相当不成立）保持不变**。
5. 仅适用于主集 12；扩展 11 无系综标签，不做推断。
6. 未启动新计算；H701–H703、Gate 1、T6 历史判定不变。
