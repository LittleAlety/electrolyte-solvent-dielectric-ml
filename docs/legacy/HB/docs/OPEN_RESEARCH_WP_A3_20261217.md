# WP-A3 第一轮：修复计算与实验的物理接口（零新计算，2026-12-17）

- 脚本/输出：`outputs/physics_completion/open_research/wp_a3_20261217/experimental_interface_table.csv`
- 目的：把仓库里所有“氧化/还原”实验数据按**物理定义**分成不同类别，避免把不可逆起始电位
  当热力学氧化电位。

## 1. 实验接口分类表（101 行）

| 类别 | 行数 | 物理定义 | 可与什么计算量对齐 | 关键注意事项 |
|---|---:|---|---|---|
| `gas_phase_IE` | 39 | 气相电离能（NIST WebBook，PE 近垂直） | **P1v**（垂直）为主；P1a（绝热）需谨慎 | 近垂直 PE 值；绝热 IE 可能不同；部分 species 的 IP 未收录（unknown，不是 0） |
| `solution_redox_estimate` | 31 | 溶液氧化/还原估计（`method=est`） | 仅作**数量级**参考 | **是 ESTIMATE**，不是测量；salt/浓度依赖；`method=est` 已在表内 |
| `within_series_oxidation_onset` | 14 | 同系列 LSV onset（Ue 1994 经 Okoshi 2015 转录） | **仅系列趋势**（τ_b 类比较） | **不可逆分解起始电位**，不是平衡电位；同系列同判据才可比；salt/scan 依赖 |
| `ue1994_okoshi2015_oxidation` | 14 | 同上（独立拷贝，含条件字段） | 仅系列趋势 | 同上；`provenance` 为 transcription_only |
| `secondary_compilation_reduction` | 3 | DOE APR2016 二次汇编（还原） | 还原侧仅参考 | 二次来源 |

## 2. 接口规则（写死）

1. **热力学标准氧化电位**：仓库**没有** tier-1 条件匹配的可逆 E°（`anchor_tier_summary.csv`：
   tier1=0）。→ 任何“DFT 排序被实验验证”的表述**不成立**（Gate 1 NOT_PASSED）。
2. **不可逆起始电位（onset）**：只能作**同系列趋势**比较；不得当作热力学氧化电位真值；
   允许提出动力学/界面代理模型，但必须显式标注为代理。
3. **气相 IE**：可与 `P1v`/`P1a` 对齐，但要注意 PE 是近垂直值、绝热 IE 可能不同；
   且气体 IE 与溶液氧化电位不是同一个物理量。
4. **电解液整体稳定性 / 电极界面 / 盐浓度扫描速率**：仓库**没有**这类数据
   → 记为“不可验证”，**不降低外部门槛**（保持 Gate 1 NOT_PASSED）。

## 3. 与计算量的对齐状态

| 计算量 | 可对齐的实验类别 | 是否已对齐 | 说明 |
|---|---|---|---|
| `S_f`（SMD 绝热氧化自由能） | `within_series_oxidation_onset`（系列趋势） | 仅趋势（τ_b=0.4286，21 对） | 不可比绝对值；且 onset 非平衡量 |
| `P1v`（垂直 IE） | `gas_phase_IE` | 部分（39 行，含未收录） | 需注意 PE 近垂直 |
| `P1a`（绝热 IE） | `gas_phase_IE`（绝热值） | 未建立 | 现有 NIST 条目多为 PE 近垂直 |
| `D_coord`（配位位移） | 无 | **不可验证** | 没有 Li⁺ 条件氧化实验 |
| 还原轴 | `secondary_compilation_reduction` | 仅参考 | 二次来源 + 状态身份问题 |

## 4. 结论（诚实）

- **实验接口已分类并建表**；没有新增可比对实验数据。
- **Gate 1 维持 NOT_PASSED**；tier-1 仍为 0。
- 任何新理论若要用“实验验证”，必须说明用的是哪一类接口、可比性边界在哪。
