# WPB5 扩池计划：核验既有 extension pool

- 日期：2026-12-13
- 前序：D8 完成 → `wp5_pool_extension = triggered`（仅由实验完整性触发）
- **本文件只是计划。本轮不启动任何新分子 ORCA 计算，新增化学计算预算 = 0 core-hours。**

---

## 一、为什么现在谈扩池

D7.3 把 `task B` 采集效率未建立的原因定位到**池规模与任务可辨识性**，而不是策略数量：

| 证据 | 值 |
|---|---|
| `D_coord` 标准差 | **0.2355**（S_f 0.7444 / S_Li 0.6487）|
| `D_coord` 成对分离中位数 | **0.207 eV**（S_f/S_Li 约 0.79 eV）|
| 信噪比 | **4.9×–26.4×**（S_f/S_Li 为 18.6×–100×）|
| task B 达标轴的剩余候选 | **全部 ≤2**（与池耗尽不可区分）|
| 池规模 | 12 分子，初始 4 标签，最多 8 次查询 |

**12 分子池对 `D_coord`（一个差值量）没有足够的分离度与查询余量。**
所以扩池的方向不是"多算几个分子"，而是**扩大池宽并补足家族覆盖**，
让 `D_coord` 的成对分离有机会超过方法不确定性。

---

## 二、既有 extension pool 核验结果

来源：`data/metadata/physics_completion_extension_pool.csv`
（batch = `physics_completion_v1_extension`，status 全部 `FROZEN_NOT_COMPUTED`）

**共 11 个候选，全部尚未计算。**

| mol_id | 名称 | 家族 | role | 与主集家族重复 |
|---|---|---|---|---|
| C06 | FEC | cyclic_carbonate | additive | 是 |
| C07 | VC | cyclic_carbonate | additive | 是 |
| C18 | SN | nitrile | additive | 是 |
| C11 | EA | ester | solvent | 是 |
| C12 | MA | ester | solvent | 是 |
| C10 | TEGDME | ether | co-solvent | 是 |
| B37 | ES | **sulfite** | additive | **否（新家族）** |
| B38 | PS | **sultone** | additive | **否（新家族）** |
| B39 | HMDSO | **siloxane** | co-solvent | **否（新家族）** |
| B24 | THTO | sulfoxide | co-solvent | 是 |
| B09 | DEE | ether | co-solvent | 是 |

### 关键核验结论

1. **与主集 12 分子零重名重叠**（`FEC/VC/SN/EA/MA/TEGDME/ES/PS/HMDSO/THTO/DEE` 均不在主集）。
2. **新增 3 个家族**：`sulfite`、`sultone`、`siloxane` —— 主集的 8 个家族里没有这三个。
3. **role 分布**：additive 5 / solvent 2 / co-solvent 4 —— 覆盖成膜添加剂、共溶剂两个主集缺失的角色。
4. 每个候选都预登记了特征计划：`X0+P1 (task A free); X0+X1 (task B Li shift)`。
5. `family_dup_with_main_set=true` 的 8 个候选与主集**同家族但不同分子**（例如主集有 EC/PC，这里补 FEC/VC）——
   这是**家族内扩展**，用于提高同家族内的分离度，不是重复。

---

## 三、预算核算

> **2026-12-14 更新**：本节原来的 ESTIMATE 建立在 `production_cost_ledger.csv`
> （`phase=opt_numfreq`）之上，而那是一个**被取代的昂贵层**。48 态实测 AnFreq 成本基
> （`outputs/physics_completion/cost/anfreq_cost_basis.csv`，见
> `G3_ANFREQ_COST_BASIS_20261214.md`）显示真实成本约低 **10 倍**。下表两种口径都保留，
> 以免后人重新引用旧数。

### 3.1 实测 AnFreq 单位成本（48/48 label，非外推）

一个 label = **两次** AnFreq：(a) `work/wp2prod` 的准备 pass（产出起始几何，本地，无记账），
(b) cohort 的证据 pass（集群，有 sacct `TotalCPU`）。下表两列都给出。

| 态（accepted 槽） | 实际腿 | 证据 pass 中位 | 准备 pass 中位 | **label 合计中位** |
|---|---|---|---|---|
| M | `M_tzvpd` | 0.817 | 0.942 | **1.790** |
| M_plus | `M_plus` | 1.011 | 1.178 | **2.321** |
| LiM_plus | `LiM_plus` | 0.921 | 0.965 | **1.861** |
| LiM_2plus | `LiM_2plus` | 1.155 | 1.240 | **2.392** |
| **free 对（task A）** | M + M_plus | — | — | **4.125** |
| **Li 对（task B）** | LiM_plus + LiM_2plus | — | — | **4.318** |
| **单分子四态合计** | — | — | — | **8.443** |

48 label 合计 = 证据 pass 49.024 + 准备 pass 53.360 = **102.384 core-h**；
四态/分子中位 8.443，最小 1.157（AN），最大 15.354（TMP）。

### 3.2 对比：旧 ESTIMATE（已作废，保留以备追溯）

| 项 | 旧中位数 core-h（NumFreq 账本） | 实测 label | 倍数 |
|---|---|---|---|
| M | 4.571 | 1.790 | 2.6× |
| M_plus | 11.646 | 2.321 | 5.0× |
| LiM_plus | 9.775 | 1.861 | 5.3× |
| LiM_2plus | 11.375 | 2.392 | 4.8× |
| 单分子四态 | 37.367 | 8.443 | **4.4×** |
| 全扩 11 分子 | 411 core-h | **≈93 core-h** | 4.4× |

### 3.3 各阶段预算

| 阶段 | 腿数 | 旧 ESTIMATE | **实测中心估计** | 实测区间 |
|---|---|---|---|---|
| P0（3 个新家族 × free 对） | 6 | ≈49 | **≈12.4** | 1.5 – 22 |
| P1（补 Li 对凑四态） | +6 | ≈63 | **≈13.0** | 1.9 – 24 |
| P2（4 分子四态） | 16 | ≈150 | **≈33.8** | 4.6 – 61 |
| P3（4 分子四态） | 16 | ≈150 | **≈33.8** | 4.6 – 61 |
| 全扩（11 分子四态） | 44 | 411（575 – 904） | **≈93** | 13 – 169 |

区间取"每分子都按池内最便宜/最贵分子计"的极端，不是置信区间。

**五处必须声明的限制**：

1. P0/P1/P2/P3 是**按同态中位数外推的估计**，不是实测；不得作为承诺值。
2. 新增的 siloxane / sulfite / sultone 家族**没有同家族成本锚点**，不确定性最大；
   HMDSO 原子数更多（2 个 Si + 6 个 Me），实际很可能落在区间上半。
3. 准备 pass **全部是 wall 推导**，且已知本地机器在部分分子上比集群慢（calibration
   比值最低 0.657），因此这 53.36 core-h 系统性**偏高**；方向明确但未修正。
4. 更上游的几何来源（`work/wp2prod/*/*/geom.xyz` 怎么来的）**没有记录**，未计量。
5. 旧 411 core-h 的错误不是算术错误，而是**口径错误**：NumFreq 要做解析 Hessian，
   AnFreq 用数值频率，二者成本本就不该混用；而且旧账本还漏掉了"每个 label 跑两次"。
   任何成本声明都必须写明是哪一层、算了几次。

---

## 四、建议的分阶段方案

按"先小后大、先能回答问题再扩量"排序：

| 阶段 | 内容 | 分子 | 腿 | 实测中心估计 | 能回答什么 |
|---|---|---|---|---|---|
| **P0** | 3 个新家族锚点（ES / PS / HMDSO）**仅 task A 自由对** | 3 | 6 | **≈12.4 core-h** | 新家族的 `S_f` 分离度是否足够 |
| **P1** | 上述 3 个补 Li 两态（凑成四态）| 3 | +6 | **≈13.0 core-h** | 新家族的 `D_coord` 是否比主集更可辨识 |
| **P2** | 8 个同家族扩展中的 4 个（FEC/VC/EA/TEGDME）四态 | 4 | 16 | **≈33.8 core-h** | 同家族内分离度能否提升 |
| **P3** | 其余 4 个（SN/MA/THTO/DEE）四态 | 4 | 16 | **≈33.8 core-h** | 补全 role 覆盖 |

**推荐先做 P0（≈12.4 core-h）**：成本最低，却直接检验"扩池能否提升 `D_coord` 可辨识性"
这一核心假设。若 P0 显示新家族的 `S_f` 分离度仍不足，则后续阶段需要重新设计。
成本口径改正后杠杆比更大："先花 12 再决定是否花 93"，原计划是"先花 49 再决定是否
花 411"。

---

## 五、必须同时满足的前置条件

1. ~~**DEC 成本闭合优先**~~ **已闭合（2026-12-14）**：DEC 的 AnFreq sacct 记录一直存活，
   无需新算力；G3 已从 `NOT_ASSESSABLE` 变为 `ASSESSABLE`，全池 48 腿实测
   49.023916 core-h。见 `G3_ANFREQ_COST_BASIS_20261214.md`。
2. **不改变冻结协议**：若扩池，必须沿用
   `wB97X-D4 / def2-TZVPD / SMD(MeCN) / VeryTightOpt / AnFreq / TightSCF / SlowConv`
   与 `protocol_version 1.3`，否则新旧分子不可比。
3. **停止预算需重新预注册**：12 分子池的 `16/20` 联合规则在更大池上的含义会变
   （剩余候选更多，近耗尽问题缓解），必须在跑之前写死新方案，**不能事后调**。
4. **不得与 WPB2 混算**：扩池是 WPB5 的新 cohort，WPB2 的 48/48 结果保持独立冻结。

---

## 六、本轮未做的事

- 未启动任何新分子 ORCA 计算
- 未修改 extension pool 文件
- 未修改停止预算或评估协议
- 未把 ESTIMATE 写成实测成本
- 未触碰 WPB2 冻结账本与 D5/D6 产物

---

## 七、需要用户裁决的问题

1. **是否授权 P0（ES/PS/HMDSO × task A 自由对，实测中心约 12.4 core-h）？**
2. ~~是否先补 DEC 两腿成本~~ **已解决（2026-12-14）**：DEC 已闭合，G3 可判定。
3. 若扩池，**新 cohort 的停止预算规则**是否沿用 `16/20`，还是按更大池重新预注册？
4. **P0 的起始几何从哪来**：主集各态的 `*_opt.xyz` 由哪条预优化流水线产出？
   新分子必须走同一条，否则新旧分子的协议不可比（见 §五.2）。这一步尚未计量成本。