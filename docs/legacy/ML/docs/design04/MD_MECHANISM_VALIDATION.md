# MD MECHANISM VALIDATION (WP04H) — BLOCKED / NOT_RUN

- 日期：2026-12-17；分支 `design04`；优先级 P1。
- 结论：**WP04H = BLOCKED（环境不完整）**；本阶段未启动新的生产 MD，不报告任何
  "MD 验证" 结果，不用未收敛短轨迹冒充机制证据。相关门：无 D4-MD 门；WP04C/H402
  的物理机制陈述保持为**假说**。

## 1. 环境审计（实测，2026-12-17）

| 项 | 结果 | 证据 |
|---|---|---|
| WHU-HPC 可达 | 是（`ssh -i ~/.ssh/id_ed25519_whu pengqihang@202114.96.180` 通过；节点 swarm02；用户既有作业 5173006 运行中） | 本次连接实测 |
| 本会话提交新 HPC 作业 | **否** | 未提交（避免资源与无法收敛的探索性轨迹） |
| 本地 OpenMM | 8.6.1（`E:/conda_md/python.exe`） | 导入实测 |
| openff.toolkit / openff.interchange / RDKit | 可用（RDKit 2026.09.2） | 导入实测 |
| openmmforcefields / parmed / mdtraj | **缺失** | 导入实测 |
| 可极化/Drude/fluctuating-charge 力场 | **未安装** | `outputs/b778_md_preflight/md_capability_audit.json` `gap3_polarizable` |
| AM1-BCC 电荷生成 | **不可用**（历史审计）；mmff94/gasteiger 可用但不适合 IL/极性体系 | `outputs/b778_md_preflight/md_capability_audit.json` `gap2_partial_charges` |
| BF4⁻/PF6⁻ 键参数 | 缺失（仅 NTf2⁻ 可 typing 代理） | 同上 `gap1_ff_coverage` |
| 既有固定电荷 MD 介电表现 | 失败（B740 T2 1/12 通过；11/12 低估 ε；ε~0.5×、2 ns 未收敛） | `outputs/b778_md_preflight/md_status.json`、历史 B740/B755 |
| 既有 b778 状态 | `BLOCKED_ENVIRONMENT_INCOMPLETE`（"no MD density/diffusion/epsilon is claimed"） | `outputs/b778_md_preflight/md_status.json` |

**阻塞原因（具体）**：
1. 介电目标需要极化/关联响应（Kirkwood–Fröhlich 的 $g$、偶极涨落），本环境没有经过
   验证的可极化/Drude/fluctuating-charge 力场；固定电荷已证明系统低估 ε。
2. 电荷生成链（am1bcc / AmberTools sqm / NAGL）不可用；mmff94/gasteiger 对强极性/氢键
   溶剂体系不可靠。
3. 完整收敛要求（独立重复、有限尺寸、block bootstrap、有效样本量、介电与黏度分别收敛）
   在单次会话内无法对 5–6 个体系完成；用户明确禁止"无条件延长历史固定电荷 MD"。

## 2. 若环境补齐后的协议设计（未执行）

候选体系（数据驱动选择，待力场可用性最终确认）：

| 类 | 体系 | 选择理由 |
|---|---|---|
| aprotic 近理想 | 正己烷/环己烷；乙腈/DMSO | 低 ε、弱关联，作为对照（近似规则应成立） |
| protic 非理想 | 甲醇/乙醇；2-丙氧基乙醇/水 | 氢键网络 + 正超额介电（03E 中水体系最大） |
| 强关联 | 硝基甲烷/2-丁氧基乙醇 | DESIGN-03E 中过量介电最大（最高 19.5） |

拟比较：纯组分与代表性混合组成（x≈0.25/0.5/0.75），必要时 2–3 个温度。

拟研究量：A–A、B–B、A–B 偶极涨落分解；RDF；氢键寿命/配位；构象分布；密度；扩散；
偶极相关时间；介电响应（涨落公式，区分离子/中性）；可行时的黏度（Green–Kubo 或 NEMD）。

统计与收敛：≥3 独立重复；有限尺寸检查；block bootstrap 与有效样本量（ESS）诊断；
介电与黏度分别报告收敛；固定电荷与可极化力场使用统一物理定义，避免电子极化重复计入。

## 3. 诚实声明

- 无新的 MD 数据、无新的轨迹、无 MD 导出的介电/黏度/机制结论。
- 03E 的过量介电分析与 04C 的 M7/关联模型均为**基于实验数据的唯象/统计物理假说**，
  不声称已由 MD 验证。
- D3-G5 FAIL（protic 物理修正未实现）与 D3-G8 NOT_ACHIEVED 保持；本阶段不改变。
- 解除阻塞的最小行动：(a) 安装带 am1bcc 的 AmberTools/NAGL；(b) 提供可极化或 Drude/
  fluctuating-charge 力场参数（或 OpenFF 可极化线路）；(c) 为 5–6 个体系分配 GPU/CPU 时
  间预算并冻结 MD 协议（含收敛门槛）；(d) 预注册 MD 机制假设与判据。
