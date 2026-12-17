# DESIGN03E — Protic systems and non-ideal mixing mechanisms (DESIGN-03E)

- 日期：2026-12-17
- 分支：`design03`；数据：独立测试集（22 DOI / 83 对 / 205 组 / 2,788 点）。
- 脚本：`scripts/design03/nonideal_mechanisms.py`（分析）；
  输出：`outputs/design03/{excess_dielectric_analysis.csv, interaction_classification.csv}`。
- 无新 MD（本轮不做无机制价值的 MD；已有 MD 见 INNOVATION-4）。

## 1. 体系分类（基于化学定义）

| 分层 | 定义 | 组数 | 点数 |
|---|---|---:|---:|
| aprotic | 无水、无 HBD | 49 | 554 |
| protic | 无水、有 HBD（醇/胺/酰胺等）| 145 | 2,036 |
| water | 含水 | 11 | 198 |

更细分类（`interaction_classification.csv`）：按 HBD 总和（0/1/2+）与是否含羧酸/酰胺/醇/
胺等基团，以及 ε 对比度（|ln(e1/e2)| 分档）划分。

## 2. 过量介电响应（相对 Lichtenecker 体积分数参考）

定义：ε^E(x) = ε_exp(x) − ε_Lichtenecker(x)（φ 由实验密度）。

| 分层 | 组数 | 中位 max\|ε^E\| | p90 max\|ε^E\| | 平均 ε^E |
|---|---:|---:|---:|---:|
| aprotic | 49 | **0.25** | 1.02 | +0.02 |
| protic | 145 | **3.14** | 10.90 | +2.09 |
| water | 11 | **16.86** | 18.83 | +8.11 |

**结论**：
1. **aprotic 的过量介电响应很小**（中位 0.25）→ Lichtenecker/经典规则足够；
2. **protic 显著正过量**（中位 3.14、p90 10.90、平均 +2.09）→ 强氢键/取向关联使 ε 高于规则；
3. **water 最大**（中位 16.86、平均 +8.11，但仅 1 个体系/11 组）；
4. 最大过量体系：nitromethane + 2-butoxyethanol（ε^E 最高 19.5）、
   2-propoxyethanol + water（19.4）、以及多个醇/水体系。
5. 过量响应依赖参考规则（本表用 Lichtenecker）；换成 mole-linear 或 Looyenga 数值会变，
   但“protic 正过量、aprotic 近零”的定性结论在 D01-B 的分层 MAE 中一致
   （aprotic S1 MAE 0.23–0.35；protic 2.2–3.8）。

## 3. 物理机制讨论（假说，未做 MD 验证）

- protic 正过量与氢键网络形成（自缔合 + 交叉氢键）使有效偶极关联增强一致；
- 可用候选修正：HBD 交叉项、Kirkwood 关联修正、局域组成模型、带物理边界的低阶 RK
  （见 DESIGN-03E 设计，但本轮未做新拟合/新 MD）；
- **不做无机制价值的 MD**：已有 MD 显示固定电荷力场低估 ε ~0.5×，且 2 ns 仍未完全收敛，
  追加 MD 无法回答“为什么 protic 过量”这一机制问题（需要可极化/显式氢键网络分析）。

## 4. 诚实边界

- 过量量依赖参考规则（Lichtenecker）；未做多参考规则敏感性；
- 无新 MD、无新实验；MD 机制验证（D3-G5）**未达成**；
- water 仅 1 个体系（2-propoxyethanol+water），不能外推。
