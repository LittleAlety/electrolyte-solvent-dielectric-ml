# ENDPOINT ERROR DECOMPOSITION — DESIGN-01.1（修正版）

- 日期：2026-12-17
- 独立测试集：22 新 DOI / 83 对 / 205 组 / 2,788 点（aprotic 554 点/17 对；protic 2,036/65；water 198/1）。
- **修正**：体积分数 `phi1` 改为由实验密度（±5 K）按理想混合计算（2,740 行 density；48 行回退 x 并标注）；
  此前误用 `phi1 = x1`。
- 脚本：`scripts/design01/{endpoint_error_decomposition.py, mix_utils.py}`；
  输出：`outputs/design01/{endpoint_error_decomposition.json, endpoint_error_by_stratum.json}`。

## 1. 总体（组等权 MAE，205 组）

| 规则 | S0（M0 端点）| S1（实验端点）|
|---|---:|---:|
| mole-linear | 8.425 | 2.579 |
| volume-linear | 8.520 | **1.653** |
| Lichtenecker | 8.799 | 2.372 |
| Looyenga | 8.703 | 1.939 |
| Clausius–Mossotti | 9.032 | 3.451 |
| Jouyban–Acree | 8.382 | 1.848 |

## 2. 分层（S1 组等权 MAE）

| 分层 | n 点 | n 对 | mole | Licht | Looyenga | CM |
|---|---:|---:|---:|---:|---:|---:|
| aprotic | 554 | 17 | 0.354 | 0.228 | 0.232 | 0.307 |
| protic | 2,036 | 65 | 2.351 | 2.661 | 2.231 | 3.788 |
| water | 198 | 1 | 15.505 | 8.112 | 5.700 | 13.019 |

（S0：aprotic 6.1–6.4；protic 9.0–9.6；water 9.1–14.2。）

## 3. 结论

1. **端点误差主导**：S0（结构模型端点）MAE 6–9，S1（实验端点）1.65–2.58 →
   端点误差约为混合规则误差的 3–5 倍。
2. 无水中性体系上混合规则误差仅 0.23–0.35（S1），**经典规则已足够**；
   protic 2.2–3.8、water（1 对）样本不足。
3. **S2（Redlich–Kister 校准，严格排除目标点）**：1 点组 MAE 0.669（205 组）、
   3 点 0.103（193 组）。注意 3 点对 3 个系数存在过拟合风险，且是同体系内插值。
4. 与 DESIGN-01 相比，改用密度体积分数后 S1 数值有变化（例如 mole 2.58 不变，
   Lichtenecker 从 1.85→2.37，vol_linear 1.65 最好）→ **混合规则排序对体积分数定义敏感**，
   必须报告所用定义。
