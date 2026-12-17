# INFORMATION IDENTIFIABILITY REPORT (WP0507)

- Date 2026-12-17; script `scripts/design05/wp0505_0508_shape.py` (WP0507 section); outputs `outputs/design05/wp0507/*`.

## 1. Theory

For E(x)=A s(x) + independent Gaussian noise sigma^2, the MLE/first-order variance is
`Var(Ahat) = sigma^2 / s(x_m)^2`; the optimal single measurement maximizes |s(x_m)|.
This is the standard Fisher/Gauss-Markov result and is not claimed as original theory. The design05 contribution is an independent-system assessment with estimated model/shape uncertainty and comparison to fixed midpoint/grid and D-optimal designs.

## 2. Shape profiles

- dev global s1 (19-grid): argmax at x=0.35, Var(mid)/Var(opt)=0.870; symmetric x(1-x) and family protic/aprotic s1 have argmax at x=0.5 (ratio 1.0); family water s1 argmax 0.35 (0.80).
- Thus the predicted optimal x is shape-dependent (0.35 vs 0.50); with estimated shape from dev, the gain from moving from 0.5 to 0.35 is modest (~13% variance).

## 3. Empirical single-point comparison (independent test and external)

For every curve, fit one amplitude A from one grid point at each x_m and reconstruct the other grid points (`wp0507/single_point_scan.csv`).

| split | x_m | mean RMSE | median RMSE |
|---|---:|---:|---:|
| test | 0.50 (midpoint) | 0.7525 | - |
| test | 0.35 (shape-optimal) | 0.7766 | - |
| test | empirical best x=0.45 | - | - |
| external | 0.50 | 0.8106 | - |
| external | 0.35 | 0.8658 | - |

- Test contrast shape-optimal - midpoint = +0.0241 (95% CI [0.0010, 0.0540], relative +3.2%): midpoint is slightly BETTER, not worse. Equivalence criterion |rel|<=5% and CI within +/-10% is met -> **D5-G2 = PASS_NEGATIVE_EQUIVALENT**. H503 is a negative/equivalence result: shape-optimal single point gives no practical advantage; fixed midpoint is adequate.
- External shows the same direction (midpoint better by 0.055).

## 4. Multi-parameter and robustness

- 3-point D-optimal design on dev K=3 shape basis selects x={0.15,0.50,0.85}. On test curves mean reconstruction RMSE: D-optimal 0.0987 vs fixed {0.25,0.50,0.75} 0.1239 (exploratory; no cluster CI); external 0.3071 vs 0.3205. The gain is small (~20% on mean but not tested for CI; median nearly identical: 0.0302 vs 0.0305).
- Endpoint-error robustness: at ±0.5/1/2 endpoint sigma, single-point amplitude reconstruction error changes (see `wp0507/endpoint_error_robustness.csv`); model shape uncertainty and endpoint errors dominate over the choice of interior measurement point.
- Heteroscedastic/multi-property costs: only approximated; cost-aware selection is handled in WP0520 EVSI (per-unit-cost ranking).

## 5. Verdict

- **D5-G2: PASS_NEGATIVE_EQUIVALENT**; H503: PASS_NEGATIVE_EQUIVALENT. Fixed midpoint is a sufficient formal recommendation; complex single-point shape-optimal acquisition is not justified by these data. This agrees with DESIGN-03/04 negative evidence that target-anchored/complex acquisition does not beat fixed grids.
- Limitations: noise sigma and shape uncertainty are estimated crudely; one-parameter amplitude model; multi-parameter D-optimal needs independent CI testing; only 19-grid and 12 external curves.
