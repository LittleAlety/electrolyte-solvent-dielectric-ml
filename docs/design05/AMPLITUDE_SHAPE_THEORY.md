# AMPLITUDE-SHAPE THEORY (WP0505/WP0506/WP0508)

- Date 2026-12-17; script `scripts/design05/wp0505_0508_shape.py`.
- Data: dev 149 curves (13 DOI), historical test 205 curves (22 DOI), external 12 curves (5 pairs, 2 new DOI; one water system excluded here by complete-grid requirements? see wp0505 summary: n_external=12). Reference rule selected on dev only: **vol_linear** (dev RMSE comparison in `wp0505/result_summary.json`).
- Definition: E_eps(x,T) = eps_mix - F_ref(x,T), with F_ref = phi*eps_a + (1-phi)*eps_b (phi measured where present, ideal pure-density phi for external curves). Shapes are PCHIP curves on a 19-point grid x=0.05..0.95 with E(0)=E(1)=0.

## 1. Low-dimensional structure (WP0506)

- Dev uncentered SVD of E matrix (149 curves x 19 grid): first mode explains 97.7% of variance, first 2 modes 99.8%, first 3 modes ~99.9%.
- Independent test projection on dev modes: K=3 reconstruction R2 vs mean 0.9985; external R2 0.844 (n=12).
- Conclusion: excess dielectric curves are strongly low-dimensional (description H502 SUPPORTED). Low dimensionality, however, does not by itself give a predictive gain over flexible same-budget calibration.

## 2. Amplitude-shape models vs same-budget RK (WP0505)

Models compared with equal numbers of measured mixture points (budget 1 or 3): dev-fitted global shape basis (`shape_global`), family-stratum shape basis (`shape_family`), symmetric shape x(1-x) (`shape_sym`), Redlich-Kister (`RK1`, `RK3`), and zero-point classical reference (`classical_ref`). Evaluation RMSE is on grid points not used for calibration.

| split | budget | model | mean RMSE | median RMSE |
|---|---:|---|---:|---:|
| test | 1 | RK1 | 0.3371 | 0.1108 |
| test | 1 | shape_global | 0.7525 | 0.4028 |
| test | 1 | shape_family | 0.3394 | 0.1135 |
| test | 1 | shape_sym | 0.3371 | 0.1108 |
| test | 3 | RK3 | 0.1151 | 0.0255 |
| test | 3 | shape_global | 0.1239 | 0.0305 |
| test | 3 | shape_family | 0.1417 | 0.0538 |
| test | 3 | classical_ref | 2.1264 | 1.2297 |
| external | 1 | RK1 | 0.5887 | 0.6446 |
| external | 1 | shape_global | 0.8106 | 0.7686 |
| external | 3 | RK3 | 0.2837 | 0.2744 |
| external | 3 | shape_global | 0.3205 | 0.3049 |

- Same-budget contrasts (DOI-cluster bootstrap): test 1pt shape_global - RK1 = +0.415 (CI [0.221,0.676], relative +123%); test 3pt shape_global - RK3 = +0.0088 (CI [0.001,0.015], relative +7.7%). Both are worse than RK, CIs exclude 0.
- shape_sym equals RK1 by construction (x(1-x) is the first RK basis function); shape_family at 1pt is close to RK1 (0.339 vs 0.337) but at 3pt is worse (0.142 vs 0.115).
- **D5-G1 verdict: PARTIAL**: criterion (ii) low-dimensional K=3 variance >=80% is met (0.9985 test, 0.844 external); criterion (i) same-budget shape improvement >=10% is NOT met (shape is worse). H501 PARTIAL; low-dimensionality is descriptive, not a new predictive model. D4-G2/D3-G5 remain FAIL/unchanged.

## 3. Response classification (WP0508)

Labels per curve (`wp0508/response_classification.csv`): sign_class, strength (near_ideal/weak/moderate/strong), number of extrema, shape_class. Counts by split/stratum are in `response_classification.csv`, `class_by_stratum_sign.csv`, `class_by_stratum_strength.csv`; e.g. historical test sign classes are negative 113, positive 51, sign_change 41; dev 93/34/22; external 8/0/4.
The classification is operational (relative to vol_linear, amplitude relative to endpoint contrast), not a first-principles taxonomy.

## 4. Limits

- Grid interpolation and shape-basis construction are choices; curves have different T/grids.
- External n=12 and endpoint provenance mixed (see DATA_PROVENANCE).
- Same-budget RK is a strong baseline; amplitude-shape does not beat it on these data.
