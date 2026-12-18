# DISTRIBUTION SHIFT REPORT (WP0518)

- Date 2026-12-17; script `scripts/design05/wp0518_0519_calibration_abstention.py`.
- Test labels are used ONLY for final metric evaluation; model fitting, Platt/isotonic calibration and domain weights use dev labels and (for weights) test features only. No test-label calibration.

## 1. Shift decomposition

`outputs/design05/wp0518/shift_decomposition.json`:
- **Prior shift**: dev fail rate 0.144 vs historical test fail rate 0.443 (3.1x). Stratum proportions change modestly (dev protic 0.678/aprotic 0.282/water 0.040; test 0.751/0.192/0.057).
- **Covariate shift**: a logistic domain classifier on the 14 risk features separates dev from test with AUC 0.785. Feature means shift strongly, e.g. contrast_rel 0.83 -> 1.25, abs_F_x 11.6 -> 21.2, model_spread 2.05 -> 5.09, endpoint error 8.32 -> 10.82. Weighted dev Brier 0.116 vs raw test Brier 0.205.
- **Conditional shift / residual calibration error**: even after domain weighting, test calibration remains poor (below); the shift is not fully removed by feature reweighting (dev/test feature sampling and missingness differ).

## 2. Calibration methods (test set, n=1,737)

| method | AUC | Brier | logloss | ECE | slope (logit) | intercept | hit@cov0.5 | max cov for hit0.9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| raw_logistic | 0.857 | 0.205 | 0.614 | 0.199 | 1.180 | 1.641 | 0.700 | 0.25 |
| platt_devOOF | 0.857 | 0.203 | 0.615 | 0.199 | 1.108 | 1.554 | 0.700 | 0.25 |
| isotonic_devOOF | 0.827 | 0.184 | 0.913 | 0.153 | 0.158 | 0.200 | 0.683 | 0.25 |
| stratum_platt | 0.858 | 0.233 | 0.661 | 0.227 | 1.601 | 2.345 | 0.700 | 0.25 |
| weighted_platt_domain (primary) | 0.857 | 0.297 | 0.847 | 0.296 | 4.163 | 8.136 | 0.700 | 0.25 |
| stratum_prior_reweight_platt | 0.857 | 0.201 | 0.607 | 0.194 | 1.141 | 1.545 | 0.700 | 0.25 |

- No method meets Brier<=0.20, ECE<=0.10 and slope in [0.7,1.3]. Platt improves little (Brier 0.203, ECE 0.199); isotonic lowers Brier (0.184) but is over-confident/degenerate (slope 0.158) with worse logloss; domain-weighted Platt is unstable/worse (0.297). **Calibration criteria: FAIL** (H509 FAIL).
- The strongest raw AUC (0.857) survives shift, but reliability/calibration does not.

## 3. Weighted conformal and distribution-robust intervals

Assessed on a zero-shot pair-descriptor amplitude proxy (dev OOF calibration residuals, test residuals; alpha=0.1/0.2):
- alpha=0.10: unweighted split coverage 0.571, width 15.31; domain-weighted 0.498, width 12.67; stratum Mondrian 0.600, width 17.52; worst-DOI-cluster quantile 0.980, width 95.52.
- alpha=0.20: coverage 0.498 / 0.420 / 0.517 / 0.976.
Unweighted and weighted conformal under-cover badly under shift (nominal 0.9 -> 0.50-0.57); distribution-robust worst-cluster intervals cover but are ~6x wider and not useful. Weighted conformal also worsens coverage here due to unstable density ratios. This is an honest negative result (not claimed as a fix).

## 4. Verdict & limits

- **D5-G6 calibration component: FAIL**; overall D5-G6 is PARTIAL because abstention passes at budget>=1 (see RISK_AND_ABSTENTION_REPORT).
- Test labels never used for calibration/weights; domain weights use test features only and are transductive.
- The amplitude proxy is not the risk score; weighted conformal is evaluated on amplitude A1 intervals, not a calibrated probability. No method should be deployed as "calibrated" without external prospective validation.
