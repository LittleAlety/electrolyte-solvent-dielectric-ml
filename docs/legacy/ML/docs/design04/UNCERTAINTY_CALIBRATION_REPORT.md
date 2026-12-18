# UNCERTAINTY CALIBRATION REPORT — DESIGN-04E

Date: 2026-12-17. Script: `scripts/design04/acquisition_conformal.py`. Seed: 20261217.
This WP owns only `scripts/design04/acquisition_conformal.py`, the files under
`outputs/design04/acquisition/` and this report.  DESIGN-01/02/03 outputs, the
DESIGN-04 common frames and all other DESIGN-04 docs were left untouched.

## 1. Scope, frozen inputs and assumptions

- Test: 1,737 frozen base design tasks (21 DOI / 79 pairs / 193 groups; budgets 0/1/2/3
  evaluated, budget 2 constructed from the same frozen rule because the frozen task file
  contains only 0/1/3).  Curves: 2,788 points / 22 DOI / 83 pairs.
- Dev: 1,341 base tasks (12 task DOIs / 149 groups) and 2,278 curve points / 13 DOI.
  Dev is used for all calibration and prior/hyper-parameter estimation; test labels are
  never used for acquisition-policy selection, conformal calibration or model tuning.
- Canonical orientation `ik_a < ik_b` is used for both dev and test.  Test tasks were
  converted to the canonical frame (`x_star_a = x*` if `ik1 < ik2`, else `1-x*`), which
  leaves the target `epsilon_meas` unchanged.  The test task file's original task_id is
  retained.
- Pure endpoints are the measured S1 endpoints from the curve.  Mixture "measurements"
  are noise-free PCHIP values of the measured curve: **measurement noise and endpoint
  uncertainty are not included** in this WP.  Acquisition points are on a 0.01 grid over
  [0.10, 0.90].  Recommended compositions are on a 0.001 grid over the same interval.
- **Strict target isolation**: every acquisition policy excludes `|x - x*| <= 0.02`;
  the fixed grids are snapped to the nearest allowed grid point when a fixed point would
  hit x*.  No acquisition policy uses the measured target value at x*.  Policies P5/P9/P10
  use the design target `epsilon_target_center` and the current model recommendation, not
  x*.  RK calibration uses only acquired points.  P9/P10 evaluate design loss/hit
  probability at the current model recommendation (the strict-isolation surrogate for x*).
- Fit: Looyenga rule + Redlich-Kister (RK) correction on acquired points with
  `n_coef = min(budget, 3)`; budget 0 uses the uncalibrated Looyenga rule.
- UNREACHABLE means the target is outside the fitted model's achievable range on the
  allowed interval (no root); the target is by construction reachable in the measured
  curve, so `unreachable_frac` is a model-feasibility diagnostic, not a data-level
  impossibility.

## 2. Acquisition policy benchmark (H408)

Policies: P0 none; P1 fixed equal grid (1 pt 0.5; 2 pts 0.25/0.75; 3 pts 0.25/0.5/0.75);
P2 nested midpoint (0.5; 0.5/0.3; 0.3/0.5/0.7); P5 sequential target-anchored;
P6 sequential D-optimal on the RK design; P7 sequential Bayesian expected RK information
gain; P8 adaptive committee disagreement across six classical rules (each RK-calibrated);
P9 expected design loss via MC over the Gaussian posterior; P10 expected hit probability
via MC.  All policies use the same final LS RK fit; only acquisition differs.
DOI-cluster bootstrap: 2000 resamples.

### Overall results (stratum=ALL)

| budget | policy | n | hit_rate | ci_low | ci_high | delta_vs_P1 | delta_ci_low | delta_ci_high | unreachable_frac |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | P0_none | 1737 | 0.5567 | 0.3661 | 0.7132 | 0.0000 | 0.0000 | 0.0000 | 0.1554 |
| 0 | P1_fixed_equal | 1737 | 0.5567 | 0.3869 | 0.7207 | 0.0000 | 0.0000 | 0.0000 | 0.1554 |
| 1 | P0_none | 1737 | 0.5567 | 0.3746 | 0.7249 | -0.3541 | -0.4931 | -0.2218 | 0.1554 |
| 1 | P10_expected_hit | 1737 | 0.9016 | 0.8074 | 0.9702 | -0.0092 | -0.0323 | 0.0000 | 0.0253 |
| 1 | P1_fixed_equal | 1737 | 0.9108 | 0.8254 | 0.9698 | 0.0000 | 0.0000 | 0.0000 | 0.0259 |
| 1 | P2_midpoint | 1737 | 0.9108 | 0.8242 | 0.9692 | 0.0000 | 0.0000 | 0.0000 | 0.0259 |
| 1 | P5_target | 1737 | 0.8330 | 0.6796 | 0.9530 | -0.0777 | -0.1655 | -0.0066 | 0.0276 |
| 1 | P6_dopt | 1737 | 0.9108 | 0.8288 | 0.9698 | 0.0000 | 0.0000 | 0.0000 | 0.0259 |
| 1 | P7_info_gain | 1737 | 0.9108 | 0.8307 | 0.9717 | 0.0000 | 0.0000 | 0.0000 | 0.0259 |
| 1 | P8_committee | 1737 | 0.8158 | 0.6619 | 0.9283 | -0.0950 | -0.1639 | -0.0367 | 0.0449 |
| 1 | P9_expected_loss | 1737 | 0.9062 | 0.8230 | 0.9707 | -0.0046 | -0.0124 | 0.0000 | 0.0253 |
| 2 | P0_none | 1737 | 0.5567 | 0.3666 | 0.7124 | -0.4180 | -0.5835 | -0.2648 | 0.1554 |
| 2 | P10_expected_hit | 1737 | 0.9528 | 0.8936 | 0.9950 | -0.0219 | -0.0666 | 0.0058 | 0.0322 |
| 2 | P1_fixed_equal | 1737 | 0.9747 | 0.9304 | 1.000 | 0.0000 | 0.0000 | 0.0000 | 0.0138 |
| 2 | P2_midpoint | 1737 | 0.9678 | 0.9219 | 0.9962 | -0.0069 | -0.0233 | 0.0007 | 0.0138 |
| 2 | P5_target | 1737 | 0.9528 | 0.8981 | 0.9926 | -0.0219 | -0.0586 | 0.0012 | 0.0294 |
| 2 | P6_dopt | 1737 | 0.9672 | 0.9205 | 0.9970 | -0.0075 | -0.0239 | 0.0000 | 0.0121 |
| 2 | P7_info_gain | 1737 | 0.9856 | 0.9610 | 1.000 | 0.0109 | 0.0000 | 0.0267 | 0.0052 |
| 2 | P8_committee | 1737 | 0.9476 | 0.8483 | 1.000 | -0.0271 | -0.0852 | 0.0035 | 0.0138 |
| 2 | P9_expected_loss | 1737 | 0.9522 | 0.8939 | 0.9931 | -0.0225 | -0.0514 | -0.0020 | 0.0259 |
| 3 | P0_none | 1737 | 0.5567 | 0.3815 | 0.7129 | -0.4433 | -0.6145 | -0.2847 | 0.1554 |
| 3 | P10_expected_hit | 1737 | 0.9885 | 0.9719 | 0.9990 | -0.0115 | -0.0298 | -0.0007 | 0.0196 |
| 3 | P1_fixed_equal | 1737 | 1.000 | 1.000 | 1.000 | 0.0000 | 0.0000 | 0.0000 | 0.0121 |
| 3 | P2_midpoint | 1737 | 1.000 | 1.000 | 1.000 | 0.0000 | 0.0000 | 0.0000 | 0.0069 |
| 3 | P5_target | 1737 | 0.9891 | 0.9747 | 0.9989 | -0.0109 | -0.0249 | -0.0012 | 0.0225 |
| 3 | P6_dopt | 1737 | 0.9724 | 0.9042 | 1.000 | -0.0276 | -0.0909 | 0.0000 | 0.0069 |
| 3 | P7_info_gain | 1737 | 0.9666 | 0.8849 | 1.000 | -0.0334 | -0.1131 | 0.0000 | 0.0086 |
| 3 | P8_committee | 1737 | 0.9643 | 0.9174 | 0.9960 | -0.0357 | -0.0805 | -0.0040 | 0.0138 |
| 3 | P9_expected_loss | 1737 | 0.9862 | 0.9640 | 0.9985 | -0.0138 | -0.0373 | -0.0019 | 0.0201 |

### Budget-3 stratified results

| policy | stratum | n | hit_rate | ci_low | ci_high | delta_vs_P1 |
| --- | --- | --- | --- | --- | --- | --- |
| P10_expected_hit | ALL | 1737 | 0.9885 | 0.9719 | 0.9990 | -0.0115 |
| P10_expected_hit | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P10_expected_hit | protic | 1305 | 0.9946 | 0.9880 | 1.000 | -0.0054 |
| P10_expected_hit | water | 99 | 0.8687 | 0.8687 | 0.8687 | -0.1313 |
| P1_fixed_equal | ALL | 1737 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P1_fixed_equal | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P1_fixed_equal | protic | 1305 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P1_fixed_equal | water | 99 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P6_dopt | ALL | 1737 | 0.9724 | 0.9042 | 1.000 | -0.0276 |
| P6_dopt | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P6_dopt | protic | 1305 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P6_dopt | water | 99 | 0.5152 | 0.5152 | 0.5152 | -0.4848 |
| P7_info_gain | ALL | 1737 | 0.9666 | 0.8849 | 1.000 | -0.0334 |
| P7_info_gain | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P7_info_gain | protic | 1305 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P7_info_gain | water | 99 | 0.4141 | 0.4141 | 0.4141 | -0.5859 |
| P8_committee | ALL | 1737 | 0.9643 | 0.9174 | 0.9960 | -0.0357 |
| P8_committee | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P8_committee | protic | 1305 | 0.9778 | 0.9504 | 1.000 | -0.0222 |
| P8_committee | water | 99 | 0.6667 | 0.6667 | 0.6667 | -0.3333 |
| P9_expected_loss | ALL | 1737 | 0.9862 | 0.9640 | 0.9985 | -0.0138 |
| P9_expected_loss | aprotic | 333 | 1.000 | 1.000 | 1.000 | 0.0000 |
| P9_expected_loss | protic | 1305 | 0.9939 | 0.9879 | 0.9988 | -0.0061 |
| P9_expected_loss | water | 99 | 0.8384 | 0.8384 | 0.8384 | -0.1616 |

**H408 verdict: NOT SUPPORTED (negative result retained).**
Per-budget best complex policy vs P1:
{
  "1": {
    "best_policy": "P6_dopt",
    "delta_vs_P1": 0.0,
    "delta_ci_low": 0.0,
    "delta_ci_high": 0.0,
    "significant_positive": 0
  },
  "2": {
    "best_policy": "P7_info_gain",
    "delta_vs_P1": 0.010938399539435808,
    "delta_ci_low": 0.0,
    "delta_ci_high": 0.026748971193415638,
    "significant_positive": 0
  },
  "3": {
    "best_policy": "P10_expected_hit",
    "delta_vs_P1": -0.011514104778353483,
    "delta_ci_low": -0.029842559020223997,
    "delta_ci_high": -0.0006611811391223166,
    "significant_positive": 0
  }
}

P1 is already at a ceiling at budget 2-3 (hit rate 0.975 / 1.000 overall), so a complex
policy cannot improve there; at budget 1 the paired DOI-cluster CI must exclude 0.
CIs crossing 0 are reported as negative evidence, not as a trend.

## 3. Property prediction intervals (split conformal, H407)

Calibration: dev residuals at the same target type and budget.  Methods: global split
(symmetric absolute residual); stratum Mondrian (aprotic/protic/water); HBD-family
Mondrian (`hbd_a-hbd_b`, fallback to stratum/global if dev n<20/10);
normalized split (score |resid|/s(x), s = std of six rule predictions + 0.05); normalized
stratum; DOI-cluster max (one max-residual statistic per dev DOI, finite-sample conformal
order statistic capped at n; with 13 dev DOI the 95% level is conservative/not strictly
guaranteed).  `n` is observation count; `n_dois` is the number of test DOI clusters;
`n_calibration` is the dev calibration size.  Intervals are centered at the model
prediction.  No width is accepted as success merely because coverage is high: flags mark
width > 2x the global-split width and widths > 50% of median |epsilon|.

### Recommended-x property intervals (nominal 0.80 / 0.90)

| budget | method | nominal | empirical_coverage | ci_low | ci_high | mean_width | width_ratio_vs_global | flag_width_gt_2x_global |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | global_split | 0.8000 | 0.4542 | 0.2582 | 0.6456 | 1.708 | 1.000 | False |
| 0 | stratum_mondrian | 0.8000 | 0.3713 | 0.2070 | 0.5807 | 3.045 | 1.783 | False |
| 0 | family_mondrian | 0.8000 | 0.3800 | 0.2114 | 0.5714 | 3.249 | 1.902 | False |
| 0 | normalized_split | 0.8000 | 0.6114 | 0.3789 | 0.8078 | 6.487 | 3.797 | True |
| 0 | normalized_stratum | 0.8000 | 0.5009 | 0.2676 | 0.7428 | 9.481 | 5.550 | True |
| 0 | cluster_max | 0.8000 | 0.7945 | 0.6463 | 0.9211 | 9.004 | 5.271 | True |
| 0 | global_split | 0.9000 | 0.6079 | 0.3891 | 0.8126 | 3.666 | 1.000 | False |
| 0 | stratum_mondrian | 0.9000 | 0.4732 | 0.2738 | 0.7114 | 3.984 | 1.087 | False |
| 0 | family_mondrian | 0.9000 | 0.6442 | 0.4177 | 0.8532 | 7.530 | 2.054 | True |
| 0 | normalized_split | 0.9000 | 0.7047 | 0.4907 | 0.8894 | 12.536 | 3.420 | True |
| 0 | normalized_stratum | 0.9000 | 0.6356 | 0.4444 | 0.8355 | 14.680 | 4.004 | True |
| 0 | cluster_max | 0.9000 | 0.9914 | 0.9775 | 1.000 | 29.161 | 7.955 | True |
| 1 | global_split | 0.8000 | 0.5509 | 0.3774 | 0.7289 | 0.3486 | 1.000 | False |
| 1 | stratum_mondrian | 0.8000 | 0.5406 | 0.4346 | 0.6609 | 0.8284 | 2.376 | True |
| 1 | family_mondrian | 0.8000 | 0.5544 | 0.4530 | 0.6705 | 0.8904 | 2.554 | True |
| 1 | normalized_split | 0.8000 | 0.6166 | 0.4829 | 0.7368 | 0.8999 | 2.582 | True |
| 1 | normalized_stratum | 0.8000 | 0.6943 | 0.5837 | 0.8238 | 2.880 | 8.262 | True |
| 1 | cluster_max | 0.8000 | 0.8636 | 0.7517 | 0.9432 | 1.964 | 5.633 | True |
| 1 | global_split | 0.9000 | 0.7409 | 0.6045 | 0.8715 | 0.9289 | 1.000 | False |
| 1 | stratum_mondrian | 0.9000 | 0.6563 | 0.5580 | 0.7710 | 1.168 | 1.257 | False |
| 1 | family_mondrian | 0.9000 | 0.7461 | 0.6163 | 0.8698 | 1.473 | 1.586 | False |
| 1 | normalized_split | 0.9000 | 0.8584 | 0.7613 | 0.9410 | 2.114 | 2.276 | True |
| 1 | normalized_stratum | 0.9000 | 0.7876 | 0.6837 | 0.8920 | 3.468 | 3.734 | True |
| 1 | cluster_max | 0.9000 | 0.9775 | 0.9333 | 1.000 | 9.360 | 10.077 | True |
| 2 | global_split | 0.8000 | 0.6649 | 0.5203 | 0.7971 | 0.1888 | 1.000 | False |
| 2 | stratum_mondrian | 0.8000 | 0.5682 | 0.4195 | 0.7191 | 0.2486 | 1.317 | False |
| 2 | family_mondrian | 0.8000 | 0.5682 | 0.4250 | 0.7161 | 0.2652 | 1.405 | False |
| 2 | normalized_split | 0.8000 | 0.7565 | 0.6514 | 0.8422 | 0.4795 | 2.540 | True |
| 2 | normalized_stratum | 0.8000 | 0.6822 | 0.5090 | 0.8352 | 0.5842 | 3.095 | True |
| 2 | cluster_max | 0.8000 | 0.9275 | 0.8315 | 0.9877 | 1.366 | 7.238 | True |
| 2 | global_split | 0.9000 | 0.8031 | 0.6606 | 0.9132 | 0.4337 | 1.000 | False |
| 2 | stratum_mondrian | 0.9000 | 0.6839 | 0.5134 | 0.8388 | 0.4225 | 0.9743 | False |
| 2 | family_mondrian | 0.9000 | 0.8066 | 0.6849 | 0.9012 | 0.4614 | 1.064 | False |
| 2 | normalized_split | 0.9000 | 0.8601 | 0.7694 | 0.9284 | 0.7595 | 1.751 | False |
| 2 | normalized_stratum | 0.9000 | 0.7565 | 0.5760 | 0.9099 | 0.9078 | 2.093 | True |
| 2 | cluster_max | 0.9000 | 0.9292 | 0.8397 | 0.9894 | 1.503 | 3.465 | True |
| 3 | global_split | 0.8000 | 0.6718 | 0.4984 | 0.8101 | 0.0447 | 1.000 | False |
| 3 | stratum_mondrian | 0.8000 | 0.6235 | 0.5212 | 0.7192 | 0.0532 | 1.191 | False |
| 3 | family_mondrian | 0.8000 | 0.6598 | 0.5516 | 0.7529 | 0.0667 | 1.492 | False |
| 3 | normalized_split | 0.8000 | 0.7668 | 0.6247 | 0.8661 | 0.1317 | 2.947 | True |
| 3 | normalized_stratum | 0.8000 | 0.7634 | 0.6573 | 0.8584 | 0.1535 | 3.435 | True |
| 3 | cluster_max | 0.8000 | 0.9396 | 0.8465 | 0.9911 | 0.3249 | 7.272 | True |
| 3 | global_split | 0.9000 | 0.8117 | 0.6611 | 0.9148 | 0.1072 | 1.000 | False |
| 3 | stratum_mondrian | 0.9000 | 0.7634 | 0.6703 | 0.8475 | 0.0941 | 0.8779 | False |
| 3 | family_mondrian | 0.9000 | 0.8152 | 0.7033 | 0.9029 | 0.1307 | 1.220 | False |
| 3 | normalized_split | 0.9000 | 0.8964 | 0.8099 | 0.9590 | 0.2324 | 2.168 | True |
| 3 | normalized_stratum | 0.9000 | 0.8463 | 0.7568 | 0.9162 | 0.2571 | 2.399 | True |
| 3 | cluster_max | 0.9000 | 0.9465 | 0.8589 | 0.9945 | 0.4032 | 3.762 | True |

### Point-level property intervals at a given x (nominal 0.90, budget 0 / 3)

| budget | method | empirical_coverage | mean_width | width_ratio_vs_global |
| --- | --- | --- | --- | --- |
| 0 | global_split | 0.5598 | 3.105 | 1.000 |
| 0 | stratum_mondrian | 0.4888 | 4.087 | 1.316 |
| 0 | family_mondrian | 0.6423 | 5.839 | 1.881 |
| 0 | normalized_split | 0.7561 | 15.370 | 4.950 |
| 0 | normalized_stratum | 0.6997 | 16.952 | 5.460 |
| 0 | cluster_max | 0.9843 | 28.990 | 9.337 |
| 3 | global_split | 0.7528 | 0.1348 | 1.000 |
| 3 | stratum_mondrian | 0.7373 | 0.1913 | 1.419 |
| 3 | family_mondrian | 0.7779 | 0.2196 | 1.629 |
| 3 | normalized_split | 0.8591 | 0.5824 | 4.321 |
| 3 | normalized_stratum | 0.8167 | 0.6015 | 4.463 |
| 3 | cluster_max | 0.9707 | 1.833 | 13.604 |

### Per-stratum coverage example (recommended x, budget 3, global split, nominal 0.90)

| stratum | empirical_coverage | mean_width | mean_doi_coverage | frac_dois_ge_nominal |
| --- | --- | --- | --- | --- |
| ALL | 0.8117 | 0.1072 | 0.7677 | 0.4762 |
| aprotic | 1.000 | 0.1072 | 1.000 | 1.000 |
| protic | 0.8253 | 0.1072 | 0.7846 | 0.4444 |
| water | 0.0000 | 0.1072 | 0.0000 | 0.0000 |

Full per-stratum coverage, all methods/nominals and cluster-level coverage are in
`conformal_coverage.csv` (`mean_doi_coverage`, `min_doi_coverage`,
`frac_dois_ge_nominal`).  Dev-only leave-one-DOI-out and leave-one-pair-out group
coverage feasibility is in `conformal_group_loo.csv`.

**H407 verdict: NOT SUPPORTED / PARTIAL (honest negative).**
Strict interval criterion (non-global method, all three nominal levels 0.80/0.90/0.95,
coverage within +/-0.10 and width ratio <=1.20 for a given target/budget):
0 strict cells passed.  Isolated passing rows are not sufficient
and are reported for transparency:
{
  "points": {
    "n_rows": 30,
    "n_isolated_passing_rows": 0,
    "isolated_passing_examples": []
  },
  "recommended_x": {
    "n_rows": 60,
    "n_isolated_passing_rows": 3,
    "isolated_passing_examples": [
      {
        "budget": 2,
        "method": "family_mondrian",
        "nominal": 0.9,
        "empirical_coverage": 0.8065630397236615,
        "width_ratio_vs_global": 1.0640513174989874
      },
      {
        "budget": 3,
        "method": "stratum_mondrian",
        "nominal": 0.95,
        "empirical_coverage": 0.8652849740932642,
        "width_ratio_vs_global": 0.8501448904230601
      },
      {
        "budget": 3,
        "method": "family_mondrian",
        "nominal": 0.95,
        "empirical_coverage": 0.8721934369602763,
        "width_ratio_vs_global": 1.0446564440911514
      }
    ]
  }
}
Hit-probability ECE (frozen budgets 0/1/3) <= 0.10: True; note that the
per-budget budget-0 ECE fails even though the frozen-pooled ECE passes.
The practical bottleneck is dev-to-test shift in rule residual scale (test is harder),
not the conformal score construction; cluster-max intervals become wide and are flagged.
No over-wide interval is counted as success.

## 4. Design hit probability and composition uncertainty (D4-G3, separated from 3)

Hit probability is computed at the fixed model recommendation, not from the property
interval.  Predictive distribution: Gaussian with mean `pred(x_rec) + dev bias` and scale
`sigma_b * sqrt(1 + leverage)` using dev-calibrated residual sigma/bias at each budget
(stratum-specific with global fallback).  Actual hit is `|epsilon_meas(x_rec) - target| <=
half_width` under the same P1 acquisition.  Composition intervals come from MC inversion
of the calibrated predictive model (128 draws; 5-95% and 10-90% intervals);
they are not the same object as property intervals.

### Hit-probability calibration by budget (primary: stratum-specific sigma+bias)

| budget | n | brier | ece | auc | observed_hit_rate | mean_predicted | slope | intercept |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.0000 | 1737 | 0.2716 | 0.2208 | 0.6945 | 0.5567 | 0.7270 | 0.1701 | -0.1937 |
| 1.000 | 1737 | 0.0667 | 0.0625 | 0.8025 | 0.9108 | 0.9441 | 0.2437 | 0.5154 |
| 2.000 | 1737 | 0.0238 | 0.0235 | 0.9296 | 0.9747 | 0.9971 | 0.4363 | -0.5050 |
| 3.000 | 1737 | 0.0000 | 0.0000 | NA | 1.000 | 1.0000 | NA | NA |

Frozen-budget primary metrics (0/1/3 pooled): {
  "n": 5211,
  "n_positive": 4286,
  "n_negative": 925,
  "brier": 0.11277184290766054,
  "ece": 0.09145583083369949,
  "auc": 0.8856773152060133,
  "mean_predicted": 0.8903680147312437,
  "observed_hit_rate": 0.8224908846670504,
  "logistic_calibration": {
    "intercept": -0.11511515577367638,
    "slope": 0.28492152058169445,
    "intercept_ci": [
      -0.224674789523079,
      -0.005555522024273743
    ],
    "slope_ci": [
      0.26632407486904186,
      0.30351896629434705
    ],
    "se": [
      0.0558977723211238,
      0.00948849271053703
    ]
  },
  "linear_calibration": {
    "intercept": 0.06751884735451794,
    "slope": 0.8479325681307305
  },
  "brier_ci95": [
    0.07365153894031383,
    0.15277807982229832
  ],
  "ece_ci95": [
    0.051857702386265275,
    0.14918529978008868
  ]
}
All-budget (0-3) primary metrics: {
  "n": 6948,
  "n_positive": 5979,
  "n_negative": 969,
  "brier": 0.09051945418370264,
  "ece": 0.0741881454759879,
  "auc": 0.9036364116513058,
  "mean_predicted": 0.917039525771052,
  "observed_hit_rate": 0.8605354058721935,
  "logistic_calibration": {
    "intercept": -0.13008327660977662,
    "slope": 0.30702536379386813,
    "intercept_ci": [
      -0.23876322485018908,
      -0.02140332836936415
    ],
    "slope_ci": [
      0.28903253808267027,
      0.325018189505066
    ],
    "se": [
      0.05544895318388391,
      0.009180013117958092
    ]
  },
  "linear_calibration": {
    "intercept": 0.05343811966743309,
    "slope": 0.8801117765629124
  },
  "brier_ci95": [
    0.0591747560829989,
    0.12110833765604016
  ],
  "ece_ci95": [
    0.043086874290121084,
    0.11874194182056294
  ]
}
Global (non-stratified) comparison, frozen budgets: {
  "n": 5211,
  "n_positive": 4286,
  "n_negative": 925,
  "brier": 0.13936657619527856,
  "ece": 0.10034227519694104,
  "auc": 0.8237863061381493,
  "mean_predicted": 0.7332072205926117,
  "observed_hit_rate": 0.8224908846670504,
  "logistic_calibration": {
    "intercept": 0.8012580126532091,
    "slope": 0.5138626221860828,
    "intercept_ci": [
      0.7215661809777721,
      0.880949844328646
    ],
    "slope_ci": [
      0.45719012356597954,
      0.5705351208061861
    ],
    "se": [
      0.04065909779359025,
      0.02891454011229758
    ]
  },
  "linear_calibration": {
    "intercept": 0.39154397642782424,
    "slope": 0.5877559523907997
  },
  "brier_ci95": [
    0.11954579739989653,
    0.15907978785205507
  ],
  "ece_ci95": [
    0.04820532932107985,
    0.178923324900555
  ]
}

Reliability-curve bins are in `hit_probability_calibration.csv` (10 equal-width bins;
predicted = mean predicted probability in bin, observed = empirical hit rate, n = bin count).

### Composition vs property uncertainty (separated)

Composition intervals (MC inversion; coverage of the task solution x*):
{
  "nominal90": {
    "0": {
      "n": 1737,
      "n_finite": 1639,
      "median_width": 0.49024999999999996,
      "mean_width": 0.4528081147040879,
      "coverage_of_x_star": 0.7478411053540587,
      "mean_feasible_frac": 0.8081642199194012
    },
    "1": {
      "n": 1737,
      "n_finite": 1705,
      "median_width": 0.038250000000000006,
      "mean_width": 0.07849780058651025,
      "coverage_of_x_star": 0.6010362694300518,
      "mean_feasible_frac": 0.9661773172135867
    },
    "2": {
      "n": 1737,
      "n_finite": 1737,
      "median_width": 0.020000000000000018,
      "mean_width": 0.04860046056419112,
      "coverage_of_x_star": 0.6770293609671848,
      "mean_feasible_frac": 0.9907887161773172
    },
    "3": {
      "n": 1737,
      "n_finite": 1734,
      "median_width": 0.0050000000000000044,
      "mean_width": 0.023807525951557093,
      "coverage_of_x_star": 0.6822107081174439,
      "mean_feasible_frac": 0.9903254533678757
    },
    "ALL": {
      "n": 6948,
      "median_width": 0.029999999999999916,
      "mean_width": 0.14698349229640498,
      "coverage_of_x_star": 0.6770293609671848,
      "mean_feasible_frac": 0.9388639266695452
    }
  },
  "nominal80": {
    "0": {
      "n": 1737,
      "n_finite": 1639,
      "median_width": 0.4164999999999999,
      "mean_width": 0.39193532641854795,
      "coverage_of_x_star": 0.6787564766839378,
      "mean_feasible_frac": 0.8081642199194012
    },
    "1": {
      "n": 1737,
      "n_finite": 1705,
      "median_width": 0.030000000000000027,
      "mean_width": 0.06485718475073314,
      "coverage_of_x_star": 0.5451928612550374,
      "mean_feasible_frac": 0.9661773172135867
    },
    "2": {
      "n": 1737,
      "n_finite": 1737,
      "median_width": 0.015000000000000013,
      "mean_width": 0.04158952216465169,
      "coverage_of_x_star": 0.6373056994818653,
      "mean_feasible_frac": 0.9907887161773172
    },
    "3": {
      "n": 1737,
      "n_finite": 1734,
      "median_width": 0.0050000000000000044,
      "mean_width": 0.019608996539792388,
      "coverage_of_x_star": 0.6344271732872769,
      "mean_feasible_frac": 0.9903254533678757
    },
    "ALL": {
      "n": 6948,
      "median_width": 0.021499999999999964,
      "mean_width": 0.126075788701394,
      "coverage_of_x_star": 0.6239205526770294,
      "mean_feasible_frac": 0.9388639266695452
    }
  }
}

Gaussian property intervals at the recommended x (same predictive model; coverage of
the true measured epsilon at x_rec):
{
  "0.80": {
    "0": {
      "n": 1737,
      "coverage": 0.4006908462867012,
      "mean_width": 2.294687382604881,
      "mean_doi_coverage": 0.4328042328042327
    },
    "1": {
      "n": 1737,
      "coverage": 0.6321243523316062,
      "mean_width": 1.1938856662679314,
      "mean_doi_coverage": 0.6794853294853296
    },
    "2": {
      "n": 1737,
      "coverage": 0.6856649395509499,
      "mean_width": 0.3934681577234734,
      "mean_doi_coverage": 0.7339065255731924
    },
    "3": {
      "n": 1737,
      "coverage": 0.8065630397236615,
      "mean_width": 0.1154600894112693,
      "mean_doi_coverage": 0.7891975308641976
    }
  },
  "0.90": {
    "0": {
      "n": 1737,
      "coverage": 0.44559585492227977,
      "mean_width": 2.9451993704158617,
      "mean_doi_coverage": 0.4938151354818021
    },
    "1": {
      "n": 1737,
      "coverage": 0.6925734024179621,
      "mean_width": 1.532335663365735,
      "mean_doi_coverage": 0.722005772005772
    },
    "2": {
      "n": 1737,
      "coverage": 0.7236614853195165,
      "mean_width": 0.505010913116352,
      "mean_doi_coverage": 0.7776014109347442
    },
    "3": {
      "n": 1737,
      "coverage": 0.8514680483592401,
      "mean_width": 0.14819142041745537,
      "mean_doi_coverage": 0.8336620169953503
    }
  }
}

Per-task composition interval, property interval, hit probability and actual hit are in
`task_uncertainty.csv` (6,948 task-budget rows, P1 acquisition, budgets 0-3).

### D4-G3 and D3-G3

D4-G3 on the frozen budgets (0/1/3), primary model:
{
  "brier_le_0.20": 1,
  "ece_le_0.10": 1,
  "slope_0.7_1.3_or_intercept_ci_has_0": 0,
  "criteria_passed": 2,
  "verdict": "PARTIAL"
}
D4-G3 on all budgets 0-3, primary model: {
  "brier_le_0.20": 1,
  "ece_le_0.10": 1,
  "slope_0.7_1.3_or_intercept_ci_has_0": 0,
  "criteria_passed": 2,
  "verdict": "PARTIAL"
}
D4-G3 by budget: {
  "0": {
    "brier_le_0.20": 0,
    "ece_le_0.10": 0,
    "slope_0.7_1.3_or_intercept_ci_has_0": 0,
    "criteria_passed": 0,
    "verdict": "FAIL"
  },
  "1": {
    "brier_le_0.20": 1,
    "ece_le_0.10": 1,
    "slope_0.7_1.3_or_intercept_ci_has_0": 0,
    "criteria_passed": 2,
    "verdict": "PARTIAL"
  },
  "2": {
    "brier_le_0.20": 1,
    "ece_le_0.10": 1,
    "slope_0.7_1.3_or_intercept_ci_has_0": 1,
    "criteria_passed": 3,
    "verdict": "PASS"
  },
  "3": {
    "brier_le_0.20": 1,
    "ece_le_0.10": 1,
    "slope_0.7_1.3_or_intercept_ci_has_0": 0,
    "criteria_passed": 2,
    "verdict": "PARTIAL"
  }
}

Calibration-slope definition matters.  Logistic calibration (outcome ~ logit(p)) gives
slope 0.285 on frozen
budgets and 0.307 on all
budgets; linear-probability calibration (outcome ~ p) gives
0.848 and
0.880 respectively.  The
pre-registered slope criterion is judged on the standard logistic definition here, which
fails (slope << 0.7); the linear definition would pass.  This ambiguity is reported rather
than hidden.  Brier and ECE pass on the frozen budgets, but budget 0 alone fails both.

D3-G3 original threshold (coverage >=50% and hit >=90%), re-evaluated at budget 0 using
the new predicted hit probabilities: coverage 0.50 keeps
868 tasks with hit
rate 0.700.
**D3-G3 status: FAIL (retained).**
The historical D3-G3 FAIL is not rewritten unless its original threshold is met.

## 5. Minimum experimental information

Table uses the strong P1 fixed-grid baseline (P0 at budget 0) because no complex policy
was shown to beat it (H408 negative).  `min_budget` is the smallest budget in 0..3 whose
empirical hit rate reaches the target; 4 means not reached within the tested budgets.
CIs are DOI-cluster bootstrap over tasks at the selected budget.  `half_width_tier` is
the task tolerance tier; actual half-width is `max(tier, 5% of target)`.

| stratum | half_width_tier | target_hit | min_budget | reachable_within_0_3 | empirical_hit | ci_low | ci_high |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ALL | 0.5000 | 0.8000 | 1 | True | 0.8774 | 0.7767 | 0.9570 |
| ALL | 0.5000 | 0.9000 | 2 | True | 0.9637 | 0.9054 | 1.000 |
| ALL | 1.000 | 0.8000 | 1 | True | 0.9016 | 0.8062 | 0.9686 |
| ALL | 1.000 | 0.9000 | 1 | True | 0.9016 | 0.8080 | 0.9690 |
| ALL | 2.000 | 0.8000 | 1 | True | 0.9534 | 0.8977 | 0.9928 |
| ALL | 2.000 | 0.9000 | 1 | True | 0.9534 | 0.8981 | 0.9931 |
| aprotic | 0.5000 | 0.8000 | 0 | True | 0.8108 | 0.6667 | 1.000 |
| aprotic | 0.5000 | 0.9000 | 1 | True | 1.000 | 1.000 | 1.000 |
| aprotic | 1.000 | 0.8000 | 0 | True | 0.9459 | 0.8333 | 1.000 |
| aprotic | 1.000 | 0.9000 | 0 | True | 0.9459 | 0.8333 | 1.000 |
| aprotic | 2.000 | 0.8000 | 0 | True | 1.000 | 1.000 | 1.000 |
| aprotic | 2.000 | 0.9000 | 0 | True | 1.000 | 1.000 | 1.000 |
| protic | 0.5000 | 0.8000 | 1 | True | 0.8874 | 0.8077 | 0.9640 |
| protic | 0.5000 | 0.9000 | 2 | True | 0.9862 | 0.9648 | 1.000 |
| protic | 1.000 | 0.8000 | 1 | True | 0.9195 | 0.8538 | 0.9731 |
| protic | 1.000 | 0.9000 | 1 | True | 0.9195 | 0.8546 | 0.9733 |
| protic | 2.000 | 0.8000 | 1 | True | 0.9632 | 0.9127 | 0.9954 |
| protic | 2.000 | 0.9000 | 1 | True | 0.9632 | 0.9141 | 0.9971 |
| water | 0.5000 | 0.8000 | 3 | True | 1.000 | 1.000 | 1.000 |
| water | 0.5000 | 0.9000 | 3 | True | 1.000 | 1.000 | 1.000 |
| water | 1.000 | 0.8000 | 3 | True | 1.000 | 1.000 | 1.000 |
| water | 1.000 | 0.9000 | 3 | True | 1.000 | 1.000 | 1.000 |
| water | 2.000 | 0.8000 | 2 | True | 0.9394 | 0.9394 | 0.9394 |
| water | 2.000 | 0.9000 | 2 | True | 0.9394 | 0.9394 | 0.9394 |

Interpretation: the minimum number of mixture measurements depends strongly on stratum and
on the requested tolerance.  With S1 endpoints and noise-free mixture points, aprotic
systems are often already reliable at budget 0, protic systems need the fixed-grid
measurements, and water is data-poor (1 task DOI / 1 pair) and remains the hardest
stratum.  Numbers should be read with the DOI-cluster CIs and the width/coverage caveats
above: water and aprotic cluster CIs are based on only 1 and 3 DOI clusters respectively
(1000/2000-resample bootstrap CIs from 1 cluster are degenerate and are not evidence of
precision).

## 6. D4-G1 evidence (partial; full gate is WP04B)

Predicted composition uncertainty = `sigma_pred(x_rec) / |d epsilon_pred/dx|`; true
design error = `|x_rec - x*|`.  Predicted property uncertainty vs true `|resid|` is also
reported.  Nominal 80% coverage is reported for the Gaussian property interval and for
the MC composition interval (coverage of x*).

{
  "by_budget": {
    "0": {
      "n_unique_sites": 579,
      "spearman_sigma_x_vs_abs_dx": 0.21164727452733692,
      "spearman_p": 2.7462047841828747e-07,
      "spearman_sigma_pred_vs_abs_resid": 0.5472462915806838,
      "spearman_resid_p": 1.5322762506005992e-46,
      "prop80_coverage": 0.4006908462867012,
      "comp80_coverage_of_x_star": 0.6735751295336787
    },
    "1": {
      "n_unique_sites": 579,
      "spearman_sigma_x_vs_abs_dx": 0.24384688682908218,
      "spearman_p": 2.7673680305950843e-09,
      "spearman_sigma_pred_vs_abs_resid": 0.015625008947082356,
      "spearman_resid_p": 0.7075222046083337,
      "prop80_coverage": 0.6321243523316062,
      "comp80_coverage_of_x_star": 0.542314335060449
    },
    "2": {
      "n_unique_sites": 579,
      "spearman_sigma_x_vs_abs_dx": 0.17636932238084596,
      "spearman_p": 1.970528624898159e-05,
      "spearman_sigma_pred_vs_abs_resid": 0.18154724478199183,
      "spearman_resid_p": 1.1046502308463338e-05,
      "prop80_coverage": 0.6856649395509499,
      "comp80_coverage_of_x_star": 0.6252158894645942
    },
    "3": {
      "n_unique_sites": 579,
      "spearman_sigma_x_vs_abs_dx": 0.2886796697266167,
      "spearman_p": 1.414157011791911e-12,
      "spearman_sigma_pred_vs_abs_resid": 0.2181894563411636,
      "spearman_resid_p": 1.1401390321094153e-07,
      "prop80_coverage": 0.8065630397236615,
      "comp80_coverage_of_x_star": 0.6407599309153713
    }
  },
  "note": "WP04E partial evidence only; CRPS improvement vs first-order Gaussian is a WP04B deliverable."
}

**D4-G1 status: NOT fully adjudicated by WP04E.**  Spearman and 80% coverage evidence are
provided above, but the pre-registered CRPS improvement versus a first-order Gaussian
baseline and the full error-propagation construction are WP04B deliverables.  Do not count
this WP's partial evidence as a D4-G1 PASS.

## 7. Honest negatives / limitations

- S1 endpoints are treated as measured and noise-free; endpoint measurement error is not
  propagated here.  Mixture measurements are noise-free; real laboratory noise would widen
  intervals and change acquisition.
- Dev and test distributions differ materially in Looyenga residual scale (test is
  harder); dev-calibrated conformal intervals can under-cover the independent test,
  especially at budget 0.
- Recommended x is obtained by choosing a grid point minimizing `|pred - target|`; curves
  with multiple roots are not separately resolved (a descriptively low concern for this
  monotone-dominated set).
- H408 is evaluated with DOI-cluster bootstrap on the frozen test tasks; P1's ceiling at
  2-3 measurements makes a significant positive delta essentially unattainable.
- Budget 4/5 extension was not run; budget 2 was constructed from the same frozen rule.
- The hit-probability model is Gaussian and uses dev-estimated residual scales; heavy
  tails / water-specific calibration are only partly represented.  The reliability curve
  is in `hit_probability_calibration.csv`; do not use Brier/ECE alone without checking
  the risk-coverage/D3-G3 behavior.
- No new experiments, MD or literature claims are made here.
