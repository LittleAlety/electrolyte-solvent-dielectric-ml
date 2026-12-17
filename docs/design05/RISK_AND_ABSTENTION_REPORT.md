# RISK AND ABSTENTION REPORT (WP0519)

- Date 2026-12-17; script `scripts/design05/wp0518_0519_calibration_abstention.py`; outputs `wp0519/task_states.csv`, `state_summary.csv`, `threshold_sweep.csv`.
- States assigned without using test labels; threshold p_hit>=0.8 (fixed), unreachable from corrected Looyenga reachability / target-in-endpoint-range, OOD = water stratum or T outside dev range.

## 1. State counts and reliability (1,737 base tasks x budgets)

| budget | state | n | coverage | hit rate |
|---:|---|---:|---:|---:|
| 0 | INFORMATION_SUFFICIENT | 752 | 0.433 | 0.645 |
| 0 | ADDITIONAL_MEASUREMENT_REQUIRED | 544 | 0.313 | 0.377 |
| 0 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 0.398 |
| 0 | TARGET_UNREACHABLE | 270 | 0.155 | 0.774 |
| 1 | INFORMATION_SUFFICIENT | 1,296 | 0.746 | 0.934 |
| 1 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 0.678 |
| 1 | TARGET_UNREACHABLE | 270 | 0.155 | 0.948 |
| 3 | INFORMATION_SUFFICIENT | 1,296 | 0.746 | 1.000 |
| 3 | MODEL_OUT_OF_DOMAIN | 171 | 0.098 | 1.000 |
| 3 | TARGET_UNREACHABLE | 270 | 0.155 | 1.000 |

- At budget 0, "sufficient" coverage is 43.3% with hit only 64.5%: NOT reliable; additional measurement is required for many tasks (31.3%).
- At budget 1, INFORMATION_SUFFICIENT reaches 74.6% coverage with 93.4% hit -> meets the pre-registered >=50% coverage / >=90% hit criterion; budget 3 is 74.6% / 100%.
- INSUFFICIENT_INFORMATION occurs at budget 3 only for tasks below p_hit 0.8 (zero in this dataset because all remaining task-budget rows reached high p_hit).
- Threshold sweep (`threshold_sweep.csv`): at budget 0, max coverage at hit>=0.9 is <=0.25 (H510/H509 limitation); at budget 1, higher coverage/hit trade-off is available.

## 2. Verdict

- **D5-G6 = PARTIAL**: abstention criterion passes at budget>=1 (74.6% coverage, 93.4% hit), but probability calibration fails (Brier/ECE/slope; see DISTRIBUTION_SHIFT_REPORT) and budget-0 reliability is poor.
- **H510 = PARTIAL**; **H509 = FAIL**. Abstention cannot substitute for calibrated probabilities: the state labels are model-based and inherit miscalibration at budget 0.
- Historical D4-G3 PARTIAL and D3-G3 FAIL remain unchanged; this work does not claim they are repaired.

## 3. Limits

- p_hit is the design04 model probability, not a calibrated probability; thresholds fixed at 0.8; OOD rule is simple (water/T), not a learned applicability domain; pair-identity OOD was too strict and was not used.
- The state machine uses model-based expected hit, not measured outcomes; for prospective deployment, states must be accompanied by the calibration caveat and a measurement plan.
