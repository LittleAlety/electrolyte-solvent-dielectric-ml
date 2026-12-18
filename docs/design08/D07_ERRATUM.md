# DESIGN-08 D07 ERRATUM / audit

- D06 denominator: 368 curves, 124 pairs, 37 DOI, 36 graph components, 5190 points, 4323 forward tasks, 1104 inverse tasks (M09 b=1 tol=1).
- D6.1 weights: correct and nested explicit implementations match (max diff 0.0); synthetic MSE correct/nested = 5.7500 (hand 5.75), old = 4.8571 (old sum 0.5833); float weight not used as join key.
- R42 inner_fold_scores: research branch fixes `pipeline.py` to `inner_scores[lam][1]`; selected λ folds {'0': 0.6666666666666666, '1': 1.0, '2': 1.0, '3': 1.0, '4': 0.6666666666666666}; R41 folds {'0': 1.0, '1': 1.0, '2': 1.0, '3': 1.0, '4': 0.6666666666666666}; selection unchanged, predictions unaffected (1B audit `outputs/cross_repo_v1/audit/d7_r42_logfix.json`); 1B log fix hash verified.
- R41 curve-RMSE mean vs D6 hierarchical MSE then sqrt: definitions differ; R41/R42 share candidate set R11-R20 and inner folds; weights/selection rule not identical (R41 forward curve mean, R42 inverse all-task hit).
- M09 calibration slope D06 vs D07: different scores/rules/samples (D06 inverse acceptance prob vs D07 common sigma, margin<=1); D07 G8 PARTIAL/NOT_CALIBRATED; not expected equal.
- H703 identity: M09 midpoint RK1 prediction error equals odd/higher-order residual algebraically; oracle AUC=1/corr=1 uses target label; never deployable; oracle excluded from features.
