# DESIGN-07 NEGATIVE RESULTS

1. **H701-D7 FAIL**: R42 inner-selected representation all-task success 75.91% vs M09 76.45%; diff -0.54pp CI [-1.4492753623188406, 0.2717391304347826]; R41 forward-selected 76.00% (-0.45pp). Task-wise representation selection does not beat fixed RK1/λ=1. Common-grid diff -0.27pp CI [-1.0869565217391304, 0.36231884057971014]; forced recommendation -0.82pp CI [-2.2644927536231885, 0.4528985507246377].
2. **H702 FAIL**: R42-selected forward RMSE 0.962 vs M09 0.851 (relative reduction -0.130); no fixed λ beats λ=1=M09 (0.851).
3. **H703 NOT SUPPORTED as deployable**: oracle odd residual AUC 1.0/corr 1.0 is algebraic identity with M09 midpoint prediction error using target label; cannot be a pre-target feature.
4. **H704 FAIL**: R49 sequential cost/hit 1.704 vs R47 1.317 (worse -29.3%); R48 fixed b2 cost/hit 2.657; second point not worth buying by default.
5. **H705 FAIL**: R51 1.465, R52 1.472, R53 1.474, R54 1.485; structure/dipole/polarizability additions worsen forward RMSE; R55–R60 blocked (Repo A 2.4 absent; 2.3 tables missing).
6. **H706 PARTIAL/GAPS**: nitrile 0 curves; carbonate 10 curves (1 DOI) success 1.0 too small; ether 142 curves success 0.685; sulfone 17 curves 0.510; no family passes coverage+CI transfer; no salt data.
7. **Calibration partial**: b1 Brier/ECE/slope meet thresholds (R42 .085/.056/1.156; M09 .086/.047/1.103) but b2/b3 slope >1.3 (R42 1.492/1.345; M09 b2 1.383); no blind validation; NOT_CALIBRATED displayed.
8. **New data/blind/prospective NOT_TESTED**: no untouched DOI; all 37 DOIs seen; no prospective measurement; seen labels not renamed blind.
9. **Config gaps**: R07/M49 inverse not implemented; R23 RI aux coverage; R31–R34/R40 underdetermined/not valid at b=1; R46 OOF stacking not implemented; R55–R60 missing microphysics; 14 configs blocked (reasons in MODEL_REGISTRY).
10. **Historical negatives preserved**: D06.1 corrected M47 worse than RK1 CI below zero; D6-G1/G2/G5 FAIL; D4/D3 negatives unchanged.
