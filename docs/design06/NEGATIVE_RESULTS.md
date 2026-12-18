# DESIGN-06 NEGATIVE RESULTS (preserved)

1. **M47 (main candidate) fails D6-G1**: b=1 hierarchical RMSE 1.299 vs RK1 0.851; relative reduction -0.553, 95% CI [-3.8159402477762123, 0.245971721574188]; M47 worse in 4/5 folds vs inner-selected M13/M09. Prior feature-mean/shrinkage hurts under dev/test shift; not tuned on test.
2. **Zero-measurement prediction does not beat classical mixing**: M02 b=0 RMSE 4.065; M47 prior 4.388; feature/information-level models are worse. No zero-measurement descriptor/thermo/MD advantage.
3. **Association mechanisms not identifiable**: M20 PSD correlation matrix rank 1/2/3 at b=1/2/3, parameter error 62% at b=3; M22 rank 0; M23 noisy parameter error 2.49; M21 identifiable only in synthetic b>=2; M19/M24 require calibration at b>=1/2 (M24 midpoint b=1 has zero derivative). PSD is a constraint, not observations.
4. **Thermodynamic auxiliary models NOT_IDENTIFIABLE**: 0 exact same DOI/pair/T H^E/V^E/activity matches; M25-M27 not fitted; no mismatched-condition pooling.
5. **Second point/cost policy no win**: M50 sequential M13 all-hit 0.694 vs fixed b1 0.657 but cost/hit 1.982 vs 1.522 (fixed b2 2.900); D6-G5 FAIL; no cost-effective added-measurement rule found beyond default midpoint.
6. **Calibration fails at b=1**: M47 Brier 0.074/ECE 0.054/slope 1.97; M09 ECE 0.071/slope 0.58; M13 slope 0.48; only M13 at b=2 meets all three. No calibrated probability is displayed.
7. **No blind/prospective evidence**: all D01-D05 labels viewed; no untouched DOI (0) and no wet-lab experiment; D6-G8/G9 NOT_TESTED; D05 external pool is retrospective (4 selected of 13; preselected not outcome-based; glycerol/water excluded by stratum/endpoint dT).
8. **Electrolyte family gaps**: nitrile 0 curves, carbonate 10 curves/2 pairs/1 DOI, sulfone 17/10/4, ether 142/37/16 (mostly non-electrolyte-grade); no salt/ternary extrapolation.
9. **M49 stacking** is best separate strategy (RMSE 0.735) but weights rely on M09+M13; not an independent physical theory.
10. **Historical negatives preserved**: D5-G3 FAIL, D4-G0/G2/G3/G5/G8, D3-G3/G5, fixed-charge MD failure, no stable cross-repo descriptor gain; old gates not overwritten.
