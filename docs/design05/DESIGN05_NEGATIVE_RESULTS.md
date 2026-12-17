# DESIGN-05 NEGATIVE RESULTS (preserved, explicit, not hidden)

- Date 2026-12-17.

## New negative results in DESIGN-05

1. **Amplitude-shape does not beat same-budget Redlich-Kister** (D5-G1 PARTIAL; H501): test 1-point shape_global RMSE 0.7525 vs RK1 0.3371 (+123% worse, CI [0.221,0.676]); 3-point shape_global 0.1239 vs RK3 0.1151 (+7.7%, CI [0.001,0.015]); external same direction. Low-dimensionality (K3 test R2 0.9985) is descriptive, not a predictive edge.
2. **Shape-optimal single point does not beat fixed midpoint** (D5-G2 negative-equivalent): test mean RMSE midpoint 0.7525 vs shape-optimal x=0.35 0.7766; delta +0.024 (CI [0.001,0.054]); empirical best x=0.45 close to midpoint. Fixed midpoint is sufficient.
3. **Pair descriptors do not add independent value** (D5-G3 FAIL; H504): A1 test Ridge R2 negative at all levels; L4 worse than L0 ΔMAE +8.00 CI [4.05,11.60]; RF also negative.
4. **No same-condition excess thermodynamic matches** (D5-G4 NOT_IDENTIFIABLE; H505): 0 exact DOI/pair/T H^E/V^E/activity matches to dielectric; B4/B6 not fitted; mismatched-T/D0I merging rejected.
5. **Viscosity-dielectric common mechanism not supported** (H506 NOT_SUPPORTED; H403 preserved): excess activation vs dielectric overall 0.108 CI [-0.17,0.89], stratum-centered -0.142 CI [-0.30,0.76], only 3 DOI clusters; viscosity joint evidence remains 24 systems, D5-G5 PARTIAL not PASS.
6. **Temperature extrapolation to new systems fails** (WP0516): same-system interpolation MAE 0.262 vs new-system global T model 7.43 (181 cases); do not pool interpolation/extrapolation.
7. **Calibration fails under distribution shift** (H509; D5-G6 calibration component FAIL): dev fail rate 0.144 -> test 0.443; domain AUC 0.785; raw Brier 0.205, Platt 0.203, isotonic 0.184 (ECE 0.153, slope 0.158), weighted 0.297; no method meets Brier/ECE/slope criteria; max coverage at hit>=0.9 is 0.25.
8. **Weighted conformal under-covers; distribution-robust intervals too wide** (WP0518): nominal 0.90 coverage 0.50 (domain-weighted), 0.57 (unweighted), 0.60 (Mondrian); worst-DOI coverage 0.98 with width 95.5 (6x).
9. **Budget-0 abstention unreliable** (WP0519): 43.3% INFORMATION_SUFFICIENT has hit 0.645; only budget>=1 meets 50% coverage/90% hit (74.6%/93.4%), so D5-G6 is PARTIAL.
10. **xTB rigid dimer pilot is unusable for mechanism** (WP0510): strained/repulsive contacts (+38/+48 kcal/mol); apparent correlation -0.977 driven by geometry artifact; DFT/trimers not run; T2 unvalidated.
11. **Polarizable MD remains blocked** (WP0521): no AMOEBA/Drude/fluctuating-charge FF; AM1-BCC unavailable locally; fixed-charge MD dielectric failed historically; no MD results claimed.
12. **0-point external design fails; 1-point only partial** (WP0522/0523): external new-DOI 0-point hit 0/4; 1-point 2/4; mean |eps error| 2.44 -> 0.80; internal 0.50 -> 0.667; no prospective experiment; D5-G9 PARTIAL.
13. **No unified theory chain** (H514 FAIL_PARTITIONED): T1 descriptive, T2 unvalidated, T3 calibration fails; partitioned reporting required.

## Preserved historical negatives (unchanged)

D4-G0 PARTIAL; D4-G2 FAIL; D4-G3 PARTIAL; D4-G5 FAIL; D4-G8 NOT_ACHIEVED; D3-G3 FAIL; D3-G5 FAIL; historical G2 FAIL; historical G5/G6 NOT_ACHIEVED; CRAFT training-overlap uncertainty; fixed-charge MD dielectric failure; no stable cross-repo descriptor gain. DESIGN-04 M8 advantage is one extra mixture measurement, not a zero-measurement model beating baseline. DESIGN-04 C01/C02 historical frozen candidates and their protic failures are preserved; new internal protic candidates remain flagged experiment-assisted.
