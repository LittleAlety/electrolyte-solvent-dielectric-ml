# NOVELTY AND COMPETING THEORIES (DESIGN-05)

- Date 2026-12-17. This is a targeted, not systematic, literature audit. Bibliographic facts should be re-verified before formal publication; no claim of priority over unsearched literature is made.

## 1. Established background (what was already known)

- **Dielectric theory of polar liquids**: Onsager's reaction-field treatment of molecular dipoles in liquids (Onsager, J. Am. Chem. Soc. 1936, 58, 1486-1493, DOI 10.1021/ja01299a050) and Kirkwood-Frohlich short-range dipole correlation factor g; binary-mixture extensions estimate Kirkwood correlation factors and "excess permittivity" from measured static permittivity (e.g., review of non-aqueous binary liquid mixtures: dielectric, refractive and spectral studies, J. Mol. Liq. 2019, https://www.sciencedirect.com/science/article/abs/pii/S0167732218344465). These show that excess/non-ideal permittivity is well known and that interpreting it in terms of dipolar correlations/H-bonding is a long-standing qualitative framework.
- **Classical mixing rules and excess models**: mole/volume linear, Lichtenecker, Looyenga, Clausius-Mossotti; Redlich-Kister polynomials for excess properties; Grunberg-Nissan and Eyring viscosity models; standard excess thermodynamic analysis (H^E, V^E, activity coefficients).
- **Low-dimensional functional descriptions and optimal experimental design**: SVD/PCA of curves, Fisher-information single-point variance Var(Ahat)=sigma^2/s(x)^2, D-optimal design, and response-surface calibration are standard statistical tools, not new theory.
- **Calibration under shift**: Platt scaling, isotonic regression, prior/covariate-shift correction, and weighted conformal prediction (Tibshirani, Barber, Candes, Ramdas, "Conformal Prediction Under Covariate Shift", NeurIPS 2019, arXiv:1904.06019; https://ar5iv.labs.arxiv.org/html/1904.06019) are established methods. Applying them to inverse materials design and reporting failures is engineering/empirical, not a new statistical method.
- **ThermoML and data integration**: ThermoML is an established thermophysical data standard; property database integration is data engineering.

## 2. What DESIGN-05 contributes (new in this program, not claimed as universal novelty)

1. **Explicit same-budget identifiability test of amplitude-shape theory against Redlich-Kister**: dev-fitted low-rank shape bases are compared to RK1/RK3 with the SAME number of measured mixture points, on historical test and new-external DOI systems. Prior mixture-modeling papers rarely separate amplitude from shape with an equal-information baseline. Result: low-dimensionality is real (K1 97.7% dev variance; K3 99.8% test reconstruction) but does not beat same-budget RK; this **negative result/falsification** is the main contribution relative to assuming amplitude-shape is a superior model.
2. **New-external-DOI test of 0-point vs 1-point experiment-assisted inverse design for binary dielectric targets**: using 13 new systems/5 pairs/2 DOIs from unused ThermoML XMLs (alcohol+toluene 303-323 K; glycerol+water), frozen 4 external candidates before validation; 0-point hit 0/4 vs 1-point midpoint-calibrated 2/4; mean |eps error| 2.44 -> 0.80. This provides a real independent external stress test (not prospective) where prior designs mostly used the already-viewed test set.
3. **Explicit data-coverage audit for excess thermodynamics**: zero exact same DOI/pair/T H^E/V^E/activity matches to binary dielectric data in the local 165-XML archive; the thermodynamics-assisted model is reported NOT_IDENTIFIABLE rather than fitted across conditions. This counters a common tendency to pool different-DOI/different-T excess data and claim gain.
4. **Calibration/abstention separation under prior/covariate shift**: domain classifier AUC 0.785, fail-rate shift 0.144->0.443; Platt/isotonic/stratified/domain-weighted/prior-reweighted calibration all fail pre-registered thresholds; abstention at budget>=1 reaches 74.6% coverage/93.4% hit while budget-0 is unreliable. Weighted conformal under-covers (0.50-0.57 at nominal 0.90); worst-cluster intervals are 6x wider. These are negative reliability results with explicit non-use of test labels.
5. **Pair-information falsification**: cheap pair descriptors (HBD/HBA, dipole/polarizability, charge proxies) and a 6-system xTB dimer pilot do not provide transferable gain (A1 R2 negative; L4 worse than L0). The xTB pilot itself exposes rigid-geometry artifacts and is not used to claim mechanism.

## 3. Competing theories / alternatives

- **Kirkwood-Frohlich/correlation-factor theory**: attributes excess permittivity to dipolar correlation (g) and H-bond network changes. Our data are compatible with non-ideal excess but we do NOT estimate g or identify a molecular mechanism; pair descriptors/xTB did not validate it. It remains a competing qualitative explanation, not tested decisively here.
- **Continuum/effective-medium mixing rules** (Lichtenecker/Looyenga/CM): classical rules remain strong baselines; vol_linear is best on dev; non-ideal ML models fail to beat them on historical test (D4-G2 FAIL). T1's low-rank excess is descriptive of residuals, not a replacement theory.
- **Statistical "more physical descriptors improve prediction" hypothesis**: falsified in this batch at the mixture level (L4 worse than L0; thermo not identifiable; MD blocked). Repo-A pure-component non-gain (D4-G5) is consistent.
- **Information-design hypothesis ("target-anchored/complex acquisition beats fixed midpoint")**: falsified/negative-equivalent: midpoint is slightly better than shape-optimal x=0.35 (delta +0.024 CI [0.001,0.054]); D-optimal 3-point gives negligible median gain. Fixed midpoint + one measurement is the defensible recommendation.
- **Unified T1+T2+T3 theory**: not supported. T1 is low-dimensional but not predictive beyond same-budget RK; T2 is unvalidated/unidentifiable; T3 has calibration failure and only budget>=1 abstention. A partitioned theory (descriptive low-rank excess; missing thermodynamic/MD bridge; budget-dependent reliability) is required.

## 4. Engineering vs scientific novelty

- Engineering contributions: unified property database extraction (40,289 rows), independent reference/tests, deterministic pipeline, extended design program with EVSI/state/calibration flags, new frozen candidate pool and external manifests.
- Scientific contributions (limited): same-budget falsification of amplitude-shape advantage; external 0-vs-1-point design stress test; negative thermodynamic matching and calibration results. No new physical law or universal descriptor is claimed.

## 5. Falsifiable predictions for future work

1. If a same-DOI/pair/T dataset of >=10 binary systems with H^E/V^E/activity and static permittivity is acquired, thermodynamic features should reduce held-out excess-curve RMSE by >=10% over B0-B3 with cluster CI excluding 0; if not, the thermodynamics-bridge hypothesis is false.
2. If low-rank shape bases are truly superior, they should beat RK with the same number of measurement points on a larger independent sample; current data refute this (shape worse by 123% at 1 point, 7.7% at 3 points).
3. If polarizable MD is the missing bridge, once AM1-BCC/polarizable FF is available, pure-liquid dielectric and density must pass the WP0521 criteria before any binary prediction; failure refutes the practical bridge.
4. If 1-point design is useful, external/prospective 0-vs-1-point hit difference should persist with >=10 systems and pre-registered tolerances; current n=4 external suggests positive but imprecise.
5. If risk probabilities are to be used for design, a calibration method must achieve Brier<=0.20/ECE<=0.10/slope 0.7-1.3 under shift without test labels; current methods fail.

## 6. Reference caveat

This audit is targeted and dated 2026-12-17; it is not a systematic review. Reference formatting/DOIs were checked for the few key sources above; broader priority claims require a formal literature review.
