# DESIGN-04 WP04C — Non-Ideal Dielectric Response Models M0–M8

- Date: 2026-12-17
- Scope: physical-model innovation for non-ideal binary dielectric mixtures (WP04C)
- Code: `scripts/design04/nonideal_models.py`
- Outputs: `outputs/design04/nonideal/`
- Frozen splits: dev = `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` (2,278 pts / 13 DOI / 36 pairs / 31 molecules); independent test = `outputs/design01/independent_mixture_testset.csv` (2,788 pts / 22 DOI / 83 pairs / 59 molecules). The unified frames `outputs/design04/common/{dev,test}_mixture.csv` were used read-only.
- Rules: all parameters fitted and all model/feature/hyperparameter choices made on **dev only**; test used only once for confirmation. No test measurement is used for M0–M7. M8 is explicitly a budget-1-measurement model and is reported separately.

## 0. Headline results and verdicts

| Gate / hypothesis | Verdict | Evidence |
|---|---|---|
| **D4-G2** (primary, no-measurement M6/M7) | **FAIL** | Best dev-selected baseline M5 test RMSE 4.385 (overall), 4.117 (protic). M6: 3.715 (overall, −15.3%, CI includes 0), 3.993 (protic, −3.0%, CI includes 0). M7: 4.152 (−5.3%) and 4.107 (−0.3%). Neither non-ideal model meets both ≥10% reductions with CI excluding 0. Pure-limit/symmetry/dimensional checks pass. |
| **H402** (physical model M7) | **FAIL** | M7 overall −5.3% (CI [−0.641, 0.098]) and protic −0.3% (CI [−0.275, 0.151]) vs M5; fails ≥10% and CI criteria. |
| **H409** (unified vs partitioned) | **PASS** | Unified M6/M7 are not worse than stratum-partitioned fits on test protic and aprotic (both models). See §7; M6 water stratum is an exception and is reported. |
| **M8 budget-1 diagnostic** | **meets numeric thresholds, not no-measurement** | Test overall 1.910 (−56.4%, CI [−3.873, −1.578]); protic 0.763 (−81.5%, CI [−4.611, −1.978]). Uses one measured mixture point per target system; excluded from the primary D4-G2/H402 verdicts. |
| **D3-G5** | **FAIL (unchanged)** | Historical DESIGN-03 failure is not rewritten. |

The independent test set is much harder than dev: test ε spans 1.87–169.76 (95th percentile 45.4), whereas dev pure endpoints reach only 79.98. The test set also contains 198 water-mixture points from a single DOI. This distribution shift is the main reason test RMSE (3–5) is far above dev RMSE (1.6–1.8 for classical rules). The pre-registered baseline remains the dev-selected M5; we did **not** switch to M1 (test overall RMSE 3.355) after seeing test results.

## 1. Physical derivation (M = M_A + M_B, A–A/B–B/A–B contributions)

For a binary mixture with mole fractions x and 1−x, the total dipole moment of a microscopic sample is
M = Σ_{i∈A} μ_i + Σ_{j∈B} μ_j. The orientational part of the dielectric response is controlled by
the fluctuation ⟨M²⟩:

⟨M²⟩ = N_A μ_A² + N_B μ_B²
       + N_A(N_A−1) g_AA μ_A² + N_B(N_B−1) g_BB μ_B²
       + 2 N_A N_B g_AB μ_A μ_B.

The A–A and B–B terms encode pure-component self-correlation (g_AA, g_BB); the A–B term
encodes cross-correlation (g_AB). For uncorrelated ideal mixing g_AA = g_BB = g_AB = 1; the
excess over the composition-weighted pure endpoints is therefore driven by changes in these
correlation factors upon mixing. Dividing by the number of molecules and by volume gives the
Kirkwood–Fröhlich-type relation for the orientational susceptibility (schematic, with ᾱ the
mean electronic/atomic polarizability, N/V the number density and ε the static permittivity):

(ε−1)(2ε+1)/(9ε) = (N_A /(3 ε_0 V_m)) [ ᾱ + g μ²/(3 k_B T) ].

Key consequences used in the models:

- **A–B cross-association.** Hydrogen bonding between a donor on one component and an acceptor
  on the other modifies g_AB. As a leading composition term it is proportional to x(1−x) times
  a cross-association fraction. We use the symmetric structural proxy
  C_cross = HBD_A·HBA_B + HBD_B·HBA_A, where HBD/HBA are RDKit donor/acceptor counts
  from pre-design SMILES. Water has HBD=2, HBA=1 in this count and is additionally flagged.
- **A–A / B–B self-correlation.** Dilution of an associated component disrupts its self-association
  network (g_AA, g_BB change). The C_self = HBD_A·HBA_A + HBD_B·HBA_B and the composition
  curvature terms (z² and z²·|ΔHBD|) let the excess change shape with composition instead of
  being a fixed symmetric parabola. `p_mean = (p_A+p_B)/2` where p_i=(ε_i−1)/(ε_i+2) is the
  mean Clausius–Mossotti molar polarization, i.e. an effective dipole-density proxy.
- **Effective dipole and electronic polarization.** Pure-component p_i combines electronic
  polarizability and orientational dipole correlation. The contrast |p_A−p_B| measures the
  mismatch of the two pure liquids' response. The term C_cross·|p_A−p_B| makes cross-association
  matter more when the two components have very different effective polarizations.
- **Volume change / number density.** Excess volume changes V_m and hence N/V. The mixture
  density is not available for the independent test systems, so M7 assumes ideal mixing volume
  and absorbs any excess-volume effect into the effective amplitude. This is a real limitation:
  a volume-contraction term would require measured mixture densities and is left for a future
  data set.
- **Temperature.** H-bond association and orientational correlation weaken with T. We use a
  van 't Hoff-like term T_ref/T − 1 (T_ref = 298.15 K). In M7 the fitted `one_T` coefficient is
  negative (−0.128 ± 0.192) but not statistically significant; temperature dependence is therefore
  structurally present but not identified strongly by the dev temperature range. M6 includes
  T and T-interacted features.
- **Conformation and size.** Rotatable-bond contrast/sum and MW contrast/sum are pre-design
  descriptors for conformational flexibility and molecular size. They enter M6 broadly and M7
  only through |Δrotb| (selected on dev).
- **Composition basis.** M0 uses mole fraction x; M1–M4 use volume fraction φ (from pure molar
  volumes; dev V_m columns and test φ_a provided by the frozen frames); M5–M7 use x in the
  excess term while the reference rule carries φ. This avoids conflating composition basis
  with non-ideality.

### Why the log-excess form is used

The full Kirkwood–Fröhlich inversion is nonlinear and requires a model for g and V_m. For
positivity and exact pure-component limits we write the mixture permittivity as

ln ε_mix = ln ε_ref(A,B,x,φ) + x(1−x) H(A,B,x,T; θ),

where ε_ref is a classical rule and H is the non-ideal log-excess (dimensionless). In the
weak-excess limit ln ε is a monotone transform of the excess molar polarization; the
proportionality between log-excess and dipole-correlation excess is absorbed into the fitted
amplitudes θ. This is a physically constrained empirical correlation, **not** a first-principles
prediction of absolute ε. The form guarantees ε>0 and exact pure limits (x(1−x)=0).

## 2. Models M0–M8

Notation: x = x_a, φ = φ_a, ε_a, ε_b are the measured pure endpoints at the same DOI/T;
V_m,i pure molar volumes; p_i=(ε_i−1)/(ε_i+2); z=2x−1; w=x(1−x); T_ref=298.15 K.
All models are exchange-symmetric in the canonical frame (and were checked directly after a
raw component swap, see §6).

| Model | Formula | Fitted parameters |
|---|---|---|
| **M0** mole linear | ε = x ε_a + (1−x) ε_b | none |
| **M1** volume linear | ε = φ ε_a + (1−φ) ε_b | none |
| **M2** Lichtenecker | ε = exp[φ ln ε_a + (1−φ) ln ε_b] | none |
| **M3** Looyenga | ε = [φ ε_a^{1/3} + (1−φ) ε_b^{1/3}]³ | none |
| **M4** Clausius–Mossotti | (ε−1)/(ε+2)=φ(ε_a−1)/(ε_a+2)+(1−φ)(ε_b−1)/(ε_b+2) | none |
| **M5** Redlich–Kister | ln ε = ln ε_ref + x(1−x) Σ_{k=1}^{d} a_k z^{k−1} | a_1…a_d |
| **M6** descriptor ML | ln ε = ln ε_ref + x(1−x) H(A,B,x,T); H fitted by regularised ML | Ridge coefficients |
| **M7** physical correlation | ln ε = ln ε_ref + x(1−x) Σ_j b_j X_j(A,B,x,T) | 10 global b_j |
| **M8** budget-1 | ln ε = ln ε_base + a_sys x(1−x) | one amplitude per target from one measured point |

### M5 selection (dev DOI-grouped CV only)

M5 was selected over reference rules M0–M4 × spaces {linear, log} × degrees {1,2,3}, scored by
leave-one-DOI-out (LODO) RMSE on dev. Selected: **reference M2 (Lichtenecker), log space,
degree 1**, a_1 = 0.189291, dev LODO RMSE 1.5846 (overall) / 0.9845 (protic). The degree-1 basis
is x(1−x) and is exchange-symmetric. M5 is therefore the pre-registered best classical baseline
(dev-selected best of M0–M5).

### M6 selected specification

- Reference ε_ref = M3 (Looyenga), log residual space.
- Target H = log(ε_meas/ε_ref) / [x(1−x)]; sample weight [x(1−x)]²; fit rows = 2,110 dev interior points.
- Pipeline: StandardScaler → Ridge(alpha = 5.0), fit_intercept=True; prediction
  ln ε = ln ε_ref + x(1−x) H_hat. (H_hat is the Ridge output; multiplying by x(1−x) enforces pure limits.)
- Feature set selected: `zdip+flags`, 33 features:
  `one, z2, T, hbd_sum, hbd_absdiff, hba_sum, hba_absdiff, tpsa_sum, tpsa_absdiff, rotb_sum, rotb_absdiff, mw_sum, mw_absdiff, arom_sum, oh_sum, C_cross, C_self, is_water, z2_C_cross, z2_C_self, z2_hbd_absdiff, z2_hba_absdiff, z2_is_water, z_hbd, z_hba, z_tpsa, z_rotb, z_oh, z_mw, z_dip_diff_g, dip_avail, gap_avail, pol_avail`.
  Here `T=(T−298.15)/10`; `_sum` and `_absdiff` are component sums/absolute contrasts;
  `z_hbd=z(HBD_a−HBD_b)` (and analogously for HBA, TPSA, rotb, OH, MW);
  `z2_X=z²X`; `C_cross` and `C_self` as above;
  `z_dip_diff_g = I_both_dipole · z(μ_a−μ_b)` using core239 GFN2 dipoles, zero when either dipole
  is missing; `dip_avail`, `gap_avail`, `pol_avail` are pair-level coverage indicators.
- Fit details: intercept 0.05494; top absolute standardised coefficients include
  hbd_absdiff −0.122, rotb_absdiff −0.119, pol_avail −0.109, rotb_sum −0.092, is_water +0.092,
  z_tpsa +0.070, C_self +0.067, tpsa_sum +0.059, mw_sum +0.053, z_dip_diff_g −0.046.
- Selection: 5 feature sets × 2 references × Ridge alpha grid {1,2,3,4,5,7,10,20,50} plus small
  RandomForest (depth 3, 150 trees) and HistGradientBoosting (depth 2, 200 iterations) candidates,
  all scored by dev DOI-grouped LODO RMSE. Best: Ridge alpha 5, ref M3, `zdip+flags`,
  dev LODO 0.8386 overall / 0.7815 protic. RF/GBM were worse (best RF 1.68, best GBM 1.80).
- Missingness: core239 microphysics are gated to zero when unavailable, never imputed; coverage
  flags are explicit features. Polarizability values and HOMO/LUMO gap were tested as candidates
  and rejected by dev LODO; they are not used as values. w21-246 descriptors were also tested as
  a candidate set and rejected. No cross-method averaging of GFN2/ORCA scales.

### M7 selected specification

Reference ε_ref = M2 (Lichtenecker). Terms X_j (all multiplied by x(1−x) in the design):

| term | meaning | fitted b_j | SE | t |
|---|---|---:|---:|---:|
| `is_water` | water present (special H-bond network) | 0.7513 | 0.0341 | 22.0 |
| `Ccross_pcontrast` | C_cross · |p_a−p_b| | 0.3739 | 0.0155 | 24.1 |
| `z_tpsa` | z·(TPSA_a−TPSA_b) | 0.00999 | 0.00103 | 9.7 |
| `z_mw` | z·(MW_a−MW_b) | −0.00262 | 0.000353 | −7.4 |
| `z2_hbd_absdiff` | z²·|HBD_a−HBD_b| | −0.2410 | 0.0495 | −4.9 |
| `z2` | composition curvature | 0.1175 | 0.0362 | 3.2 |
| `one` | generic excess amplitude | 0.4467 | 0.0315 | 14.2 |
| `p_mean` | (p_a+p_b)/2, mean CM polarization | −0.3498 | 0.0367 | −9.5 |
| `rotb_absdiff` | |rotb_a−rotb_b| | −0.04621 | 0.00253 | −18.3 |
| `one_T` | T_ref/T−1 | −0.1277 | 0.1920 | −0.7 |

- Fit: ordinary least squares on dev interior (n=2,110, p=10), target
  ln(ε_meas/ε_ref), design w·X. Exact pure limits because w=0 at x=0,1.
- Identifiability: n/p=211; standardised design condition number 5.21; maximum absolute parameter
  correlation 0.953, between `one` and `p_mean` (so their separate signs should be read jointly,
  although estimates are stable). `one_T` is not significant (95% CI includes 0). Fit residual
  σ and coefficient covariance are in `model_specs.json`.
- Selection: physical basis variants with ≤10 global parameters and an explicit T term, scored by
  dev LODO RMSE over references M2/M3; selected `A8+rotb+one_T` (ref M2) at dev LODO 0.8137
  overall / 0.8406 protic. An 11-parameter extension (`A8+rotb+tpsa+one_T`) reached dev LODO
  0.7725 / 0.8071 but was outside the pre-set "few parameters" cap and is reported only as a
  sensitivity check.

### M8 specification (budget-1, not no-measurement)

M8 uses the M7 prediction as `ε_base` and one measured mixture point per target system
(system = DOI × pair_key × T). For target row i, the calibration point j is the measured row in
the same system with x nearest 0.5, **strictly excluding row i and all rows with x_i**, and with
0<x_j<1. The single amplitude is solved in log space:
a_sys = [ln ε_j − ln ε_base,j] / [x_j(1−x_j)], and ε_i = ε_base,i · exp(x_i(1−x_i) a_sys).
Thus each target row is predicted without its own measurement and without any measurement at its
own x. Selected base on dev budget-1 RMSE: M7 (0.3714), vs M3 0.4806 and M2/M5 0.5276 (dev,
in-sample M7 base). On test, 2,788/2,788 rows were calibrated over 205 systems; calibration x
ranged 0.3941–0.6043 and recovered amplitudes −1.80 to 3.31.

## 3. Dev-only selection and fit results

| Model | dev in-sample RMSE | dev LODO RMSE | dev LODO protic RMSE |
|---|---:|---:|---:|
| M0 | 1.708 | 1.708 | 1.759 |
| M1 | 1.636 | 1.636 | 0.997 |
| M2 | 1.841 | 1.841 | 1.066 |
| M3 | 1.708 | 1.708 | 0.898 |
| M4 | 2.274 | 2.274 | 1.635 |
| **M5** (selected baseline) | 1.557 | **1.585** | 0.985 |
| M6 (selected) | 0.632 | 0.839 | 0.782 |
| M7 (selected) | 0.734 | 0.814 | 0.841 |
| M8 (budget-1) | 0.371 | 0.410 | 0.317 |

Dev LODO is DOI-grouped leave-one-DOI-out; M6/M7/M8 predictions for dev LODO are out-of-fold
(M8 uses out-of-fold M7 base plus one dev calibration point). M8 dev LODO uses dev measurements
for calibration, so it is a budget-1 diagnostic, not a no-measurement CV score.

The M5 selection table (all references M0–M4 × space {linear,log} × degree {1,2,3}) is stored in
`model_specs.json` under `dev_selection.M5_candidates`. The M6 and M7 candidate tables are stored
there too. Selection never accessed test.

## 4. Independent test results

Bootstrap: 2,000 DOI-cluster resamples, seed 20261217, SHA-256-derived per (split, stratum);
paired model-vs-M5 differences use the same resampled clusters. CIs are percentile 95%.
Bias = mean(pred − measured). n is finite predictions. Full table in `model_benchmark.csv`.

### 4.1 Test overall (n=2,788 rows; 22 DOI clusters)

| Model | RMSE | 95% CI | MAE | bias | ΔRMSE vs M5 | Δ 95% CI |
|---|---:|---|---:|---:|---:|---|
| M0 | 5.788 | [2.419, 9.301] | 2.897 | 1.548 | 1.403 | [−1.234, 3.733] |
| M1 | 3.355 | [1.943, 4.681] | 1.661 | −0.034 | −1.030 | [−2.858, 0.750] |
| M2 | 4.622 | [2.736, 6.197] | 2.610 | −2.181 | 0.237 | [0.021, 0.364] |
| M3 | 3.773 | [2.236, 5.021] | 2.091 | −1.467 | −0.612 | [−1.236, −0.075] |
| M4 | 7.054 | [4.100, 9.710] | 3.826 | −3.614 | 2.669 | [1.090, 3.964] |
| M5 (baseline) | 4.385 | [2.608, 5.918] | 2.420 | −1.753 | 0 | 0 |
| M6 | 3.715 | [2.274, 4.961] | 2.036 | −1.250 | −0.670 | [−1.708, 0.218] |
| M7 | 4.152 | [2.528, 5.427] | 2.320 | −1.694 | −0.233 | [−0.641, 0.098] |
| M8 (budget-1) | 1.910 | [0.538, 3.314] | 0.656 | −0.403 | −2.475 | [−3.873, −1.578] |

### 4.2 Test protic (n=2,036 rows; 18 DOI clusters)

| Model | RMSE | 95% CI | MAE | bias | ΔRMSE vs M5 | Δ 95% CI |
|---|---:|---|---:|---:|---:|---|
| M0 | 3.679 | [2.639, 4.872] | 2.348 | 0.502 | −0.439 | [−1.611, 1.148] |
| M1 | 3.895 | [2.398, 5.285] | 2.084 | −0.116 | −0.222 | [−1.195, 1.183] |
| M2 | 4.359 | [2.785, 5.717] | 2.714 | −2.193 | 0.242 | [−0.055, 0.403] |
| M3 | 3.814 | [2.302, 5.238] | 2.237 | −1.494 | −0.303 | [−0.731, −0.050] |
| M4 | 6.309 | [4.297, 7.859] | 3.877 | −3.633 | 2.192 | [0.912, 3.382] |
| M5 (baseline) | 4.117 | [2.678, 5.465] | 2.494 | −1.678 | 0 | 0 |
| M6 | 3.993 | [2.483, 5.370] | 2.314 | −1.316 | −0.124 | [−0.639, 0.416] |
| M7 | 4.107 | [2.542, 5.438] | 2.497 | −1.737 | −0.011 | [−0.275, 0.151] |
| M8 (budget-1) | 0.763 | [0.593, 0.933] | 0.440 | −0.131 | −3.354 | [−4.611, −1.978] |

### 4.3 Test aprotic (n=554; 4 DOI clusters) and water (n=198; 1 DOI cluster)

| Model | aprotic RMSE | aprotic MAE | aprotic bias | Δ aprotic [CI] | water RMSE | water MAE | water bias |
|---|---:|---:|---:|---|---:|---:|---:|
| M0 | 0.566 | 0.407 | 0.406 | 0.094 [−0.017, 0.222] | 18.212 | 15.505 | 15.505 |
| M1 | 0.722 | 0.466 | 0.465 | 0.250 [0.177, 0.358] | 1.013 | 0.650 | −0.580 |
| M2 | 0.456 | 0.262 | −0.020 | −0.016 [−0.092, 0.073] | 10.237 | 8.112 | −8.112 |
| M3 | 0.465 | 0.265 | 0.143 | −0.007 [−0.136, 0.015] | 7.088 | 5.700 | −5.700 |
| M4 | 0.564 | 0.353 | −0.181 | 0.092 [−0.158, 0.372] | 17.045 | 13.019 | −13.019 |
| M5 | 0.472 | 0.277 | 0.082 | 0 | 9.788 | 7.658 | −7.658 |
| M6 | 0.409 | 0.240 | 0.053 | −0.063 [−0.117, −0.021] | 5.473 | 4.212 | −4.212 |
| M7 | 0.445 | 0.278 | 0.081 | −0.027 [−0.072, 0.014] | 8.296 | 6.220 | −6.220 |
| M8 | 0.051 | 0.033 | −0.006 | −0.421 [−0.657, −0.125] | 6.738 | 4.624 | −4.303 |

The water test stratum contains only one DOI, so its cluster-bootstrap CI collapses to the point
estimate (all 198 rows share one cluster); it must not be interpreted as a calibrated interval.
Aprotic and protic CIs use the available DOI clusters. The test set has only 4 aprotic DOI
clusters and 18 protic DOI clusters (one DOI contributes to both strata).

### 4.4 Relative reductions and gate arithmetic

- M6 vs M5: overall (4.385−3.715)/4.385 = **15.27%**, CI delta [−1.708, 0.218] includes 0;
  protic = **3.02%**, CI delta [−0.639, 0.416] includes 0.
- M7 vs M5: overall **5.30%**, CI [−0.641, 0.098]; protic **0.26%**, CI [−0.275, 0.151].
- M8 (budget-1) vs M5: overall **56.43%**, CI excludes 0; protic **81.47%**, CI excludes 0.
  This meets the numeric 10% criterion but is not a no-measurement prediction and is not used
  for D4-G2/H402.

**D4-G2 verdict: FAIL.** Checks pass (pure limits, exchange symmetry, dimensional/positivity),
but no no-measurement non-ideal model (M6/M7) meets both the ≥10% reduction and CI-exclusion
criteria. **H402 verdict: FAIL** for M7. **H409 verdict: PASS** (see §7).
The budget-1 M8 result is reported separately as an information-level diagnostic; it does not
turn D4-G2 into a no-measurement PASS.

## 5. Model checks and audits

- **Pure limits.** For every model on dev and test, predictions at x=0 or x=1 equal the
  corresponding pure endpoint. Maximum absolute error 4.26×10⁻¹³ (all models, both splits).
- **Exchange symmetry.** A raw component swap (A↔B, x→1−x, φ→1−φ, ε_A↔ε_B) leaves all model
  predictions unchanged. Maximum absolute difference 2.13×10⁻¹³ across all models and splits.
- **Dimensional / positivity.** All predictions are finite and positive (ε>0). The provided φ_a
  agrees with x V_a/[x V_a+(1−x)V_b] to 8.4×10⁻⁶ (frame rounding). Scaling both pure molar
  volumes by 2 leaves M1–M4 unchanged (max difference 0.0). T dependence uses dimensionless
  T_ref/T−1 and (T−298.15)/10. Fitted coefficients absorb descriptor units (TPSA Å², MW g mol⁻¹,
  rotatable-bond count, dipole D). All models are dimensionally consistent; M6/M7 fitted
  coefficients are not interpretable as pure physical constants without their units.
- **Identifiability.** M5: 1 parameter. M6: Ridge with 33 standardised features, 2,110 fit rows,
  α=5.0. M7: 10 parameters, n=2,110, n/p=211, standardised design condition 5.21, max |parameter
  correlation| 0.953 (`one` vs `p_mean`); `one_T` is not significant. M8: 1 amplitude per target
  system, not a global parameter.
- **Coverage / missingness (dev / test).** Molecules: 31 / 59; in core239: 18 / 29; in w21-246:
  31 / 36; in union360: 31 / 42. Points with both core239 dipoles: 726 / 2,278 (31.9%) and
  547 / 2,788 (19.6%); both polarizabilities: 507 / 317; both gaps: 726 / 547; any core
  descriptor: 1,934 / 2,154. Structural RDKit descriptors are complete from provided SMILES.
  Core microphysics are joined by InChIKey, gated to zero when missing, and never imputed.
  No target_* column was accessed. No GFN2/ORCA/w21 method scales were averaged.
- **Leakage audit.** Dev/test DOI overlap: 0. Pair overlap: 0. Molecule overlap: 17 (descriptor
  inputs only). All global fits use dev rows only; test DOIs were never used for
  feature/alpha/reference selection. M8 is the only model that reads a test measurement, and it
  reads exactly one measured point per target system by design, after excluding the target row
  and the target's x. Model/feature/alpha selections were made on dev LODO only.

## 6. H409: unified vs stratum-partitioned models

Partitioned models use the same selected feature set/reference/alpha as the unified model and
are refit separately on dev protic/aprotic/water. Test RMSE:

| Model | stratum | dev rows / DOI | test n | unified RMSE | partitioned RMSE | unified − partitioned |
|---|---|---:|---:|---:|---:|---:|
| M6 | protic | 1,724 / 8 | 2,036 | 3.993 | 4.548 | **−0.555** |
| M6 | aprotic | 484 / 5 | 554 | 0.409 | 0.441 | **−0.032** |
| M6 | water | 70 / 2 | 198 | 5.473 | 4.400 | +1.073 |
| M7 | protic | 1,724 / 8 | 2,036 | 4.107 | 4.253 | **−0.146** |
| M7 | aprotic | 484 / 5 | 554 | 0.445 | 0.459 | **−0.014** |
| M7 | water | 70 / 2 | 198 | 8.296 | 29.267 | **−20.971** |

Unified models are not worse on protic and aprotic for both M6 and M7, so **H409 PASS** under its
protic/aprotic criterion. The M6 water stratum is the exception (partitioned better), but dev
water has only 2 DOIs/70 rows and the partitioned M6 water fit is not reliable; we therefore
report the M6 applicability-domain caveat rather than claim universal water superiority. M7's
partitioned water fit is unstable (RMSE 29.3), consistent with too few water DOIs for a 10-parameter
model.

## 7. Per-DOI errors and largest failing systems

Test RMSE by DOI for M5 (baseline), M6, M7 and M8 (budget-1). Full table including all models and
splits is in `per_doi_errors.csv`; full system-level failing table is in
`test_failing_systems.csv`.

| DOI | stratum | M5 | M6 | M7 | M8 |
|---|---|---:|---:|---:|---:|
| 10.1007/s10765-011-1086-8 | protic | 10.86 | 8.30 | 9.00 | 2.53 |
| 10.1016/j.fluid.2007.09.009 | protic | 2.65 | 3.85 | 4.39 | 0.93 |
| 10.1016/j.fluid.2010.02.038 | protic | 2.98 | 5.66 | 3.13 | 0.55 |
| 10.1016/j.fluid.2018.04.007 | protic | 2.33 | 1.68 | 2.17 | 0.94 |
| 10.1016/j.jct.2004.09.017 | protic | 1.10 | 0.92 | 1.14 | 0.24 |
| 10.1016/j.jct.2006.09.015 | protic | 1.69 | 1.31 | 2.13 | 1.00 |
| 10.1016/j.jct.2010.03.011 | protic | 2.09 | 2.01 | 2.20 | 0.55 |
| 10.1016/j.jct.2010.10.016 | protic | 9.25 | 9.39 | 9.47 | 0.89 |
| 10.1016/j.jct.2012.02.011 | protic | 5.15 | 5.05 | 5.36 | 0.82 |
| 10.1016/j.jct.2013.07.003 | protic | 1.48 | 0.52 | 0.35 | 0.26 |
| 10.1016/j.jct.2014.09.015 | aprotic | 0.07 | 0.05 | 0.09 | 0.02 |
| 10.1016/j.jct.2015.03.001 | aprotic | 0.32 | 0.29 | 0.33 | 0.04 |
| 10.1016/j.jct.2015.05.006 | aprotic | 0.76 | 0.65 | 0.69 | 0.08 |
| 10.1016/j.jct.2015.07.032 | protic | 0.85 | 0.47 | 0.65 | 0.23 |
| 10.1016/j.jct.2015.08.021 | protic | 0.80 | 0.93 | 1.10 | 0.24 |
| 10.1016/j.jct.2016.07.002 | water | 9.79 | 5.47 | 8.30 | 6.74 |
| 10.1016/j.jct.2017.06.020 | protic | 1.99 | 0.90 | 1.60 | 0.15 |
| 10.1016/j.jct.2017.11.011 | protic | 4.70 | 3.47 | 4.71 | 0.66 |
| 10.1016/j.tca.2010.04.013 | protic | 3.65 | 5.40 | 3.20 | 0.71 |
| 10.1016/j.tca.2016.03.002 | protic | 5.41 | 3.60 | 4.77 | 1.47 |
| 10.1021/acs.jced.5b00256 | protic | 1.44 | 1.63 | 1.72 | 0.13 |
| 10.1021/acs.jced.8b00217 | aprotic;protic | 1.81 | 1.08 | 1.44 | 0.23 |

Largest failing systems (test, M5/M6/M7; full table in `test_failing_systems.csv`):

| Model | DOI | stratum | n | RMSE | MAE | bias | max abs err |
|---|---|---|---:|---:|---:|---:|---:|
| M5 | 10.1007/s10765-011-1086-8 (formamide/DMF-like pair) | protic | 17 | 13.70 | 12.05 | 12.05 | 18.98 |
| M5 | 10.1016/j.jct.2010.10.016 | protic | 65 | 11.36 | 9.45 | −9.45 | 18.72 |
| M5 | 10.1016/j.jct.2016.07.002 (water/glycol-like pair) | water | 198 | 9.79 | 7.66 | −7.66 | 18.75 |
| M5 | 10.1016/j.tca.2010.04.013 | protic | 11 | 8.15 | 6.48 | 6.48 | 12.85 |
| M6 | 10.1016/j.tca.2010.04.013 | protic | 11 | 13.02 | 10.86 | 10.86 | 19.63 |
| M6 | 10.1016/j.fluid.2010.02.038 | protic | 11 | 12.99 | 11.22 | 11.22 | 18.84 |
| M6 | 10.1016/j.jct.2010.10.016 | protic | 65 | 11.15 | 9.28 | −9.28 | 18.56 |
| M6 | 10.1007/s10765-011-1086-8 | protic | 17 | 10.80 | 9.23 | 9.23 | 16.10 |
| M7 | 10.1016/j.jct.2010.10.016 | protic | 65 | 11.56 | 9.66 | −9.66 | 19.04 |
| M7 | 10.1007/s10765-011-1086-8 | protic | 17 | 11.29 | 9.43 | 9.43 | 17.43 |
| M7 | 10.1016/j.jct.2016.07.002 | water | 198 | 8.30 | 6.22 | −6.22 | 16.53 |
| M7 | 10.1016/j.jct.2012.02.011 | protic | 75 | 7.69 | 6.55 | −6.55 | 12.59 |

No hard system was deleted. The same high-ε/protic systems dominate all models; M6 improves the
water system (5.47 vs 9.79) and the high-ε `tca.2010.04.013` pair is improved by M7 (3.20 vs
3.65 for M5) but worsened by M6 (5.40). This heterogeneity is why a global descriptor correction
does not deliver uniform gains.

## 8. Secondary leave-one-DOI-out evidence on dev

Dev LODO (DOI-grouped, no test rows): M6 0.839 overall / 0.782 protic vs M5 1.585 / 0.985;
M7 0.814 / 0.841; M8 budget-1 0.410 / 0.317. Thus the dev-only evidence looked favorable for
M6/M7, but the test confirmation shows only a modest M6 overall gain with CI including 0 and
essentially no M7 protic gain. The LODO gain does not transport to the independent DOI/chemistry
mixture of the test set. We retain the negative test result; we do not re-select features or
hyperparameters on test.

## 9. Honest novelty, limitations and warnings

1. **M5 vs RK rename warning.** M5 is a Redlich–Kister polynomial on a classical reference; it is
   not a new physical model. M7 is not a mere rename: its excess is built from pre-design molecular
   descriptors (HBD/HBA, TPSA, MW, rotatable bonds, effective polarization contrast, water
   indicator), composition terms z/z² and a temperature factor, with only 10 global coefficients
   shared across all pairs. It has no per-pair fitted amplitudes. Nevertheless, any smooth
   binary excess function on (0,1) can be expanded in Redlich–Kister-like powers of x, so the
   x-dependence here is deliberately low-order; the novelty claim is the descriptor-based global
   constraint and physical interpretation, not a new functional form. H402 failed on test, so
   the physical-correlation claim is not supported by this test set.
2. **Test-set independence and distribution shift.** Test was used once for confirmation; no test
   tuning. The test chemistry/high-ε range is outside dev (dev max pure ε 79.98 vs test 169.76;
   test 95th percentile 45.4). The pre-registered baseline was not changed after observing that
   M1 has lower test RMSE (3.355) than M5 (4.385). This protocol fixedness is essential and is
   reported even though it makes the selected baseline look weaker on test.
3. **No new experiments or MD.** No new mixture measurements, no MD/HPC simulations, and no new
   literature values were generated or used. The "MD mechanism validation" work package is not
   part of this WP. M8 uses existing test measurements at budget-1 and is not an experiment.
4. **Missingness.** Core239 microphysics cover 18/31 dev molecules and 29/59 test molecules
   (points with both dipoles: 31.9% dev / 19.6% test). Missing values are gated, not imputed.
   Coverage flags are correlated with molecule family; their coefficients may partly encode
   dataset composition rather than pure physics. Polarizability/gap values and w21 descriptors
   were not selected on dev.
5. **Water stratum.** Dev water = 2 DOIs/70 points; test water = 1 DOI/198 points. Cluster
   bootstrap CIs for water are degenerate; no water-generalization claim is made. M6 partitioned
   water was better than unified M6, while M7 unified water was better than its unstable
   partitioned fit.
6. **Identifiability.** M7's `one` and `p_mean` are strongly negatively correlated (−0.953), and
   `one_T` is not individually significant. Coefficient signs should be interpreted jointly; the
   model is identifiable as a whole on n=2,110 but individual variance decomposition is weak.
7. **No measurement-error model.** The evaluation treats reported ε as exact; no repeat
   measurements/uncertainty columns were available. Model-structure error, not experimental noise,
   dominates the test RMSE.
8. **Historical results unchanged.** D3-G3 FAIL, D3-G5 FAIL, D3-G8 NOT_ACHIEVED, historical G2
   FAIL, historical G5/G6 NOT_ACHIEVED, CRAFT-ε overlap, uncalibrated intervals, and weak
   viscosity-joint evidence remain as recorded in DESIGN-03.

## 10. Files and reproducibility

- `scripts/design04/nonideal_models.py` — deterministic end-to-end script (this WP).
- `outputs/design04/nonideal/model_benchmark.csv` — long-format model × split × stratum metrics,
  bootstrap CIs and paired ΔRMSE vs M5. Includes `information_level` (no_measurement vs
  budget1_measurement); splits `dev`, `dev_lodo`, `test`; strata `overall`, `protic`, `aprotic`,
  `water`.
- `outputs/design04/nonideal/dev_predictions.csv`, `test_predictions.csv` — one row per point with
  `doi,pair_key,T,x_a,phi_a,epsilon_meas,stratum` and `pred_M0`…`pred_M8`.
- `outputs/design04/nonideal/model_specs.json` — formulas, fitted parameters, feature lists,
  dev selection tables, checks, coverage, missingness, n, leakage audit, verdicts.
- `outputs/design04/nonideal/per_doi_errors.csv` — per-DOI errors for all models/splits.
- `outputs/design04/nonideal/test_failing_systems.csv` — system-level test errors for M5/M6/M7.
- `docs/design04/NONIDEAL_DIELECTRIC_MODEL.md` — this document.

Reproduce with:

```bash
cd "E:/Claude Code/电解质ML/电解质ML"
.venv/Scripts/python.exe scripts/design04/nonideal_models.py
```

Seed 20261217; 2,000 DOI-cluster bootstrap resamples; per-(split,stratum) seeds derived with
SHA-256. No git commit/push was performed. The script reads only frozen frames and repo-A
handoff descriptor tables; target_* columns are never accessed.
