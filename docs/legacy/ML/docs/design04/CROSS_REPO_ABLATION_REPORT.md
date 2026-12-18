# CROSS-REPO ABLATION REPORT — WP04F (DESIGN-04)

- Date: 2026-12-17. Seed: 20261217. Branch: `design04`.
- Repo B only. Repo A (`E:/Claude Code/电解液溶剂-HB`) and `outputs/design01-03`,
  `data/design04/repoA_handoff/`, and `scripts/design04/common_data.py` were read-only.
- Script: `scripts/design04/cross_repo_ablation.py`.
- Outputs: `outputs/design04/cross_repo/{cross_repo_feature_table.csv,
  ablation_pure_epsilon.csv, ablation_pure_viscosity.csv,
  ablation_mixture_nonideality.csv, ablation_design_risk.csv, cross_repo_audit.json}`.
- **Pre-registered verdict: D4-G5 FAIL; H405 FAIL** (details in §5).
- Historical negative results are unchanged: D3-G3 FAIL, D3-G5 FAIL, D3-G8
  NOT_ACHIEVED, historical G2 FAIL, historical G5/G6 NOT_ACHIEVED, CRAFT-ε
  training overlap, comprehensive risk-score AUC 0.631 (CI crosses 0.5),
  uncalibrated interval coverage (0.143/0.746), viscosity joint design 7 systems
  / joint hit 0.095.

## 1. Data, identities and molecule-level labels

### 1.1 Identity and QC counts

| Item | Count |
|---|---:|
| Union360 | 360 |
| CORE239 / W21-246 / overlap | 239 / 246 / 125 |
| neutral / salt_or_ion_pair / neutral_complex_disconnected | 332 / 27 / 1 |
| W21 donor_atoms == 0 | 62 |
| invalid Li Mulliken keys (n-Hexane, Ethylcyclobutane) | 2 |
| final legal neutral-donor Li set | 156 |
| salt/complex excluded from Li features (A4) | 28 |

Identity is joined by InChIKey. Salt/ion pairs and the neutral metal complex are
excluded from all primary neutral analyses and reported only in the all-label
sensitivity. A4 legal-Li features are used only for the 156 `eligible_neutral_single`
neutral donors with `donor_atoms > 0`; `D_orb`/`D_IP` are ranking proxies only, not
Li+ binding free energies. No `target_*`, GFN2 legality, or EA columns enter any
feature matrix.

### 1.2 Pure-component ε label

`data/dielectric_v04.csv`: 248 rows / 247 InChIKeys. Molecule-level label =
mean `dielectric` over rows with 293.15 ≤ T_K ≤ 303.15.

- Window: 246 rows / 245 unique molecules; all 245 have union360 identities.
- Duplicate averaged: `GAEKPEKOJKCEMS-UHFFFAOYSA-N` (gamma-valerolactone; 36.1 and
  36.9 at 298.15 K → 36.5).
- Outside window (excluded): ethylene carbonate (313.15 K, 90.50) and
  succinonitrile (333.15 K, 56.09).
- Temperature distribution (rows): 298.15 K ≈ 149, 293.15 K 56, 303.15 K 22,
  remaining rows 293.15–303.15 K (full counts in audit JSON).
- Identity classes of the 245 labelled molecules: 217 neutral, 27 salt/ion pair,
  1 neutral metal complex. **n = 245 (all labels); n = 217 (neutral primary);
  n = 88 (primary common complete-case).**

### 1.3 Pure-component viscosity label

`data/viscosity_v02.csv`: 42,941 rows / 1,228 InChIKeys; only 193 InChIKeys occur in
union360. Rigorous dynamic-viscosity filter:

- `value_origin == pa_s_measured` (42,855 rows); 86 kinematic-converted rows were
  excluded (no conversion with unverified provenance).
- `phase == Liquid` (38,783 rows); Gas / supercritical / metastable / liquid-crystal
  rows excluded.
- Window 293.15–303.15 K: 9,596 rows / 1,103 molecules overall; **186 in union360**.
- Per molecule, take the temperature closest to 298.15 K within ±5 K (ties → lower
  T), then mean ln(η/Pa·s) over rows at that T. Selected T is dominated by 298.15 K
  (1,103-molecule distribution in audit JSON).
- Identity classes: 167 neutral, 19 salt/ion pair. **n = 186 (all labels);
  n = 167 (neutral primary); n = 59 (primary common complete-case).**

### 1.4 Units

ε is dimensionless static relative permittivity (label as measured; no transform in
metrics); viscosity label and errors are in ln(Pa·s); dipole in D; polarizability in
a.u.; orbital/energy descriptors in eV; TPSA in Å²; MW in g/mol.

## 2. Feature layers, coverage and fairness

| Layer | Definition | Features used (plus availability flags) | Union360 available | ε labels available | viscosity labels available |
|---|---|---|---:|---:|---:|
| A0 | RDKit descriptors + charge / n_components + family one-hot | 15 numeric + 19 family indicators | 360 | 245 (217 neutral) | 186 (167 neutral) |
| A1 | static DFT, primary = ORCA r2SCAN-3c SP | dipole, polarizability, HOMO, LUMO, gap (5) | 239 | 125 | 131 |
| A1_GFN2 / A1_ORCA_OPT / A1_B3LYP / A1_ALL | static-method robustness | GFN2 (5), ORCA Opt (5), B3LYP (2), all (17) | 239 | 125 | 131 |
| A2 | dipole & polarizability, explicit | GFN2 + ORCA SP/Opt dipole/polarizability (6) | 239 | 125 | 131 |
| A3 | environmental response | GFN2 gas/water free/Li orbitals, environment amplitudes, water−gas shifts (12) | 246 | 245 | 136 |
| A4 | legal Li coordination (QC) | `D_orb`/`D_IP` gas/water (4) | 156 | 155 | 93 |
| A5 | conformer statistics | `donor_atoms`, `rotatable_bonds` (2) | 246 | 245 | 136 |
| A6 | combined physical (coverage-aware) | A0 + A1 + A2 + A3 + A4 + A5 | **88** | **88** | **59** |
| A7 | pair interactions (mixture/risk only) | A0 pair + dipole product/mismatch, polarizability mismatch, HBD×HBA cross, environment amplitudes, flags, T/contrast | — | — | — |

Fairness and missingness:

- Every layer is evaluated against **A0 on exactly the same molecules, folds, model
  family, alpha grid, target transform and metric**.
- Primary analysis: **common complete-case** set where A1 (ORCA SP), A3/A5 (W21), and
  A4 (legal Li) are all available (A6-available). Thus all A0–A6 results use the same
  molecules: ε n = 88 (18 scaffold/family groups), viscosity n = 59 (12 groups).
- Secondary analyses: (i) each layer's maximum-availability set (A0 refit on that
  set); (ii) coverage-aware all-neutral set (ε n = 217, viscosity n = 167) with
  fold-wise median imputation and missing-indicator columns; (iii) all-label
  sensitivity including salts/complex (ε n = 245, viscosity n = 186).
- Grouping: `GroupKFold(5)` by composite group = RDKit Murcko scaffold if non-empty,
  otherwise `acyc:<harmonised family>`. Folds are assigned once per task on neutral
  labelled molecules; subsets inherit those folds. Group counts: ε primary 18 groups,
  neutral coverage 40; viscosity primary 12, neutral coverage 34.
- Primary model: Ridge (standardised; alpha by inner grouped CV; target log10 ε or
  ln η). Secondary: ElasticNet and RandomForest (fixed hyperparameters).
- Primary metric: MAE; also RMSE and Spearman. 95% CI = 2,000-rep cluster bootstrap
  over held-out groups. Permutation check = 5,000-rep paired sign-flip test on
  per-molecule absolute-error differences.

Conformer limitation: `conformer_count` and `Li_motif_count` are
`not_available_in_repo` for all 246 W21 molecules and are not used (explicitly
flagged in the feature table). The 12-molecule Repo A `C_ref`/`C_stat` table is not in
the handoff. GFN2 polarizability is missing for 26/239 CORE239 (147/360 union); it is
imputed fold-wise with an indicator, never dropped silently. ORCA SP is complete for
all 239 CORE239.

## 3. Pure-component ablation results

Brackets are 95% CIs. Δ is layer − A0 on the same rows (negative = improvement).

### 3.1 ε — primary common complete-case (Ridge, n = 88, 18 groups)

| Layer | Features | MAE [CI] | RMSE [CI] | ΔMAE [CI] | ΔMAE% | permutation p |
|---|---:|---:|---:|---:|---:|---:|
| A0 | 34 | 12.81 [7.13, 16.92] | 23.80 [10.95, 30.11] | 0 | 0 | 1.000 |
| A1 (ORCA SP) | 40 | 13.18 [5.13, 20.64] | 40.26 [7.78, 58.58] | +0.37 [−6.16, 5.46] | +2.9 | 0.994 |
| A2 | 42 | 10.60 [6.13, 14.39] | 19.36 [8.93, 25.89] | −2.21 [−6.22, 1.05] | −17.3 | 0.113 |
| A3 | 47 | 16.59 [8.53, 21.98] | 30.28 [11.86, 38.94] | +3.78 [0.87, 5.94] | +29.5 | 0.003 |
| A4 | 40 | 14.04 [7.34, 20.38] | 27.66 [10.70, 36.71] | +1.23 [−0.81, 4.90] | +9.6 | 0.231 |
| A5 | 37 | 14.21 [7.15, 19.72] | 26.47 [11.09, 35.34] | +1.40 [−2.39, 4.43] | +10.9 | 0.370 |
| **A6** | 65 | **21.45 [8.14, 38.38]** | **56.05 [11.49, 100.21]** | **+8.65 [−3.44, 26.07]** | **+67.5** | 0.045 |

Static-method robustness rows: A1_GFN2 +1.26 [−6.08, 6.27];
A1_ORCA_OPT −0.70 [−6.46, 3.66]; A1_B3LYP −3.70 [−6.44, −0.98]
(nominal p = 0.0028, exploratory only); A1_ALL −0.60 [−6.47, 3.37];
A6_EXT +3.95 [−4.96, 9.27]. The A1_B3LYP signal is not the pre-registered A6
comparison and does not replicate across coverage-aware/other tasks.

### 3.2 ε — coverage-aware all-neutral (Ridge, n = 217, 40 groups)

| Layer | Features | MAE [CI] | RMSE [CI] | ΔMAE [CI] | ΔMAE% | p |
|---|---:|---:|---:|---:|---:|---:|
| A0 | 34 | 10.42 [5.29, 16.54] | 26.80 [9.99, 39.96] | 0 | 0 | 1 |
| A1 | 45 | 9.54 [5.57, 13.63] | 19.46 [10.95, 25.90] | −0.88 [−3.51, 1.99] | −8.4 | 0.466 |
| A2 | 47 | 10.70 [6.44, 15.74] | 22.49 [12.30, 31.59] | +0.28 [−2.10, 3.15] | +2.6 | 0.713 |
| A3 | 53 | 11.61 [5.78, 18.87] | 32.32 [10.28, 50.00] | +1.19 [−0.41, 2.85] | +11.4 | 0.033 |
| A4 | 44 | 9.90 [5.56, 15.48] | 21.85 [10.62, 31.06] | −0.52 [−2.08, 1.02] | −5.0 | 0.564 |
| A5 | 37 | 11.40 [5.83, 18.30] | 26.95 [11.40, 39.69] | +0.98 [0.09, 2.29] | +9.4 | 0.031 |
| **A6** | 83 | **13.40 [7.17, 18.71]** | **35.66 [15.60, 47.78]** | **+2.97 [−0.97, 7.80]** | **+28.5** | 0.144 |

Layer-max-availability (ε; A0 refit on each layer set): A1 n=125, MAE 7.05 vs
A0 10.42 (Δ −2.21 [−5.46, 0.12], CI crosses 0); A2 n=125 Δ −1.48 [−4.50, 1.24];
A3 n=217 Δ +1.19; A4 n=155 Δ +0.59; A5 n=217 Δ +0.98; A6 n=88 Δ +8.65.

### 3.3 Viscosity — primary common complete-case (Ridge, n = 59, 12 groups)

| Layer | Features | MAE [CI] | RMSE [CI] | ΔMAE [CI] | ΔMAE% | p |
|---|---:|---:|---:|---:|---:|---:|
| A0 | 34 | 0.903 [0.753, 1.218] | 1.133 [0.976, 1.413] | 0 | 0 | 1 |
| A1 | 40 | 1.217 [0.933, 1.625] | 1.488 [1.178, 1.814] | +0.314 [0.018, 0.521] | +34.7 | 0.000 |
| A2 | 42 | 0.968 [0.700, 1.137] | 1.220 [0.936, 1.365] | +0.065 [−0.179, 0.200] | +7.2 | 0.265 |
| A3 | 47 | 1.133 [0.646, 1.395] | 1.629 [0.880, 1.963] | +0.230 [−0.263, 0.519] | +25.5 | 0.064 |
| A4 | 40 | 0.849 [0.721, 1.137] | 1.094 [0.936, 1.365] | −0.054 [−0.142, 0.006] | −5.9 | 0.196 |
| A5 | 37 | 0.902 [0.749, 1.222] | 1.132 [0.968, 1.425] | −0.001 [−0.008, 0.003] | −0.1 | 0.405 |
| **A6** | 65 | **1.006 [0.600, 1.221]** | **1.348 [0.803, 1.593]** | **+0.103 [−0.337, 0.351]** | **+11.4** | 0.315 |

### 3.4 Viscosity — coverage-aware all-neutral (Ridge, n = 167, 34 groups)

| Layer | Features | MAE [CI] | RMSE [CI] | ΔMAE [CI] | ΔMAE% | p |
|---|---:|---:|---:|---:|---:|---:|
| A0 | 34 | 0.612 [0.470, 0.726] | 0.850 [0.692, 0.998] | 0 | 0 | 1 |
| A1 | 45 | 0.638 [0.497, 0.746] | 0.884 [0.724, 1.031] | +0.027 [−0.002, 0.056] | +4.4 | 0.007 |
| A2 | 47 | 0.649 [0.502, 0.769] | 0.897 [0.740, 1.045] | +0.037 [0.003, 0.072] | +6.0 | 0.033 |
| A3 | 59 | 0.691 [0.540, 0.828] | 0.958 [0.778, 1.126] | +0.079 [0.016, 0.132] | +12.9 | 0.001 |
| A4 | 44 | 0.643 [0.523, 0.742] | 0.891 [0.757, 1.015] | +0.032 [−0.006, 0.063] | +5.2 | 0.118 |
| A5 | 39 | 0.645 [0.521, 0.761] | 0.891 [0.746, 1.039] | +0.033 [0.008, 0.064] | +5.4 | 0.001 |
| **A6** | 91 | **0.699 [0.593, 0.808]** | **0.943 [0.822, 1.081]** | **+0.087 [0.022, 0.173]** | **+14.3** | 0.003 |

Layer-max-availability (viscosity): A1 n=131 Δ +0.090 [0.004, 0.194]; A2 n=131
Δ +0.038 [−0.028, 0.143]; A3 n=117 Δ −0.024 [−0.146, 0.064]; A4 n=93 Δ +0.026
[−0.040, 0.123]; A5 n=117 Δ −0.019 [−0.059, 0.006]; A6 n=59 Δ +0.103.

Secondary-model heterogeneity (exploratory): primary ElasticNet ε A6 ΔMAE −1.95
[−4.10, −0.25] while primary Ridge A6 +8.65; primary RandomForest ε A6 −0.43
[−3.17, 1.04]. Viscosity ElasticNet A6 primary +0.006 [−0.080, 0.051], RandomForest
+0.016 [−0.075, 0.206]; coverage-aware ElasticNet viscosity A6 −0.029
[−0.062, −0.001]. These do not change the pre-registered Ridge primary verdict and
are reported as model-family heterogeneity, not as a rescue.

## 4. Mixture nonideality and design-time risk

### 4.1 Dielectric excess (dev → independent test)

Best classical rule selected on dev by RMSE among mole-linear, vol-linear,
Lichtenecker, Looyenga, CM: **volume-linear (dev RMSE 1.6355)** (Looyenga 1.7076,
mole-linear 1.7079, Lichtenecker 1.8406, CM 2.2737). Target = log(ε_meas/ε_rule);
final prediction = ε_rule·exp(pred). Train: dev 2,278 pts / 13 DOI / 36 pairs;
test: independent 2,788 pts / 22 DOI / 83 pairs.

| Test set / feature set / model | RMSE [CI] | MAE | ΔRMSE vs A0 [CI] |
|---|---:|---:|---:|
| All 2,788, A0_pair Ridge | 3.724 [2.205, 5.288] | 1.921 | 0 |
| All 2,788, A7_pair Ridge | 3.303 [1.922, 4.573] | 1.668 | −0.421 [−0.705, −0.123] |
| All 2,788, A0_pair RF | 3.663 [2.180, 5.016] | 1.757 | 0 |
| All 2,788, A7_pair RF | 3.302 [1.920, 4.627] | 1.711 | −0.361 [−1.038, 0.148] |
| Physical-complete 243 pts / 5 DOI, A0 Ridge | 1.620 | 1.215 | 0 |
| Physical-complete, A7 Ridge | 1.449 | 1.118 | −0.171 [−0.307, 0.291] |
| Physical-complete, A7 RF | 1.762 | 1.221 | +0.589 [−0.209, 1.794] |

A7 physical pair features improve dielectric excess on the full independent test
under Ridge (RMSE −11.3%, DOI-cluster CI excluding 0), but not under RandomForest,
and not on the small physical-complete subset (5 DOI, CI crosses 0). This is a
supporting signal, not a pre-registered D4-G5 criterion.

### 4.2 Viscosity excess on matched data (WP04D output)

`outputs/design04/viscosity/joint_property_dataset.csv` was available at run time.
Rows with non-missing `viscosity_excess` = 334 (8 DOI, 13 pairs, 31 systems; tiers
A/B/C). The source has no dev/test split, so pair-grouped 5-fold OOF CV was used
with DOI-cluster bootstrap. Target = ln(η) − log-linear mole-fraction baseline
(i.e. the provided `viscosity_excess`).

| Subset / feature set / model | RMSE | MAE | ΔRMSE vs A0 [CI] |
|---|---:|---:|---:|
| All 334, A0_pair Ridge | 0.2144 | 0.1531 | 0 |
| All 334, A7_pair Ridge | 0.2165 | 0.1558 | +0.0022 [−0.0375, 0.0274] |
| All 334, A0_pair RF | 0.1965 | 0.1079 | 0 |
| All 334, A7_pair RF | 0.1999 | 0.1089 | +0.0034 [−0.0147, 0.0170] |
| Both components in union 159 pts, A7 Ridge | 0.1396 | 0.1016 | +0.0028 [−0.0063, 0.0074] |

A7 does not improve viscosity excess here; the matched viscosity source has limited
component coverage (only 159/334 rows have both components in union360 and 11 rows
have complete A1+A3+A4 physical features). No dev/test claim is made.

### 4.3 Design-time risk

Labels: dev tasks (1,341 budget-0 tasks, 12 DOI) computed with the budget-0 S1
Looyenga rule on dev-mixture measured endpoints/φ and allowed x ∈ [0.10, 0.90];
dev hit rate 0.856. Test labels are from
`outputs/design03/designability_scores.csv` (1,737 budget-0 tasks, 21 DOI, hit rate
0.557); the reproduction here matched all 1,737 test labels (hit agreement 1.000,
max |Δabs_dev| = 1.8e-15). Task features: mean/min/max of A0 or A6 molecular
columns, structural/physical pair features, and common design-time context
(T, x*, target, endpoints, contrast, model/rule spread, target position). Missing
physical features use fold-train median imputation + indicators. Test evaluation is
independent (train dev DOI, test 21 independent DOI). AUC/Brier 95% CIs are 2,000-rep
DOI-cluster bootstraps.

| Feature set | Model | Test AUC [CI] | Test Brier [CI] |
|---|---|---:|---:|
| classical F_x only | Logistic | 0.856 [0.774, 0.906] | 0.176 [0.133, 0.227] |
| classical F_x only | GBM | 0.808 [0.715, 0.864] | 0.189 [0.142, 0.240] |
| classical F_x + context | Logistic | 0.876 [0.788, 0.934] | 0.170 [0.107, 0.232] |
| classical F_x + context | GBM | 0.894 [0.822, 0.938] | 0.155 [0.110, 0.207] |
| A0 features | Logistic | 0.728 [0.586, 0.819] | 0.272 [0.202, 0.340] |
| A0 features | GBM | 0.842 [0.746, 0.919] | 0.188 [0.119, 0.259] |
| A0 + F_x | Logistic | 0.729 [0.584, 0.817] | 0.275 [0.208, 0.345] |
| A0 + F_x | GBM | 0.845 [0.751, 0.915] | 0.186 [0.121, 0.260] |
| A6 features | Logistic | 0.419 [0.341, 0.516] | 0.452 [0.345, 0.575] |
| A6 features | GBM | 0.862 [0.778, 0.917] | 0.168 [0.116, 0.223] |
| A6 + F_x | Logistic | 0.417 [0.343, 0.519] | 0.456 [0.344, 0.582] |
| A6 + F_x | GBM | 0.863 [0.782, 0.920] | 0.186 [0.129, 0.244] |

A6 vs A0: GBM ΔAUC +0.020 [−0.028, 0.060], ΔBrier −0.020 [−0.045, 0.010]
(both CIs cross 0); Logistic A6 collapses (−0.308 [−0.424, −0.127]) with 257
features and heavy coverage-indicator missingness (an overfitting/coverage warning,
not evidence of value). Classical F_x (and F_x+context) remains stronger than A0/A6
descriptor models. **No evidence that A6 descriptor features improve design-risk
prediction enough to change acquisition; minimum-experiment/acquisition-policy
evaluation was not performed (optional item), and the 04E acquisition work should
retain the classical baseline.**

## 5. D4-G5 / H405 verdict (pre-registered)

Requirement: on pure-component ε and viscosity, scaffold/family-grouped holdout,
A6 vs A0 MAE reduction ≥10% with 95% CI not crossing 0; salt/complex/invalid Li
handled per audit rules.

- **ε (245 labelled; 88 primary common; 217 neutral coverage):** primary Ridge
  A6 vs A0 ΔMAE +8.65 (+67.5%) [−3.44, 26.07]; coverage-aware ΔMAE +2.97 (+28.5%)
  [−0.97, 7.80]. No ≥10% reduction; direction is worse, CI crosses 0 in primary.
- **Viscosity (186 labelled; 59 primary common; 167 neutral coverage):** primary
  Ridge A6 vs A0 ΔMAE +0.103 (+11.4%) [−0.337, 0.351]; coverage-aware +0.087
  (+14.3%) [0.022, 0.173] — CI excludes 0 in the **wrong** direction.
- Neither task meets the ≥10% reduction with CI excluding 0. **D4-G5 = FAIL;
  H405 = FAIL.** Exploratory layer/model signals (A1_B3LYP primary ε; ElasticNet ε
  A6; ElasticNet coverage viscosity A6; A7 mixture excess) do not satisfy the
  pre-registered primary/hold-out criterion and are not substituted for it.

## 6. Physical reasons and feedback to Repo A

Why the microphysical layers do not add independent gain here:

1. **State/phase mismatch:** A1/A2 are gas-phase neutral-molecule electronic
   descriptors (dipole, polarizability, orbitals). ε and viscosity are condensed-
   phase, finite-temperature, liquid properties; gas→liquid polarization,
   density/packing, H-bond networks and viscosity activation are not represented.
2. **Information overlap with A0 and family/group split:** A0 already contains
   HBD/HBA, TPSA, polar surface, rotatable bonds and the family taxonomy. Under a
   scaffold/family-grouped holdout, most of the residual ε/viscosity variation in
   new scaffolds is not explained by gas-phase observables. A3/A5 environmental and
   donor-count features are coarse relative to the group split.
3. **Coverage and missingness:** static DFT exists only for CORE239 while the ε
   label set is W21-246; the primary common complete-case shrinks to 88 ε and 59
   viscosity molecules. Coverage indicators and imputation add dimensions without
   adding physical information for most molecules. A6 has 65–91 features for
   59–217 samples with 12–40 groups, so regularised models are easily destabilised.
4. **Li descriptors are deliberately narrow proxies:** A4 is limited to 156 legal
   neutral donors; A3/A4 do not describe Li+ solvation free energies and cannot be
   expected to predict macroscopic ε/viscosity. GFN2 EA/legality were not used.
5. **Salt/complex structure:** salt/ion pairs and the neutral metal complex are
   excluded from primary neutral analyses; including them (all-label sensitivity)
   does not produce a consistent A6 gain either.

Feedback to Repo A for the next handoff:

- Deliver static DFT (at least GFN2 dipole/polarizability + ORCA SP) for the full
  W21-246 / union360, not only CORE239, especially for W21-only ε-labelled molecules.
- Deliver available conformer statistics (`conformer_count`, ensemble/population
  descriptors, `C_ref`/`C_stat`) for all molecules; currently unavailable in the
  handoff (only 12-molecule study).
- Provide a single consistent family taxonomy across CORE239 and W21-246 (95/125
  overlapping molecules currently differ in family labels) and keep availability
  flags explicit.
- Provide condensed-phase or environment-conditioned descriptors (water/THF/benzene
  free energies, liquid density/volume, H-bond donor/acceptor strengths) rather than
  relying on gas-phase orbitals for ε/viscosity.
- Keep target_* and derived legality/EA columns strictly outside feature tables; add
  method/geometry and applicability-domain flags per column; report QC exclusions
  (donor-free Li, invalid Mulliken states) in machine-readable form.
- For mixture/risk work, provide physical descriptors for all mixture components
  (not only union360) so pair features are not mostly missing.

## 7. Reproducibility, deviations and limitations

- Deterministic script with seed 20261217; full run printed runtime in the audit JSON
  (about 9 minutes on the local machine, under the 10-minute target).
- No changes to Repo A, `scripts/design04/common_data.py`, or outputs/docs/scripts of
  design01–03. No commit/push.
- Primary common complete-case is small and grouped holdout has few effective groups
  (ε 18, viscosity 12); CIs are correspondingly wide. Coverage-aware and all-label
  results are reported alongside to avoid hiding the coverage gap.
- Salt/ion pairs and the neutral metal complex (28) are excluded from primary
  neutral analyses and shown only in the all-label sensitivity; Li features are
  restricted to the 156 legal neutral donors.
- Mixture A7 physical features are missing for mixture components outside union360;
  complete-case and coverage-aware results are both reported. Viscosity nonideality
  uses a separate matched source (no dev/test split) with pair-grouped CV, and only
  11 matched rows have complete A1+A3+A4 physical features.
- Design-risk train (dev) and test (independent) have different failure prevalence
  (0.144 vs 0.443), so Brier reflects prevalence shift; AUC is the more comparable
  discrimination metric.
- Historical negative results remain unchanged and are not rewritten by any
  exploratory signal in this report.
