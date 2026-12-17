# DESIGN-04 WP04D — Viscosity Data Recovery, Models and Joint ε–Viscosity Evaluation

- Date: 2026-12-17; seed: 20261217; repository B (`LittleAlety/electrolyte-solvent-dielectric-ml`).
- Role: retrospective, provenance-tiered data recovery and model/design evaluation; **no new experiments**.
- Reproduction: `.venv/Scripts/python.exe scripts/design04/viscosity_data.py` then `.venv/Scripts/python.exe scripts/design04/viscosity_models.py`.

## 1. Inputs, provenance and units

| input | role | rows / keys | notes |
|---|---|---|---|
| `outputs/design02/binary_viscosity_candidates.csv` | binary mixture viscosity | 111,664 rows / 2,114 pairs / 786 DOI | scanned ThermoML XML; `prop_name` separates dynamic `Viscosity, Pa*s` (108,569) from `Kinematic viscosity, m2/s` (3,095); x is mole fraction of component 1; component order is tracked via `ik1/ik2` and canonicalised to `ik_a<ik_b` |
| `data/viscosity_v02.csv` | pure-component viscosity | 42,941 rows / 1,228 molecules | units/provenance audited; 193/360 union molecules represented |
| `data/density_v01.csv` | pure liquid densities for molar volumes | 182,154 rows / 2,178 molecules | liquid phases only for molar-volume lookup; T interpolation within 20 K or nearest within 2 K |
| `outputs/design01/independent_mixture_testset.csv` (via `outputs/design04/common/test_mixture.csv`) | dielectric independent test | 2,788 points / 22 DOI / 83 pairs / 205 (DOI,pair,T) groups | frozen; not modified; used as the evaluation dielectric frame |
| `outputs/b750_completion/mixtures/mixture_cm_corrected.csv` | dielectric dev | 2,278 points / 13 DOI / 36 pairs | used only to select the ε rule (and not to fit viscosity models) |

**Kinematic exclusion.** Mixture kinematic viscosity (m²/s) was excluded from every tier and model. There are 3,095 kinematic rows across 85 pairs/22 DOI; 25 test pair–T combinations have only kinematic viscosity contact. Converting these requires a same-temperature **mixture** density at the measured composition, which is not available with provenance; ideal-mixture density conversion was deliberately not used. If kinematic rows were silently included, the cross-DOI Tier C system count would inflate. The 86 pure-component kinematic rows in `viscosity_v02.csv` are separately flagged as `value_origin=kinematic_converted` and carry same-temperature density provenance (`density_kg_m3_used`, `density_T_K_used`, `density_source_doi`); they are reported but not mixed into dynamic mixture endpoints.

**Pure viscosity audit.** Rows: 42941; molecules: 1228; union-360 coverage: 193/360 with any pure row, 193/360 with a liquid-phase row. Property names: {'Viscosity, Pa*s': 42855, 'Kinematic viscosity, m2/s': 86}. Value origins: {'pa_s_measured': 42855, 'kinematic_converted': 86}. Raw units: {'Pa*s': 42855, 'm2/s x kg/m3': 86}. Phase counts: {'Liquid': 38869, 'Gas': 2518, 'Fluid (supercritical or subcritical phases)': 1418, 'Metastable liquid': 131, 'Liquid crystal of unknown type': 5}. T range overall 218.09–973.00 K; liquid rows 39005; kinematic-converted rows with complete density provenance: 86/86. Union molecules' pure T range 243.15–693.20 K (median 313.15 K).

## 2. Matched tiers (strict)

Tier definitions: **A** same DOI/pair/T/x with measured dynamic viscosity (|Δx|≤1e-6); **B** same DOI/pair/T, viscosity at other x, PCHIP interpolation in ln η within the measured x range; **C** same pair/T but a different DOI supplies the viscosity curve (interpolated; cross-DOI); **D** pair-level match only (viscosity exists at another T). Same-DOI endpoints are the pure-component viscosity inputs for models; they are measured pure properties, not mixture target leakage.

| tier | systems (DOI,pair,T) | pairs | DOI | points | interior points | endpoints |
|---|---:|---:|---:|---:|---:|---:|
| A | 24 | 7 | 3 | 49 | 1 | 48 |
| B | 24 | 7 | 3 | 191 | 173 | 0 |
| C | 13 | 8 | 6 | 169 | 153 | 14 |
| D | 4 | 4 | 3 | 60 | 48 | 8 |
| A_or_B_union | 24 | 7 | 3 | 240 | 174 | 48 |
| A_B_C_D_union | 41 | 17 | 9 | 469 | 375 | 70 |

**Target of ≥30 matched systems.** The D4-G4 target is ≥30 distinct Tier A/B systems with the same DOI/pair/T. **Not reached:** the union of Tier A and B contains **24** distinct systems (7 pairs, 3 DOI). Tier A has 24 systems but only 49 points, of which 48 are pure endpoints and **only 1 is interior**; Tier B has the same 24 systems with 191 interpolated points. No tier reaches 30 (Tier C has 13 systems, Tier D 4). Relaxing x matching to |Δx|≤1e-3 would reclassify more points as measured-like but would not increase the 24 same-DOI/pair/T systems. We did not lower the DOI/T matching requirement.

## 3. Viscosity models

Training: all dynamic binary viscosity systems excluding all 22 dielectric test DOIs and all 83 test pairs; a system enters model fitting only when both pure endpoints x=0 and x=1 are measured at the same T (6373 systems, 72732 rows after descriptors/density availability). Pure η values are same-DOI, same-T measured endpoints (dynamic Pa·s); no pure-property imputation model was used. ML features: x, T, 1/T, pure log-viscosities and their contrast/baseline, HBD/HBA cross and both indicators, TPSA, molar volumes, molecular weight, rotatable bonds, rings and fraction sp³ (RDKit from canonical SMILES). Hyperparameters use 3-fold GroupKFold by pair on training only.

Physics/global fitted parameters (training only): GN G=0.5260; GN G(T) g0=0.4699, g1=0.4287 per 100 K; Eyring excess gE=0.8376; physics θ=[-0.4066, -0.3989, -0.1812, 0.6125, 0.46] for ['w', 'w*hbd_cross', 'w*hbd_both', 'w*log_eta_contrast', 'w*Tscaled'].

Per-pair GN G identifiability: 1307 training pairs with an estimate, 1307 with ≥5 points; median G=-0.024522008262054803, IQR=[-0.5732268905979463, 0.8479552795275245], fraction positive=0.4774292272379495. Per-pair G is not identifiable for held-out dielectric pairs (the pair is absent from training); held-out evaluation therefore uses global G or G(T), not per-pair G.

### Held-out matched systems (Tier A/B, DOI/pair-disjoint from training)

Primary model selected by training-CV interior log-MAE: **gradient_boosting**; best held-out model (diagnostic, not used for selection): **gradient_boosting**.

| model | Tier A+B interior log-MAE | 95% DOI CI | Tier A+B all log-MAE | training-CV interior log-MAE |
|---|---:|---|---:|---:|
| arrhenius | 0.1657 | [0.0578, 0.4107] | 0.1216 | 0.2422 |
| grunberg_nissan_G0 | 0.1657 | [0.0578, 0.4107] | 0.1216 | 0.2422 |
| grunberg_nissan_Gglobal | 0.2131 | [0.1477, 0.3206] | 0.1575 | 0.2659 |
| grunberg_nissan_GT | 0.2110 | [0.1417, 0.3302] | 0.1558 | 0.2651 |
| eyring_ideal | 0.1895 | [0.0579, 0.5044] | 0.1387 | 0.2864 |
| eyring_excess_global | 0.2487 | [0.1655, 0.3609] | 0.1836 | 0.3204 |
| physics_hbd_contrast | 0.1824 | [0.0353, 0.3800] | 0.1335 | 0.2079 |
| ridge | 0.1351 | [0.0752, 0.2745] | 0.1203 | 0.1815 |
| random_forest | 0.0739 | [0.0405, 0.1098] | 0.0619 | 0.1202 |
| gradient_boosting | 0.0684 | [0.0364, 0.1330] | 0.0564 | 0.1170 |

Tier A is dominated by endpoints (48/49), where endpoint-based models are exact; the interior Tier A estimate (n=1) is not informative. Tier B interior is the meaningful held-out viscosity test. Tier A+B all-point MAE is reported for completeness but is optimistic for the endpoint-based models. Stratum- and tier-specific results (protic/aprotic, Tier A/B/C, broad training CV) are in `viscosity_model_benchmark.csv`; brief: see the table above and the CV column. The primary model's Tier A+B interior log-MAE is 0.0684 (95% DOI-cluster CI [0.0364, 0.1330]), all-point log-MAE 0.0564. Best held-out Tier A+B interior log-MAE is 0.0684 (95% CI [0.0364, 0.1330]) for gradient_boosting.

Caveat: with only 3 DOI clusters the DOI-cluster bootstrap CI is wide; Tier A/B results are retrospective and are not independent prospective validation.

## 4. H403 — dielectric vs viscosity non-ideality

Declared references: dielectric excess = ε_meas − Lichtenecker(φ_meas; ε_a, ε_b); viscosity excess = ln η_meas − [x ln η_a + (1−x) ln η_b] with same-DOI/source pure endpoints. Primary analysis uses interior matched points (endpoints have viscosity excess identically zero by construction) and controls for stratum by residualising both excesses on stratum dummies; uncertainty is DOI-cluster bootstrap (2,000 resamples).

| subset | n points | n systems | n DOI | Pearson partial (95% CI) | Spearman partial (95% CI) |
|---|---:|---:|---:|---|---|
| tier_B_interior | 173 | 24 | 3 | -0.366 [-0.366, 0.637] | -0.443 [-0.443, 0.520] |
| tier_AB_interior | 174 | 24 | 3 | -0.368 [-0.368, 0.637] | -0.443 [-0.443, 0.520] |
| tier_AB_all | 240 | 24 | 3 | -0.140 [-0.446, 0.757] | -0.234 [-0.490, 0.669] |

Tier A interior has n=1; Tier A all is 48/49 pure endpoints with zero viscosity excess and its apparent correlation is not interpretable. The primary Tier A+B interior partial Pearson estimate is -0.368 with DOI-cluster 95% CI [-0.368, 0.637], which includes 0, while only 3 DOI clusters are available; the within-stratum association is negative in the protic subset and essentially absent in the aprotic subset, and the supplementary Tier C (cross-DOI) analysis has the opposite sign and a CI including 0. **H403 verdict: NOT_SUPPORTED** (not supported; the pre-registered criterion of a stratum-controlled, cluster-robust significant shared-mechanism correlation is not met).

Supplementary Tier C (cross-DOI, n=78, systems=7, DOI=5): Pearson=0.542, DOI-cluster 95% CI [-0.564, 0.916]. This is exploratory and does not enter the primary H403 verdict.

## 5. Joint design test (retrospective)

Tasks follow DESIGN-01 rules on matched Tier A/B systems: target x* in {0.3,0.5,0.7} nearest measured interior dielectric point (deduplicated), ε target=measured ε at x*, half-width max(tier,5%) with tiers {0.5,1.0,2.0}, allowed x∈[0.10,0.90], viscosity constraint η(x*)×1.25 (must be ≤; declared rule), budget 0. ε rule selected on dev interior RMSE only: **jouyban** (dev RMSE table in summary; test not used for selection). Viscosity model is the training-CV-selected primary model (gradient_boosting), but all 10 models' joint results are in `joint_design_results.csv`.

| target tier | n_tasks | n_systems | n_DOI | hit ε | hit η | hit both | feasible width x (both) |
|---|---:|---:|---:|---:|---:|---:|---:|
| B | 207 | 24 | 3 | 0.643 [0.198, 1.000] | 1.000 [1.000, 1.000] | 0.643 [0.198, 1.000] | 0.246 |
| A+B | 207 | 24 | 3 | 0.643 [0.198, 1.000] | 1.000 [1.000, 1.000] | 0.643 [0.198, 1.000] | 0.246 |

n_tasks=207, n_systems=24, n_DOI=3; target-tier task counts: {'B': 207}.

**Tier A joint tasks = 0**: targets are interior dielectric points and the only interior exact-x Tier A point (x=0.9005) is not the nearest target for x* in {0.3,0.5,0.7}; all 207 tasks target Tier B. The declared viscosity cap η(x*)×1.25 was non-binding at every recommended composition and for every model (hit_eta = 1.000), so hit_both equals hit_eps and the viscosity model did not change the recommendation; the feasible η-region widths do differ by model. The primary-model joint hit rate on all A+B tasks is 0.643 (95% CI [0.198, 1.000]). Budget 1 midpoint calibration was not run (optional in the WP); all reported design results are budget 0. These are retrospective, held-out-by-DOI/pair results, not prospective experiments.

## 6. Verdicts

- **D4-G4: PARTIAL**. Criteria: ≥30 Tier A/B systems → False (n=24); held-out log-MAE ≤0.20 → True (primary interior=0.0684, all=0.0564); joint hit ≥0.60 → True (primary A+B=0.643).
- **H404: FAIL**. The pre-registered hypothesis requires ≥30 systems plus the MAE and joint-hit thresholds; the system-count condition fails, so H404 is not supported even if the numerical MAE/joint criteria are met.
- **H403: NOT_SUPPORTED**. The criterion of a stratum-controlled, DOI-cluster-robust significant shared-mechanism correlation is not met; with only 3 DOI clusters the result is low-information/NOT_IDENTIFIABLE rather than evidence for a common mechanism.
- Gate rule applied: PASS only if ≥30 systems AND MAE≤0.20 AND joint hit≥0.60; PARTIAL if ≥10 systems and one criterion; else FAIL. No post-hoc relaxation was applied.

## 7. Honest limitations

- Only 24 distinct same-DOI/pair/T systems (7 pairs, 3 DOIs) match; the 30-system target is not reached.
- Tier A contains only 1 interior (non-endpoint) measured-viscosity point; nearly all Tier A points are pure endpoints where endpoint models are exact.
- Kinematic mixture viscosity rows were excluded; cross-DOI Tier C counts would be inflated if kinematic rows were silently treated as dynamic.
- Only 3 DOI clusters for the primary A/B analysis; DOI-cluster bootstrap CIs are wide and stratum-specific aprotic CI is degenerate (one DOI).
- Dielectric mixture test DOIs have no same-DOI viscosity except 3; joint design is retrospective, not prospective validation.
- Pure-component molar volumes for training come from data/density_v01.csv (liquid phases, T interpolation within 20 K or nearest within 2 K); no new experiments.
- Joint-design Tier A target tasks = 0 and the declared viscosity cap was non-binding at all recommended points (hit_eta=1.000); the joint hit rate is therefore driven by the epsilon rule and does not discriminate viscosity models in this dataset.

## 8. Files written

- `outputs/design04/viscosity/matched_systems.csv`
- `outputs/design04/viscosity/joint_property_dataset.csv`
- `outputs/design04/viscosity/viscosity_model_benchmark.csv`
- `outputs/design04/viscosity/viscosity_test_predictions.csv`
- `outputs/design04/viscosity/joint_design_results.csv`
- `outputs/design04/viscosity/h403_correlation.csv`
- `outputs/design04/viscosity/viscosity_summary.json`
- `docs/design04/VISCOSITY_DATA_AND_MODEL_REPORT.md`
- `scripts/design04/viscosity_data.py`, `scripts/design04/viscosity_models.py`

No files in `outputs/design01-03`, `docs/design01-03`, or `outputs/design04/common` were modified. No git commit/push was performed. No fabricated data or new experiments.