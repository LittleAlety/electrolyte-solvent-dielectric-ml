# VISCOSITY AND TRANSPORT REPORT (WP0515/WP0516)

- Date 2026-12-17; script `scripts/design05/wp0513_0516_thermo_transport.py`.

## 1. Viscosity models and independent matched evidence (WP0515)

Matched Tier A/B joint dataset: 24 (DOI,pair,T) systems, 240 point rows; held-out interior viscosity benchmark (`outputs/design05/wp0515/viscosity_model_benchmark.csv`, n=174 points / 24 systems):

| model | log MAE | relative MAE | CI95 |
|---|---:|---:|---|
| gradient_boosting | 0.068 | 0.066 | [0.036, 0.133] |
| random_forest | 0.074 | 0.074 | [0.041, 0.110] |
| ridge | 0.135 | 0.128 | [0.075, 0.275] |
| arrhenius | 0.166 | 0.147 | [0.058, 0.411] |
| Grunberg-Nissan G0 | 0.166 | 0.147 | [0.058, 0.411] |
| eyring_ideal | 0.190 | 0.160 | [0.058, 0.504] |
| physics_hbd_contrast | 0.182 | 0.173 | [0.035, 0.380] |

No new independent matched systems were recovered beyond design04's 24; the strict D5-G5 threshold of >=30 systems is not met. Design04 D4-G4 remains PARTIAL; **D5-G5 = PARTIAL** on the existing 24-system evidence plus the new transport analyses, not PASS.

## 2. Excess activation free energy link

Define viscosity excess relative to log-linear (Arrhenius-type) ideal mixing, and excess activation Gibbs energy `dG_excess = R T ln(eta_mix/eta_ideal) = R T * viscosity_excess` using ideal V_m (no matched H^E/V^E available; pure molar volumes cancel in the ideal reference). Correlations with dielectric excess (n=240, 3 DOI clusters; DOI-cluster bootstrap 500):
- overall Pearson 0.108, 95% CI [-0.172, 0.891];
- stratum-centered Pearson -0.142, 95% CI [-0.297, 0.756].
**H506 = NOT_SUPPORTED** (positive shared-mechanism claim not supported; CI covers zero/negative; only 3 DOI clusters). This reproduces DESIGN-04 H403 NOT_SUPPORTED.

## 3. Temperature transfer (WP0516)

- Epsilon amplitude A1 vs T: 181 held-out leave-one-T-out cases for pairs with >=3 T (test+external); same-system linear T interpolation mean |error| 0.262 vs new-system global T model (fit on dev) 7.434 (28x worse). The temperature dependence is learnable within a system but does not transfer as a new-system temperature extrapolation with the current global model.
- Viscosity Arrhenius Ea/R for 7 multi-T pairs (`viscosity_activation_T.csv`); dielectric amplitude T slopes (`epsilon_amplitude_T_slopes.csv`).
- Shape vs amplitude: temperature mostly changes amplitude; shape modes are nearly invariant within a system (K1 ~97.7% dev variance).
- **D5-G5/WP0516 conclusion**: separate same-system interpolation (good) from new-system extrapolation (poor); do not pool them.

## 4. Limits

- 3 DOI clusters and 24 matched systems; no new independent data beyond design04; ideal V_m in Eyring excess; viscosity data do not cover external alcohol+toluene systems; T sampling biased; 2-T pairs cannot support per-system slopes.
