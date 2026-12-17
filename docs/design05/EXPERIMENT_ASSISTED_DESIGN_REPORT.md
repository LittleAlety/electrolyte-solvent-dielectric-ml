# EXPERIMENT-ASSISTED DESIGN REPORT (WP0520/WP0522/WP0523)

- Date 2026-12-17; scripts `scripts/design05/design05_design.py`, `wp0522_freeze_validate.py`; outputs `wp0520/`, `wp0522/`, `wp0523/`, `FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`.

## 1. Extended design program (WP0520)

`design05_design.py` wraps DESIGN-04 `multiproperty_design.design_candidate` and adds:
- measurement budget (0..3) and per-property costs (`cost_eps`, `cost_eta`);
- expected value of information (EVSI) for epsilon or viscosity measurements across x grid (0.15..0.85), using Gaussian linearized amplitude-shape priors (dev A1 variance; viscosity excess variance; 5% epsilon / 0.05 log-viscosity assumed measurement noise); ranking by expected joint-hit-probability gain, and per-unit-cost gain when costs differ;
- **probability calibration flag**: `probability_calibration = "NOT_CALIBRATED"` (explicit; no calibrated probability claimed, consistent with D4-G3/D5-G6);
- explicit states: `INFORMATION_SUFFICIENT`, `ADDITIONAL_MEASUREMENT_REQUIRED`, `MODEL_OUT_OF_DOMAIN`, `TARGET_UNREACHABLE`, `INSUFFICIENT_INFORMATION`;
- outputs: recommended formulation (x, eps/eta predictions, 80/95% intervals), feasible x intervals, joint hit probability (raw only), next measurement (property, x, cost, EIV), applicability domain, missing information, rejection reason, stability proxy.
- Demo (`wp0520/demo_assisted.json`): aprotic matched pair `HDGQICNBXPAKLR...|LPSXSORODABQKT...`, T=303.15, eps target 2.06±0.5, eta cap 0.002, budget 1 -> raw joint hit prob 1.0, Gaussian current 1.0, state INFORMATION_SUFFICIENT, best next measurement epsilon at x=0.15 with ΔEIV 2.3e-6 (tiny because already in tolerance), probability still NOT_CALIBRATED. CLI `--pair/--T/--eps-target/...` works; deterministic across processes (test).

## 2. New frozen candidate pool (WP0522)

DESIGN-04's frozen C01-C05 file is untouched (hash verified in test). New pool in `docs/design05/FROZEN_PREDICTIONS.csv` (10 candidates; 4 classes):
- **External new-DOI protic (4)**: methanol/toluene 303 K & 313 K, ethanol/toluene 303 K, propan-1-ol/toluene 303 K, DOI `10.1016/j.tca.2013.05.022`, target eps = endpoint midpoint, tol max(1.0, 5%); model design05g vol_linear with ideal pure-density phi; 0-point x_rec frozen before validation.
- **Internal aprotic low-risk (3)**: LAIUFBH.../LPSX... at 303.15 & 313.15 K; HDGQ.../LPSX... at 293.15 K (new T vs C03 at 303.15).
- **Internal protic experiment-assisted (2)**: nitromethane/2-methoxyethanol? (designated protic_exp_assisted pair LYGJENNIWJXYER|XNWFRZJHXBZDAG) at 303.15 & 313.15 K.
- **Strong nonideal challenge (1)**: nitromethane/2-butoxyethanol at 313.15 K.
Freeze fields: identity, T, endpoints, eps target/tol, eta cap (internal), x_rec, pred eps/eta, 80% intervals, raw joint hit prob, `probability_calibration=NOT_CALIBRATED`, model version, measurement plan (1-point at x nearest 0.5, fit RK1 residual, recompute x_rec), decision threshold, evidence grade, x interval, timestamp, git commit, novelty class. `D5-G8 = PASS` (>=3 candidates, >=2 classes, fields complete).

## 3. Independent validation (WP0523): 0-point vs 1-point design

`docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv` (scored after freeze):
- **External new DOI (n=4)**: 0-point hit 0/4 (0.00); 1-point hit 2/4 (0.50); mean |eps error| 2.44 -> 0.80. The 0-point model fails on the new DOI; one midpoint measurement plus RK1 correction halves errors but still hits only half. External candidate curves are new-DOI (never used in design01-04) but endpoints have mixed provenance (toluene pure nearest-T from other DOI) and validation is not prospective.
- **Internal matched (n=6)**: eps hit 0.50 (0pt) -> 0.667 (1pt); eta hit 1.00 both; joint hit_both 0.50 -> 0.667. These are retrospective matched systems (`evidence_grade 5`), not new experiments.
- **D5-G9 = PARTIAL_EXTERNAL_NEW_DOI** (new external evidence on >=3 systems; not grade 1-2 prospective). **H513 = PARTIAL**. This tests the real benefit of 1-point experiment-assisted design vs 0-point: a consistent positive but modest gain; 0-point protic design is not reliable.

## 4. DESIGN-04 C01/C02 failure investigation

DESIGN-04 C01 (nitromethane/2-butoxyethanol 303.15) and C02 (nitromethane/2-methoxyethanol 298.15) failed under zero-point classical prediction (protic strong nonideal systems). Analysis: both are protic with strong negative excess amplitude; a zero-point rules model (vol_linear/Looyenga) cannot capture the excess shape/amplitude; a 1-point measurement substantially reduces errors (as seen externally and internally), but does not guarantee hit at the same tolerance. New internal protic candidates retain this risk and are flagged experiment-assisted, not low-risk. The historical C01/C02 frozen records are preserved and are not retroactively changed.

## 5. Limits

- No prospective experiment was performed; external validation is new-external retrospective (grade 3) and internal is retrospective (grade 5).
- External systems lack viscosity constraints; internal targets are extracted from measured curves (not independent new measurements); tolerance/target choices affect hit rates.
- Probability is NOT_CALIBRATED; states/EVSI are model-based and should not be presented as calibrated risk. 1-point validation uses a measured midpoint value and is an experiment-assisted forecast, not a zero-measurement result.
