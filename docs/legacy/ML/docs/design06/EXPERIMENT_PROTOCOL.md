# DESIGN-06 EXPERIMENT PROTOCOL (frozen plan; NOT executed prospectively)

## 0. Status

No prospective experiment was done. D6-G8/G9 are NOT_TESTED; all D01-D05 labels and the D05 external DOI pool are retrospective/already viewed. This protocol is for future execution after a new untouched DOI/data source is frozen.

## 1. Pre-registration

- Freeze candidate table `docs/design06/FROZEN_PREDICTIONS.csv` (39 tasks: 13 external systems x 3 target fractions; all grade 5 already-viewed) and add >=10 untouched DOI systems (2+ pairs x 3 temperatures) before measurement.
- Frozen fields: identities (InChIKey/pair), T, pure endpoint source and uncertainty, target definition `eps_b+frac*(eps_a-eps_b)` (frac 0.25/0.50/0.75), primary tolerance |eps-target|<=1.0 (secondary 0.5), feasible x [0.05,0.95], b=1 midpoint protocol, optional second-point rule, eta cap `1.25*sqrt(eta_a*eta_b)` when viscosity applies, model version (M09/M13/M47), decision threshold, timestamp, git SHA and file hash.
- Do not change thresholds, targets or candidate set after measurement; no best-of-50 selection on test.

## 2. Measurement design (minimum-cost default)

1. b=0 for any unknown system: **abstain** (do not claim zero-measurement reliability; zero-point models did not predict non-ideal response reliably in D06).
2. b=1: measure static dielectric permittivity at the composition nearest x=0.5 (midpoint) in mole fraction; compute x using pure molar volumes phi=x Va/(x Va+(1-x)Vb); fit midpoint RK1 (or log-space RK1 M13) and recommend composition for the target; if predicted target unreachable in [0.05,0.95], abstain TARGET_UNREACHABLE.
3. A second asymmetric point (x=0.25 or 0.75) is optional and must be pre-registered: add only when the uncalibrated success score is low, or when |x_rec-0.5| is large / strongly non-ideal protic system; D06 found no cost/hit gain from sequential second measurement (M13 1.98 vs fixed b1 1.52 cost/hit), so do not buy it by default.
4. Viscosity: measure dynamic viscosity at the same composition/T when an eta cap applies; joint hit requires same-condition measured epsilon and viscosity; use Pa.s and natural log; report 24 strict Tier A/B vs all matched systems, pairs and DOIs separately (old 30-system target not reproduced; do not silently change denominator).

## 3. Materials/instruments

- Neutral binary solvents only; purity >=99% (GC) or documented; water by Karl Fischer (<100 ppm aprotic; record protic); degas; gravimetric preparation (5-8 compositions including endpoints and target/measurement x); actual mole and volume fractions with density conversion recorded.
- Static permittivity: low-frequency scan / fixed validated frequency, T +/-0.05 K, certified reference liquids at each T, replicate >=3, report cell/frequency/T/DC conductivity correction; do not confuse with refractive index/high-frequency limit.
- Viscosity: certified standards, T +/-0.05 K, Newtonian/shear check, replicate >=3.
- Calibration: reference liquids within 1%; replicate SD <=1% or documented; raw files hashed outside repo; small processed tables in repo.

## 4. Decision rules and reporting

- Hit: |eps_measured(x)-target|<=tol and (if cap) eta_measured(x)<=eta_cap; report 0-point and 1-point separately; eta missing = NA, never False.
- Report acceptance rate, accepted hit rate, all-task success (abstentions count failure), wrong abstention, cost per hit, reliability/Brier/ECE/calibration slope by budget, interval coverage/width; separate grid replay (measured composition grid locked) and continuous replay (independent held-out PCHIP, no extrapolation).
- Probability is NOT_CALIBRATED unless a method meets Brier<=0.20, ECE<=0.10, slope 0.7-1.3 on independent new data; until then the program must not display a calibrated hit probability.
- Stop rules: abort/record NOT_TESTED if purity/water/calibration fail; do not replace failed measurements; no extrapolation beyond measured x range; no salt/ternary/battery claims from neutral binary data.
- Evidence grading: grade 1-2 prospective with timestamped predictions; grade 3 new untouched external retrospective; grade 5 already-viewed systems. D6-G8/G9 PASS only grade 1-2.

## 5. Electrolyte aprotic gap filling

Nitrile: 0 curves in current data; carbonate: 10 curves/2 pairs/1 DOI; sulfone: 17/10/4; ether: 142/37/16 (mostly non-electrolyte grade). Prioritize commercial carbonate/ether/nitrile/sulfone pairs at 298-323 K with static permittivity and viscosity; no salt extrapolation until binary neutral coverage is adequate and salt-specific validation is run.
