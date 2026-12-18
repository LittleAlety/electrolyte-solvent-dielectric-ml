# PROSPECTIVE EXPERIMENT PROTOCOL (for future work; NOT executed in DESIGN-05)

## 0. Status

No prospective experiment was performed in DESIGN-05. This protocol is frozen for future execution; results here are retrospective/new-external only (D5-G9 PARTIAL). It must be executed without changing thresholds after seeing data.

## 1. Candidate set and pre-registration

Use the 10 candidates in `docs/design05/FROZEN_PREDICTIONS.csv` (or a pre-registered subset):
- 4 external new-DOI protic candidates (alcohol+toluene, 303-313 K) for 0-point vs 1-point comparison;
- 3 internal aprotic low-risk candidates (hydrocarbon pairs, 293-313 K);
- 2 internal protic experiment-assisted candidates;
- 1 strong nonideal protic challenge.
Before any measurement, record: candidate ID, pair/InChIKey, batch/purity, T, target eps and tolerance, eta cap, x_rec (0-point), planned measurement composition(s) (1-point midpoint x=0.5; optionally 3-point grid or D-optimal {0.15,0.5,0.85}), decision rule, timestamp, git commit, and SHA256 of frozen files. Do not alter targets/tolerances after measurement.

## 2. Materials and sample preparation

- Neutral binary solvent mixtures only (no salt/ternary extrapolation); purity >=99% (GC) or documented; water content controlled (Karl Fischer; aim <100 ppm for aprotic, record for protic); degas; prepare at least 5 compositions including endpoints and the pre-registered x_rec/measurement x; use gravimetric preparation (mass fraction) with density conversion recorded; report actual mole and volume fractions with uncertainty.
- For external alcohol+toluene candidates, measure the missing x=0 pure toluene endpoint at the same T in the same laboratory run if possible (protocol targets mixed endpoint provenance).

## 3. Dielectric measurement

- Static permittivity: frequency scan (e.g., 1 kHz-1 MHz; extrapolate to zero frequency or use fixed low frequency validated against reference liquids); temperature control +/-0.05 K; calibration with certified reference liquids (e.g., cyclohexane, 1,4-dioxane, water or alcohol standards at each T); report cell constant, frequency, temperature, replicate count (>=3), and any DC conductivity correction. Do not confuse static permittivity with refractive index or high-frequency limit.
- Measure all planned compositions at each T; for the 0-point vs 1-point test, the midpoint point is used to fit the RK1 residual; the remaining points (including x_rec) are held out for validation.
- Acceptance: calibration standards within 1% of reference; replicate SD <=1% (or documented); no bubbles/drift.

## 4. Viscosity (internal candidates)

- Capillary or cone-plate rheometer with certified viscosity standards; temperature +/-0.05 K; shear-rate/Newtonian check; replicate >=3; report dynamic viscosity and density at each composition/T. Use pure endpoints and mixture measurements at the same T; fit Arrhenius/Arrhenius-excess as pre-registered. For external candidates without eta cap, viscosity is optional/secondary and reported separately.

## 5. Decision rules (pre-registered, unchanged from DESIGN-05)

- Hit: |eps_measured(x_rec)-eps_target| <= eps_tol; and, where an eta cap exists, eta_measured(x_rec) <= eta_max.
- 0-point prediction uses the frozen x_rec from the pre-registered model; 1-point prediction uses the measured midpoint value and the pre-registered RK1 residual correction, then recomputes x_rec; report both hits and errors.
- Also report calibration of hit probability (Brier, ECE, slope) on the newly measured set, using no labels from the new set for fitting; if calibration fails, report it as failed rather than re-labelling.
- Evidence grading: grade 1-2 prospective experiment with pre-registered frozen predictions; grade 3 new-external retrospective; grade 5 internal retrospective. D5-G9 PASS requires grade 1-2.

## 6. Required reporting and failure handling

- Report all measurements (including failures/missing), exact conditions, instrument calibration, uncertainty, deviations from protocol, and raw file hashes; store raw data outside the repo and small processed tables inside.
- If a candidate cannot be prepared/purified or measurement fails, record NOT_MEASURED and do not silently drop it; report both 0-point and 1-point metrics on the same set.
- Do not change thresholds, targets, model version or candidate set after unblinding. If protocol deviation is unavoidable, mark it and downgrade evidence grade.
- Reanalyze the combined external+routine data only after freezing a new plan; historical negative results (D3-G3/G5, D4-G0/G2/G3/G5/G8) remain unchanged.

## 7. Sample size and power (targeted)

- At least 10-12 new external systems (2+ pairs x 3+ temperatures) to test 0 vs 1 point with DOI/pair cluster bootstrap; >=30 strict matched systems for D5-G5; >=10 same-DOI/pair/T thermo+dielectric systems for D5-G4.
- Until then, the current PARTIAL/NOT_IDENTIFIABLE statuses stand.
