# DESIGN-05 COMPLETION REPORT — Intermolecular Correlations, Physical Information Identifiability and Experiment-Assisted Materials Design

- Date: 2026-12-17; branch `design05` created from `design04` `f0fde1d`; `main` `3f45f34` untouched; `design03` `0e048bc`; `design02` `617be6c`; Repo A read-only (local HEAD observed `7ec6a02`; historical handoff 2.1 `0fcac62`).
- Status of this batch: deterministic computation complete; xTB pilot executed on HPC; no prospective experiment; no polarizable MD; DFT/trimers not run. All claims below are backed by files named in the sections. No fabricated data/jobs.

## 1. Work package completion

| WP | Status | Key output |
|---|---|---|
| 0501 | completed | impact map 19 rows (8 critical); corrected 8,685 precision/5,211 design rows; 0 status changes |
| 0502 | completed | `mix_reference.py`; independent derivative/limit/symmetry/root tests |
| 0503 | completed | 40,289 parsed rows; unified catalog/manifests; excess thermo extracted |
| 0504 | completed | 13 external systems/5 pairs/2 DOI; overlap audit |
| 0505 | completed (negative) | amplitude-shape vs same-budget RK; D5-G1 PARTIAL |
| 0506 | completed | dev K1 97.7%; test K3 R2 0.9985; external 0.844 |
| 0507 | completed (negative-equivalent) | midpoint sufficient; D5-G2 PASS_NEGATIVE_EQUIVALENT |
| 0508 | completed | classification of 366 curves |
| 0509 | completed (negative) | pair descriptors no gain; D5-G3 FAIL |
| 0510 | pilot only | 6 systems/60 xTB SP on HPC; geometry artifacts; not interpretable |
| 0511 | not run | DFT planned; ORCA7/HPC available; blocked after pilot |
| 0512 | not run | trimers NOT_IDENTIFIABLE without reliable dimers |
| 0513 | completed | H^E 412, V^E 130, activity 234, RI 2,219 neutral; 0 exact excess matches |
| 0514 | completed | B0-B7 comparison; B4/B6 NOT_IDENTIFIABLE; D5-G4 NOT_IDENTIFIABLE |
| 0515 | completed | 24 matched systems; GBM logMAE 0.068; H506 NOT_SUPPORTED |
| 0516 | completed | same-system T interpolation MAE 0.262 vs new-system 7.43 (181 cases) |
| 0517 | completed | L0-L4 zero-shot R2 negative; L5/L7 blocked; D5-G3 FAIL |
| 0518 | completed (calibration failure) | raw Brier 0.205; best ECE 0.153; weighted conformal under-covers |
| 0519 | completed (partial) | budget>=1 coverage 74.6%/hit 93.4%; budget0 43.3%/64.5%; D5-G6 PARTIAL |
| 0520 | completed | design program with EVSI/states/costs/calibration flag; demo |
| 0521 | audit blocked | no polarizable FF/AM1-BCC; no MD results |
| 0522 | completed | 10 new frozen candidates; DESIGN-04 C01-C05 preserved |
| 0523 | completed | external 0pt 0/4 vs 1pt 2/4; internal 0.50 vs 0.667; D5-G9 PARTIAL |
| 0524 | completed | docs, theory integration, novelty, negative results, reproducibility |

## 2. Gate results (`DESIGN05_GATE_STATUS.csv`)

- **D5-G0 PASS**; **D5-G1 PARTIAL**; **D5-G2 PASS_NEGATIVE_EQUIVALENT**; **D5-G3 FAIL**; **D5-G4 NOT_IDENTIFIABLE**; **D5-G5 PARTIAL**; **D5-G6 PARTIAL**; **D5-G7 PASS**; **D5-G8 PASS**; **D5-G9 PARTIAL**; **D5-G10 PASS**; **D5-G11 PASS**.
- No PASS is granted for a failed core quantitative gate; historical negatives D4-G0/G2/G3/G5/G8, D3-G3/G5 remain preserved.

## 3. Answers to the three theories

- **T1**: Non-ideal excess curves are strongly low-dimensional (dev K1 97.7%; test K3 reconstruction R2 0.9985; external 0.844). But amplitude-shape is NOT better than same-budget Redlich-Kister: test 1pt RMSE 0.7525 vs 0.3371 (+123%), 3pt 0.1239 vs 0.1151 (+7.7%), CIs exclude 0. Single-point identifiability: Fisher variance says opt x=0.35, but empirically fixed midpoint 0.5 is equivalent/slightly better (delta +0.024 CI [0.001,0.054]). **T1 PARTIAL: low-dimensional structure confirmed; no predictive/design advantage over standard same-budget tools.**
- **T2**: Pair descriptors (RDKit/Gasteiger/Repo-A) do not predict amplitude (R2 negative; L4 worse than L0). The xTB pilot is not usable for mechanism (rigid-geometry artifacts). DFT/trimers are not run. Excess thermodynamics has zero same DOI/pair/T matches, so thermodynamics-assisted modeling is NOT_IDENTIFIABLE. Polarizable MD is BLOCKED (no FF/AM1-BCC; fixed-charge failure). **T2 NOT ESTABLISHED/FAIL for pair descriptors, NOT_IDENTIFIABLE for thermo, BLOCKED for MD.**
- **T3**: One measured midpoint is adequate (D5-G2); midpoint 1-point calibration improves external 0-point hit 0/4 to 2/4 and internal 0.50 to 0.667. Risk probability calibration fails (Brier 0.205, ECE 0.199; no method meets thresholds); weighted conformal under-covers (0.50 at nominal 0.90); abstention achieves 74.6% coverage/93.4% hit only at budget>=1, budget0 43.3%/64.5%. **T3 PARTIAL: measurement budget matters; calibrated reliability and budget-0 sufficiency are not achieved.**

## 4. Key scientific conclusions

1. Low-dimensional amplitude-shape descriptions are descriptive, not a predictive improvement; same-budget RK remains the baseline to beat and was not beaten.
2. Fixed midpoint single-point measurement is sufficient; complex target-anchored/shape-optimal acquisition is not justified (H503 negative-equivalent).
3. Physical descriptors, xTB, thermodynamics (as available) and MD do not currently provide a validated intermolecular bridge; honest NOT_IDENTIFIABLE/BLOCKED statuses replace forced positives.
4. Under strong prior/covariate shift, probability calibration and weighted conformal fail pre-registered criteria; abstention/reliability works only with a measurement budget>=1 and remains model-based/uncalibrated.
5. Experiment-assisted design has a real but modest benefit on new external DOI systems (0/4 -> 2/4); zero-point prediction fails for protic alcohol+toluene external systems. No prospective validation was done (D5-G9 PARTIAL).
6. Historical formula corrections materially change numeric sensitivities (17.7% |dF_x|>20%; sufficient fraction 0.490->0.459), but no historical gate status changes; historical negatives stand.

## 5. Deliverables (all under `docs/design05/` unless noted)

`DESIGN05_MASTER_PLAN.md`, `DESIGN05_HYPOTHESIS_REGISTER.md`, `FORMULA_CORRECTION_REPORT.md`, `AMPLITUDE_SHAPE_THEORY.md`, `INFORMATION_IDENTIFIABILITY_REPORT.md`, `INTERMOLECULAR_CORRELATION_REPORT.md`, `EXCESS_THERMODYNAMICS_REPORT.md`, `VISCOSITY_AND_TRANSPORT_REPORT.md`, `CROSS_SCALE_ABLATION_REPORT.md`, `DISTRIBUTION_SHIFT_REPORT.md`, `RISK_AND_ABSTENTION_REPORT.md`, `POLARIZABLE_MD_FEASIBILITY.md`, `EXPERIMENT_ASSISTED_DESIGN_REPORT.md`, `PROSPECTIVE_EXPERIMENT_PROTOCOL.md`, `NOVELTY_AND_COMPETING_THEORIES.md`, `DESIGN05_NEGATIVE_RESULTS.md`, `DESIGN05_THEORY_LIMITATIONS.md`, `DESIGN05_DATA_PROVENANCE.md`, `DESIGN05_REPRODUCIBILITY.md`, `DESIGN05_COMPLETION_REPORT.md`, `DESIGN05_GATE_STATUS.csv`, `FROZEN_PREDICTIONS.csv`, `INDEPENDENT_VALIDATION_RESULTS.csv`, `SHA256SUMS.txt`, `REPRODUCIBILITY_MANIFEST.json`.
Per-WP artifacts: `outputs/design05/wp0501..wp0524/{README.md,result_summary.json,evidence.csv,limitations.md}`; scripts `scripts/design05/`; tests `tests/design05/`; state files at repo root (`RESEARCH_STATE.json`, `ACTIVE_TASKS.csv`, `BLOCKED_TASKS.csv`, `DECISION_LOG.md`, `HYPOTHESIS_REGISTER.csv`, `PREDICTION_REGISTER.csv`, `MODEL_CALL_LEDGER.csv`, `HPC_RESOURCE_LEDGER.csv`).

## 6. Engineering vs scientific acceptance and next steps

- **Engineering**: pipeline, database, reference tests, design program, frozen candidates, docs and hashes are complete; tests pass. **Scientific**: D5-G0/G2/G7/G8/G10/G11 PASS; G1/G5/G6/G9 PARTIAL; G3 FAIL; G4 NOT_IDENTIFIABLE. Not a scientific success claim for T1/T2/T3 unification.
- Next steps: (i) acquire >=10 same DOI/pair/T H^E/V^E/activity + static permittivity systems and >=30 strict matched viscosity/dielectric systems; (ii) run optimized conformer-averaged xTB/DFT dimers/trimers with BSSE/counterpoise before any T2 claim; (iii) make AM1-BCC + polarizable FF available and pass pure-liquid WP0521 criteria before binary MD; (iv) execute the prospective protocol (grade1-2) with pre-registered thresholds; (v) treat midpoint 1-point design as the default for protic candidates and retain probability NOT_CALIBRATED until a calibration method passes under shift; (vi) never merge `main` or overwrite historical results.
