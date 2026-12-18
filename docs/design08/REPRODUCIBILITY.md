# DESIGN-08 REPRODUCIBILITY

- Branch design08 from B f1fe696; A v1.0 23149a3/manifest 6fde87c3; A 2.4 8346572 separate; D06 2521272/D06.1 be8bee9/D07 6b13726.
- Env: main venv Python 3.12.14 (numpy/pandas/scipy/sklearn/RDKit); CPU only; no new DFT/MD/wet-lab/paid services.
- Commands: `python scripts/design08/run.py smoke`; `run.py audit`; `run.py theory`; `run.py replay` (H801); `run.py report`; `run.py all --resume`; `run.py blind` (verifies NOT_TESTED; all never unblinds).
- Configs: configs/design08/{protocol,information_sets,assumptions,splits,gates,costs}.yaml.
- Outputs: audit/D07_AUDIT.json, D07_COUNTS.csv; metrics/THEORY_CHECKS.csv, ENVELOPE_SHRINK.csv, SAME_OBS_DIFFERENT_DECISIONS.csv, H801_results.json, ACCEPTANCE_SWEEP.csv, H801_family_transfer.csv, MODEL_SENSITIVITY? (1.1); witnesses/WITNESSES.json; ranking/RANKING_DEMO.json; acquisition/ACQUISITION_DEMO.json, CLI_DEMOS.json; predictions/H801_predictions.csv; BOUNDARY_ATLAS.csv; figures/fig1..6; state.csv; manifest.json.
- H801: D06 inverse_grid_replay M09 b=1 tol=1; 1104 tasks, 36 components; inner component 3-fold; finite-sample order statistic ceil((K+1)*0.9); baseline raw cluster-max q90; tolerance 1/0.5; zero-failure CP upper. No threshold tuned.
- Tests: `tests/design08` (independent validation; counts in delivery); D6.1/D7 regression run and full historical suite unrun items listed in final report.
- Reproducible gzip / SHA: outputs manifest and docs/design08/SHA256SUMS.txt; new .gitattributes LF.
