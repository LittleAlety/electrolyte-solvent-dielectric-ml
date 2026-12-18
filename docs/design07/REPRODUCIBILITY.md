# DESIGN-07 REPRODUCIBILITY

- Branch `design07` from D06.1 `be8bee9`; prereg commit `2507fcc`; worktree `E:/Claude Code/电解质ML/electrolyte_design06_1`; main untouched; Repo A read-only (actual HEAD e245f91 OPEN RESEARCH 2.3 round 2; 2.4 absent).
- Environment: main repo `.venv/Scripts/python.exe` (Python 3.12.14, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, matplotlib 3.11.2, PyYAML 6.0.3); CPU only; no HPC/paid services/wet-lab.

## Commands (from worktree root)

```
python scripts/design07/run.py --stage prepare
python scripts/design07/run.py --stage fit
python scripts/design07/run.py --stage inverse
python scripts/design07/run.py --stage audit
python scripts/design07/run.py --stage all --resume
python scripts/design07/run.py --stage blind      # verifies manifest; NOT_TESTED; no unblinding
python scripts/design07/design07_design.py ...    # CLI/API demos in decision/demo_cases.json
python scripts/design07/report.py                 # docs, figures, 90-WP ledger, hashes
python -m pytest tests/design07 -q
```
- Stage timings in this environment: prepare <1 s; fit ~20 s; inverse ~53 s; audit ~6 s; report ~ few s.
- **Clean-directory rebuild verified**: from a detached clean worktree at commit `b814b7e` (deleted outputs/docs, restored only tracked `prereg_freeze.json`; ran prepare/fit/inverse/audit/freeze_gzip/report), 37 outputs compared: 33 byte-identical including H701/H701 common/forced/equivalence/fixed-lambda/strategies/state and all gzip (mtime=0); 4 differ only by build timestamp (BLIND_STATUS, prepare_summary, manifest) or CRLF (`prereg_freeze.json` JSON content equal); `numeric_files_equal=true` in `outputs/design07/metrics/clean_rebuild.json`. D06.1 audit ~28 s, common-grid replay ~94 s, revised inner ~83 s.
- Inputs locked by `outputs/design06_1/D7_INPUT_LOCK.json`; prereg hashes `outputs/design07/prereg_freeze.json`; blind status `outputs/design07/blind/BLIND_STATUS.json`; manifest `outputs/design07/manifest.json`; SHA256 `docs/design07/SHA256SUMS.txt`.
- Predictions/decisions: `predictions/forward_boxcox.csv.gz`, `decision/inverse_boxcox.csv.gz` (10 λ x b=0..3 x dynamic/common x frac x tol), `inverse_M09_commonrule.csv.gz`, `inverse_R42.csv.gz`, `inverse_R41.csv.gz`, `selection_log.csv`, `strategies`, calibration, power; 90 WP ledger `outputs/design07/state.csv`.
- Seed 20261218 for bootstrap (10,000 draws shared component draw matrix); λ deterministic; no random ML in D07 (info ablation Ridge deterministic). D06.1/D06 seeds as recorded.
- Tests: design07 10 passed (~16 s; includes new-source addendum test) covering λ→0, inverse domain, x/φ, swap, units/limits, parity identity, identifiability rank, multiple roots, sequential nested, shared budget, duplicate temperature, no extrapolation, masked labels, fold leakage, cache/resume, seed/hash, blind anti-duplication, CLI, end-to-end. D06.1 6 passed (2 s). D05 29 passed / 1 failed (15 s): pre-existing D04 FROZEN_CANDIDATE_FORMULATIONS.csv hash mismatch vs docs/design04/SHA256SUMS at base 2521272 (git blob hash 351fd8... vs manifest c345d0...), not caused by this round. D06 10 passed / 1 failed (17 s): pre-existing D06 freeze manifest mismatch vs outputs/design06/prereg_freeze.json at base (configs/data hashes vs freeze commit); D06 blind test rewrites D06 state/BLIND_STATUS — restored to 2521272; D06 commit files end clean. Full historical root suite not run; no hidden timeouts. All tests were run with the main-repo venv on CPU.
- New source search 2026-12-18: links cited in DATA_LINEAGE/EXPERIMENT_BUDGET; no new raw data ingested; blind NOT_TESTED; no prospective experiment.


## New-source addendum (user-authorized extraction)

- `python scripts/design07/extract_new_sources.py` writes `outputs/design07/new_sources/barthel2000_table1.csv` (Barthel 2000 PC+DME Table 1; DOI 10.1021/je000098x; 108 rows; 6 usable temperatures 298.15–348.15 K; PDF SHA in extraction_manifest.json).
- `python scripts/design07/external_validate.py` evaluates frozen λ grid at b=1: forward λ=1 RMSE 0.156 (24 tasks); measured-grid oracle 0/18 (sparse grid unreachable); continuous PCHIP λ=1 18/18 (low power). See `docs/design07/NEW_SOURCE_ADDENDUM.md` and `NEW_SOURCE_GATES.csv`; D7-G9 pre-registered blind remains NOT_TESTED. EC/DMC 2017 SI blocked HTTP 403; article pure endpoints only.
