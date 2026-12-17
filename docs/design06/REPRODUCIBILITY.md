# DESIGN-06 REPRODUCIBILITY

- Branch `design06` from `design05` `cdf8f7eb1f600240edf0e7b17d5a137f13cb59ac`; prereg freeze commit `0ffcc66`.
- Environment: `.venv/Scripts/python.exe` Python 3.12.14, numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, RDKit 2026.03.6, matplotlib 3.11.2, PyYAML 6.0.3. No new HPC/MD jobs.
- Seeds: headline 20261218; 3/10-seed stability protocol in `configs/design06/models.yaml`; deterministic seeds for bootstrap/splits; no `hash()`.

## Commands (from repo root)

```
.venv/Scripts/python.exe scripts/design06/freeze.py
.venv/Scripts/python.exe scripts/design06/run.py --stage audit
.venv/Scripts/python.exe scripts/design06/evaluate.py --folds all
.venv/Scripts/python.exe scripts/design06/metrics.py
.venv/Scripts/python.exe scripts/design06/stacking.py
.venv/Scripts/python.exe scripts/design06/inverse.py
.venv/Scripts/python.exe scripts/design06/inverse_stats.py
.venv/Scripts/python.exe scripts/design06/secondary.py
.venv/Scripts/python.exe scripts/design06/inner_selection.py
.venv/Scripts/python.exe scripts/design06/run.py --stage blind
.venv/Scripts/python.exe scripts/design06/finalize.py
.venv/Scripts/python.exe -m pytest tests/design05 tests/design06 -q
```
- Runtime in this environment: evaluate full ~13.4 min (including ML/aux/M44); metrics ~10.4 min (bootstrap loops; could be optimized but not rerun for correctness); inverse ~3.9 min; secondary ~4 min; inner selection ~16 s; audit ~3 s. Full historical suite was not all rerun (recorded timeout/unrun); design05+design06 run separately.
- `--stage all --resume` respects existing outputs; `--stage blind` verifies frozen manifest (configs/data/folds), reports gzip-mtime-only drift (content equals freeze commit), code drift after freeze (engine.py bug fix documented), and NOT_TESTED (no untouched DOI); it does not unblind.
- Freeze integrity: configs/data/folds hashes; gzip content comparison against commit `0ffcc66`; `blind/BLIND_STATUS.json`.
- Predictions: 43 point-config `.csv.gz` files under `outputs/design06/predictions/` (per-row fields incl. run_id, fold, DOI, pair, T, x, target, budget, read points, model, seed, input hash, prediction, intervals, truth, status, cost). `_parts` are intermediate and removed at delivery.
- Figures: `outputs/design06/figures/` and `docs/design06/figures/`.
- SHA256: `docs/design06/SHA256SUMS.txt`, `outputs/design06/manifest.json`.

## Tests

design05 30 passed; design06 11 passed; full historical suite not all rerun (timeout recorded); 3-seed stability run for random ML M36-M40 (high seed variability); M43/M44/M49 seed stability not run (limitation)
- `tests/design06/test_design06.py` covers units/pure limits/exchange/chain rule finite difference, parity identity, matrix rank, cross-fold contamination, cache invalidation, calibration point isolation, budget overspend, masked labels, duplicate temperatures, multiple roots/unreachable, NaN, cross-process reproducibility, CLI, end-to-end outputs/docs.
- `tests/design05` 30 tests passed; design06 suite passed at delivery (see final count in manifest/test log).
