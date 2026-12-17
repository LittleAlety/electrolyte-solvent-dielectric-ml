# DESIGN-05 REPRODUCIBILITY

- Date 2026-12-17; branch `design05` from `design04` `f0fde1d`.
- Environment: `.venv/Scripts/python.exe` Python 3.12.14 (numpy 2.5.3, pandas 3.0.6, scipy 1.18.1, scikit-learn 1.9.1, RDKit 2026.03.6, matplotlib 3.11.2); MD env E:/conda_md Python (OpenMM 8.6.1, openff.toolkit/interchange, RDKit 2026.09.2; missing parmed/mdtraj/am1bcc/polarizable FF).
- Seeds: deterministic seeds 20261217 (+ offsets) for splits/bootstrap; `hash()` never used; cross-process determinism test on design program.

## 1. Scripts (run from repo root)

Data/state/WP0501/0504:
```
.venv/Scripts/python.exe scripts/design05/extract_unified_data.py
.venv/Scripts/python.exe scripts/design05/wp0501_0504_state.py
```
Physics reference/tests: `scripts/design05/mix_reference.py` (library).
Amplitude-shape/identifiability/classification:
```
.venv/Scripts/python.exe scripts/design05/wp0505_0508_shape.py
```
Pair descriptors/cross-scale:
```
.venv/Scripts/python.exe scripts/design05/wp0509_pair_crossscale.py
```
Thermo/transport/temperature:
```
.venv/Scripts/python.exe scripts/design05/wp0513_0516_thermo_transport.py
```
Calibration/abstention:
```
.venv/Scripts/python.exe scripts/design05/wp0518_0519_calibration_abstention.py
```
Design program (`scripts/design05/design05_design.py`) and demo:
```
.venv/Scripts/python.exe scripts/design05/design05_design.py --pair "HDGQICNBXPAKLR-UHFFFAOYSA-N|LPSXSORODABQKT-FIRGSJFUSA-N" --T 303.15 --eps-target 2.06 --eps-tol 0.5 --visc-max 0.002 --budget 1 --out outputs/design05/wp0520/demo_assisted.json
```
xTB pilot: `scripts/design05/wp0510_xtb_pilot.py` (prepares 60 xyz + batch script; jobs on WHU HPC; energies collected to `outputs/design05/wp0510/xtb_results.csv`; interactions summarized by post-processing).
MD audit: `scripts/design05/wp0521_md_audit.py`.
Freeze/validate new candidates:
```
.venv/Scripts/python.exe scripts/design05/wp0522_freeze_validate.py
```
Per-WP artifact generator: `scripts/design05/make_wp_artifacts.py`.
Docs generator scripts: `write_docs1.py` ... `write_docs4.py` (or final docs are committed).
Tests:
```
.venv/Scripts/python.exe -m pytest tests/design05 -q
```
(Historical tests: `tests/test_design04.py` etc. remain; run full suite as needed.)

## 2. Data splits and seeds

- dev 13 DOI (149 curves); historical test 22 DOI (205 curves; viewed, not fresh); external 12 curves/13 systems (new unused DOIs, 2 DOI); calibration = 4 historical design03 holdout DOIs (calibration only, not fresh). No test labels used for calibration/weights; domain weights use test features only.
- Bootstrap: 500-2000 resamples; DOI cluster for test, external has 1 DOI cluster (CI degenerate; reported, not overstated).

## 3. Verification

- `tests/design05/test_physics_reference.py`: analytic vs finite-difference derivatives, pure limits, exchange symmetry, units/phi, nonmonotone/multi-root/unreachable, identifiability formula, normalization, leakage/splits, cross-process determinism, cluster bootstrap, calibration, end-to-end design states, HPC I/O parse, electronic state legality, MD blockers, frozen immutability, historical negatives.
- `tests/design05/test_design05_outputs.py`: database/units, strict thermo matching, amplitude/identifiability verdicts, pair/cross-scale negatives, viscosity/transport/temperature, shift/calibration/states, frozen/validation, xTB/MD artifacts, WP artifacts.
- `SHA256SUMS.txt` and `REPRODUCIBILITY_MANIFEST.json` at `docs/design05/` list hashes of scripts, docs, key outputs, manifests, and frozen/validation files. `tests/design05` verifies the DESIGN-04 frozen file against its committed SHA256SUMS.
- Reproduce in order; all numbers in docs are read from structured outputs (no hand-typed fabricated values). If outputs change, regenerate docs/artifacts and SHA256SUMS.

## 4. Known non-reproducible/external items

- xTB energies require WHU-HPC (`ssh ...`); job IDs/timestamps in `HPC_RESOURCE_LEDGER.csv`. Raw xTB outputs are not committed; only energies/geometries/manifests.
- No MD data.
- External ThermoML XMLs are local files; manifest hashes record them. Full ThermoML 2020 is not included.
- Git remote fetch failed transiently at start; local refs recorded. Push uses `git config http.postBuffer 524288000` if needed; branch `design05` only, no merge to main.
