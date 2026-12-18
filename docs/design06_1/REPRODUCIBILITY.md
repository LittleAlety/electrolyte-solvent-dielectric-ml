# DESIGN-06.1 REPRODUCIBILITY

- Branch `design06.1` from `design06` `252127265d6cd6ac5df6bac5f4e78e8e49752a39`; worktree `E:/Claude Code/电解质ML/electrolyte_design06_1`; original D6 frozen files untouched (`docs/design06/SHA256SUMS.txt` and D6 manifest verified).
- Environment: main repo `.venv/Scripts/python.exe` (Python 3.12.14, numpy/pandas/scipy/scikit-learn); CPU only; no HPC.

## Commands

```
python scripts/design06_1/audit.py          # A01-A07 tables, 28 s
python scripts/design06_1/common_grid.py    # A07 common-grid replay, 94 s
python scripts/design06_1/revised_inner.py  # A06 re-selection + fixed-choice outer contrast, 83 s
python scripts/design06_1/report.py         # erratum/impact/gates/lock
python -m pytest tests/design06_1 -q
```
- `audit.py` uses independent weight implementations in `scripts/design06_1/weights.py`; exact old 2000-draw reproduction matches saved D6 `main_contrast.json` (R −0.552729, CI [−3.81594, 0.24597], tail 0.8875).
- Corrected 10,000-draw bootstrap: fixed seed 20261218; shared component draw matrix across models; repeated clusters kept by index-matrix multiplicity (no groupby collapse); delete-one and cluster sizes reported.
- No old freeze script run; no D6 output overwritten; D7 input lock in `outputs/design06_1/D7_INPUT_LOCK.json`.
- Tests: `tests/design06_1` covers weight identities, synthetic hand case 5.75, old-bug discrepancy/unbalanced example, direction R/D, shared bootstrap/RNG, duplicate-key rejection, empty/single-cluster, M50 tolerance mix, continuous no-extrapolation, frozen-file immutability and end-to-end outputs/docs. (Test counts reported in delivery.)
