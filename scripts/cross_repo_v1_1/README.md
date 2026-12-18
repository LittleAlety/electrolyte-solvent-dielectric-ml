# scripts/cross_repo_v1_1 — CROSS-REPO 1.1A (A side)

Contract v1.0.0 data dictionary/rules continue; v1.0 export is read-only and the
v1.1 increment is published separately.  All CSVs: UTF-8, LF, empty-field null,
lowercase booleans, IDs as strings.

| Command | Purpose |
|---|---|
| `python -X utf8 scripts/cross_repo_v1_1/build_v1_1_metadata.py` | Batch A1 (CR129–134): Core 17 qualification, method×geometry pairs, primary→min / min→ensemble audit, selection rules; writes `outputs/cross_repo_v1_1/metadata/`. |
| `python -X utf8 scripts/cross_repo_v1_1/build_v1_1_export.py` | Batch A2 (CR135–138): build the v1.1 increment under `outputs/cross_repo_v1_1/export/` (manifest, CORE_PROVENANCE, CONTEXT_SELECTION, FEATURE_DELTA, QC_EXCLUSIONS, COVERAGE, RELEASE_NOTES + identity/observation/catalog/source-map deltas). |
| `python -X utf8 scripts/cross_repo_v1_1/validate_increment.py <increment_dir>` | Validate the increment against contract rules, parent v1.0 hash, FK closure, action semantics, units, target/leakage and clean rebuild. |

The v1.0 package remains at `outputs/cross_repo_v1/export/`; do not overwrite it.
The v1.1 export is an increment: new feature values use new IDs (`p24.*`),
`FEATURE_DELTA.supersedes_id` is null for new values, and no old v1.0 value is
overwritten.
