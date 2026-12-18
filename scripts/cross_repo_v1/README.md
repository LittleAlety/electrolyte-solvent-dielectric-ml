# scripts/cross_repo_v1 — CROSS-REPO 1.0 (A side)

Contract v1.0.0 commands for the read-only A export.  All CSV outputs are UTF-8,
LF, empty-field null, lowercase booleans; IDs are strings.

| Command | Purpose |
|---|---|
| `python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export` | Build the formal export package (identity, microstates, source map, observations, feature catalog/values, conflicts, QC counts, manifest). Deterministic. |
| `python -X utf8 scripts/cross_repo_v1/validate.py <package_dir>` | Validate a package against the contract rules (required files/columns, PK/FK, units, manifest hashes, target/leakage, acyclicity, missing/constructed/illegal-Li isolation, synthetic marker, optional fold overlap). Exit 0 only if valid. |
| `python -X utf8 scripts/cross_repo_v1/diff.py <old> <new>` | Row-level diff by primary key + header/manifest status. Exit 1 when different (use `--no-fail` or `--ignore-manifest`). |
| `python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic` | Build the minimal **SYNTHETIC** package for contract tests (never a scientific deliverable). |
| `python -X utf8 scripts/cross_repo_v1/run_audits.py` | Rebuild CR01–28 audit outputs under `outputs/cross_repo_v1/audits/` (raw index/hashes, 9/9 copies, dependency graph, headers/units, identity, legality, polarizability, DEC/EA, A23 columns, legacy diff, leakage, 2.4 availability). |

Reproduction:

```bash
python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic
python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/validate.py outputs/cross_repo_v1/export
python -X utf8 -m pytest tests/cross_repo_v1 -q -p no:cacheprovider
```

Paths are registered in `docs/65_repo_layout.md`; the logical→actual map is in
`docs/cross_repo_v1/path_map.json`.
