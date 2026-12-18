# CROSS-REPO 1.0 (A side) — contract v1.0.0

This directory freezes the shared contract, its schema and the A-side audits/release.

- `CROSS_REPO_CONTRACT_v1.md` — exact bytes of the shared contract (SHA256
  `cc4990709d5aa6f6b23bd37c324d58181f62f60e2012eba258261bfc58529942`).
- `schema/export_schema.json` — required files/columns, PK/FK, units, QC/origin enums, rule flags.
- `path_map.json` — logical contract paths → actual repository paths.
- `CR01_08_EVIDENCE_FREEZE.md`, `CR09_18_IDENTITY.md`, `CR19_28_LEGALITY.md` — audit findings
  (machine-readable outputs in `outputs/cross_repo_v1/audits/`).
- `A_RELEASE.md` — feature families, allowed tasks, what they cannot answer, coverage
  denominators, isolated items, Q1/Q2 statements, reproduction commands.
- `A_RECEIPT.json` — release commit, manifest SHA256, contract SHA256, export path, feature
  families, isolated items, reproduction command (written after the release commit).

Commands (see `scripts/cross_repo_v1/README.md`):

```bash
python -X utf8 scripts/cross_repo_v1/make_synthetic.py --out outputs/cross_repo_v1/synthetic
python -X utf8 scripts/cross_repo_v1/export.py --out outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/validate.py outputs/cross_repo_v1/export
python -X utf8 scripts/cross_repo_v1/run_audits.py
python -X utf8 -m pytest tests/cross_repo_v1 tests/test_repo_layout.py -q -p no:cacheprovider
```

The synthetic package under `outputs/cross_repo_v1/synthetic/` is marked **SYNTHETIC** and is
never a scientific deliverable. The formal package under `outputs/cross_repo_v1/export/` is
marked **FORMAL**; B should import it by full commit + manifest SHA256 only.
