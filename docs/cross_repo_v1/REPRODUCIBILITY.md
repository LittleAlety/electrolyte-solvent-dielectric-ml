# CROSS-REPO 1B REPRODUCIBILITY

- Branch `research/cross-repo-1b` in worktree `E:/Claude Code/电解质ML/electrolyte_cross_repo_1b`, based on `6b13726`; original D04 f0fde1d, D05 cdf8f7e, D06 2521272, D06.1 be8bee9, D07 6b13726 frozen/copied under `outputs/cross_repo_v1/frozen/`; no original D04/D05 files modified; no main changes.
- Environment: main repo venv Python 3.12.14 (pandas/numpy/scikit-learn/RDKit); CPU only; no HPC, wet-lab, paid service; no new blind data.
- Commands (from worktree root):
  - `python scripts/cross_repo_v1/cross_repo_v1.py verify-import` → A package gate + synthetic contract tests (`outputs/cross_repo_v1/import/IMPORT_RECEIPT.json`, `synthetic_contract_tests.csv`).
  - `python scripts/cross_repo_v1/cross_repo_v1.py audit` → CR29–38 audit + D7 logfix (`outputs/cross_repo_v1/audit/`).
  - `python scripts/cross_repo_v1/cross_repo_v1.py replay` → A-package verify + audit + legacy replay check; `factorial`/`ablate` → `scripts/cross_repo_v1/mlfix.py` (repaired tune, factorial 16 cells, information levels L0-L5, negative controls, mixture B-mask; ~5.5 min CPU); `report` → docs/gates/state/manifest.
  - `python scripts/cross_repo_v1/cross_repo_v1.py all --resume` → resume missing stages; NO blind unblinding command exists; final cross-repo is READY_IMPORT_VERIFIED for retrospective A-qualified transfer; prospective/blind NOT_TESTED.
  - `python -m pytest tests/cross_repo_v1 -q` (see delivery for counts); affected D04–D07 regression suites run and unrun items listed in FINAL_REPORT.
- Frozen seeds: 20261217 (D04/D05), 20261218 (D06/D07/diagnostic bootstrap). No Python `hash()` used; stable SHA-derived seeds; ID reads as strings; CSV UTF-8/LF; booleans strict true/false; unknown null+reason.
- A package: release commit `23149a307be304539b5921cf008c8077bfa94a62`, branch research/cross-repo-1a, manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`, A_RECEIPT `619844a`; B verify-import confirms manifest hash at release commit, clean worktree, tracked export, contract hash; A main `8346572`, 2.4 excluded from 1.0 export. Transfer: `scripts/cross_repo_v1/a_transfer.py`.
- Outputs: `frozen/`, `audit/`, `metrics/`, `predictions/` (per-molecule pure predictions for 0000/1000/1111 A0/A6 ridge/elasticnet/rf), `import/`, `state.csv`, `manifest.json`.
