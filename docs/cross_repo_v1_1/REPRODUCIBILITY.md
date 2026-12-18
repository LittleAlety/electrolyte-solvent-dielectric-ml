# CROSS-REPO 1.1B REPRODUCIBILITY

- Branch `research/cross-repo-1.1b` from f1fe696; worktree `electrolyte_cross_repo_1_1b`; A v1.0 read-only import 23149a3/manifest 6fde87c3; A v1.1 absent; design08 merged (design08 commit in history).
- Commands: `python scripts/cross_repo_v1_1/build_panels.py`; `python scripts/cross_repo_v1_1/analysis.py`; `python scripts/cross_repo_v1_1/sentinel.py`; `python scripts/cross_repo_v1_1/reproduce_failures.py`; design08 `python scripts/design08/run.py all --resume` and `run.py blind`; `python scripts/cross_repo_v1_1/finalize.py`; tests `python -m pytest tests/cross_repo_v1_1 tests/design08 -q`.
- Inputs frozen: outputs/cross_repo_v1 frozen/v1.0; docs/cross_repo_v1_1/CR_PREREGISTRATION.md (commit a0de393); target outputs in outputs/cross_repo_v1_1 and outputs/design08.
- Seeds: 20261217/20261218; no Python hash; LF .gitattributes; fixed gzip where present; no old hash refreshed.
- Tests in delivery: cross_repo_v1_1 7 passed; design08 10 passed; cross_repo_v1 regression 11 passed; affected D04-D07 regression results listed in FINAL_REPORT.
- No force push/main merge; A read-only.
- A v1.1 import: `python scripts/cross_repo_v1_1/integrate_a_1_1.py`; `python scripts/cross_repo_v1_1/sentinel.py`; release eee35fc / manifest ae41cdcb; tests updated for READY_IMPORT_VERIFIED.
