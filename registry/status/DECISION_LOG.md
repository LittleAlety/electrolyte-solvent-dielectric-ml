# UER v1.0 Decision Log

## 2026-12-19 — Batch 1 (research/uer-v1.0)

1. **Branch**: created `research/uer-v1.0` at main `86dd0e14`; pushed to origin.
2. **History restoration**: merged `legacy/ML/research/cross-repo-1.1b` (restores DESIGN-07/08 and CROSS-REPO 1.1B incl. A v1.1 import) and `legacy/HB/research/open-research-2.5` into the branch. Reason: migration squash `126a6a17` preserved them only on legacy branches, not in main ancestry.
3. **DESIGN-06 outputs**: restored `docs/design06` + `outputs/design06` from `25212726` (deleted by the squash).
4. **Byte fidelity**: added `-text` rules in `.gitattributes` for design06/07/08, cross_repo_v1_1, design06_1 frozen files so frozen SHA256SUMS / D7_INPUT_LOCK stay valid (CRLF restored). Decision: frozen bytes are authoritative.
5. **CROSS-REPO 1.1A not merged**: `docs/cross_repo_v1/FINAL_REPORT.md` add/add conflict (A 1.0 report vs B 1.1B report). Left unmerged for content arbitration; 1.1B side retained in branch.
6. **Asset registry**: minimal `uer.registry.AssetRegistry` (CSV relation tables) + `uer.classification`; 10 mandatory section-6 tests implemented (41 unified tests pass).
7. **WP register**: 130 WPs in `WORK_PACKAGE_REGISTER.csv` + `WP_DEPENDENCIES.csv` (acyclic validated), mirrored to repo `registry/work_packages`.
8. **Status**: 5 done (UER001,002,004,005,025), 1 partial (003), 3 in_progress (006,013,031), 1 blocked_resource (UER119), rest pending.
9. **No new HPC jobs**; no new quantum/MD calculations; zero-compute panel/block analysis (UER083/086/087/088 retrospective only).
10. **A v1.1**: manifest `ae41cdcb...` verified 15/15 files; H804 remains PARTIAL.
