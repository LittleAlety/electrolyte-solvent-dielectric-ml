# CROSS-REPO 1B FINAL REPORT — Q3/Q4 重新验收（A import READY_IMPORT_VERIFIED; retrospective only）

## Bottom line

- B completed historical freeze/replay, data/label/Li audit, ML implementation repair, 16-cell factorial (H/D/P tracks separated), L0–L5 info ablation, negative controls, B-masked D05 pair sensitivity, D7 R42 log fix, synthetic contract tests and A-package advisory verification.
- **A import is READY_IMPORT_VERIFIED**: A released the 1A package at commit `23149a307be304539b5921cf008c8077bfa94a62` (manifest SHA256 `6fde87c380aa4b4eefd667abe29c5b33c6a2e375712259d1b987376ec084acc8`, A_RECEIPT at 619844a); B verified manifest hash at release commit, clean A worktree, tracked export, contract hash and all 8 files (364 molecules/401 microstates/11,573 observations/feature values/70 features/100 conflicts/47 QC rows). A main is 8346572 clean; A_RECEIPT says 2.4 is excluded from 1.0 export. `IMPORT_RECEIPT.json` = READY_IMPORT_VERIFIED; RTA-001 resolved. Final scientific status is retrospective/conditional, and prospective/new blind remains NOT_TESTED.
- **A-qualified cross-repo transfer**: pure ε primary common core/w21-neutral improves +19.6%/+18.3% (CI excludes 0) but legal Li adds no significant gain (CI crosses 0); η primary legal-Li +11.6% CI crosses 0 and core worsens; coverage and mixture null (all CIs cross 0). This supports a conditional pure-ε primary association, not a general microphysics-information gain or an independent validation.
- Four layers: **engineering** (scripts/CLI/tests/contract checks/synthetic corruption tests) PASS; **retrospective** (repaired same-protocol/redesigned analyses, same data) quantitative but not new blind; **unseen source** NOT_TESTED (no new untouched DOI; earlier D07 addendum new source Barthel 2000 is a separate post-hoc source, not A package validation); **prospective** NOT_TESTED (no wet-lab).

## Q3/Q4 reassessment

- Definitions (from DESIGN-03): **Q3** can reliability/refusal be judged before design? **Q4** what minimum experimental information is needed? Cross-repo 1B adds: Q3 reliability/refusal for microphysics-informed pure/mixture prediction; Q4 information-level cost/value.
- **Q3**: **downgrade/withdraw the specific "A6 microphysics descriptors improve pure ε/η" historical claim** as a pre-registered PASS: original D4-G5/H405 evidence (A6 worse) was obtained through a buggy Ridge path and contaminated label admission; after fixing tuning only (1000) ε improves 13.9% (CI [-2.696,-0.435]) and η 14.2% (CI crosses 0); after all fixes (1111) ε n=87 13.9% (CI [-2.623,-0.137]) and η n=58 18.1% (CI [-0.401,-0.005]). This is a **numerical trend reversal conditional on repair choices**, not an independent validation; keep original gate FAIL and label new scheme retrospective/repaired. For mixture pair descriptors, **maintain FAIL**: D5-G3/H508 L4 worse (+8.40 MAE, CI [4.09,12.41]) even after B Li masking. For the earlier D06/D07 RK/Box-Cox/inverse conclusions: **maintain** (no direct dependency on D04 tuned ablation or dielectric_v04 label policy); D07 H701 still FAIL and fixed RK1 remains preferred; D06.1 correction remains valid.
- **Q4**: information-level ablation shows dipole/polarizability/environment (L2–L5) reduce pure ε error vs L0 (7.263→5.945/5.916/6.159/5.981) and η L0 .774→L4 .634; but L5 is legacy-masked only, L6 real ensemble and L8 many-body are BLOCKED, and pair L7 is negative. Therefore the "more microphysics is better" claim is **downgraded to domain-specific association**, not a monotone information-value law. Minimum experimental information conclusion from D07 (one midpoint measurement, fixed RK1/λ=1; second point not worth default) is **maintained**; D4/D5 historical negative results are **maintained** under original gates.
- **What must be withdrawn/downgraded/maintained**:
  - Withdraw: any implicit claim that old D4-G5 Ridge evidence was a fair test (it used an ElasticNet-CV alpha for final Ridge and included 7 false labels/GVL average).
  - Downgrade: repaired D4-G5/H405 directional improvement is retrospective, fold/factory-sensitive, not independent/blind; anchor MAE values not exactly reproducible.
  - Maintain: D5-G3/H508 FAIL; D04-G2/G5 historical FAIL; D06/D06.1/D07 RK and statistical conclusions; D07 H701 FAIL; no prospective claim.
  - Add: NMA quarantine; strict label admission; Li-before-imputation masking; D7 log erratum; explicit contract/blocked import.

## Anchors and exactness

- Matched external audit: n ε primary 87, η 58; coverage n 210/166. Not exactly matched: A0/A6 MAE anchors (7.781/5.924; 8.138/7.819; .721/.610; .555/.560) vs ours (7.263/6.251; 7.461/7.653; .774/.634; .558/.560); no threshold/seed tuning; see `metrics/anchor_reconciliation.csv`.
- Legend: old = frozen D04; repaired_same_protocol = tune fix only; redesigned = tune fix + NMA quarantine + strict labels for ε + Li mask. Original gates remain FAIL; new scheme is not retroactive PASS.

## DESIGN-08 release

- WP01–08 ERRATA: READY_RETROSPECTIVE (this report).
- WP09–20 independent mathematical bounds/synthetic: READY (independent of A package; preserve D06/D06.1/D07 RK math).
- WP21–28, WP31–32: QUARANTINED pending contract-qualified features/prospective; WP31–32 legacy handoff not production.
- WP29–30: READY_RETROSPECTIVE_IMPORT_VERIFIED; H804/G6: READY_RETROSPECTIVE_ONLY (A package imported; no new blind/prospective); prospective/blind: BLOCKED_INPUT (new source/experiment required).
- WP33–40: READY_LAYERED (CLI/report; no promotion of blocked evidence).
- Input families: B ε v04 QUARANTINED (strict admitted subset 239 rows/239 IK; 7 false excluded; temperature conflicts retained); B viscosity QUARANTINED (legacy labels; B mask); A legacy 360 QUARANTINED; A formal 1A READY_IMPORT_VERIFIED (release 23149a3; 2.4 excluded); D04/D05 legacy QUARANTINED_HISTORICAL_ONLY; D06/D06.1/D07 READY_RETROSPECTIVE.

## Missing evidence / best next information

- New untouched independent DOI and prospective wet-lab for independent confirmation; current A/B transfer is retrospective on already-viewed data (no blind/prospective claim).
- Broader contract-qualified L6 real-ensemble coverage and L8 many-body tables; L6 ens.* currently 12 molecules (coverage only 3/87 ε primary, 3/58 η) and L8 absent.
- Resolve temperature conflicts / duplicate compilations in B ε v04 and freeze an admitted v1 label file; expand η Li legality beyond legacy flags; A 2.4 (8346572) excluded from 1.0 export—issue 1.1 if included.
- Tests: synthetic contract tests 10 corruption cases all rejected + valid package accepted; cross_repo_v1 11 passed; affected D05/D06/D06.1/D07 regression run (D05 29+1 fail, D06 10+1 fail, D06.1 6 pass, D07 9+1 fail line-ending; D04 tests directory absent); full historical root suite not all run.
- No positive gain was required for technical acceptance; A package import verified and unblocked retrospective branches, but Q3/Q4 conclusions remain conditional and prospective/unseen-source validation is NOT_TESTED.
