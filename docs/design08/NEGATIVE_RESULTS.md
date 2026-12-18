# DESIGN-08 NEGATIVE RESULTS

- H801 FAIL: B09 conditional bound releases only 0.27% (3/1104 tasks), 2/3 released failed; correct release +0.09pp CI [0.0, 0.32]pp; baseline 0 released. Conservative 90% cluster-max quantile and scale model => almost all abstain; no reliability claim. Secondary tol0.5: 0.00pp.
- CR-H1 (1.1) NOT_ESTIMABLE: source+identity joint graph P1 has 3 components, giant 104/106 = 98.1%; pre-registered split cannot isolate; no confirmatory PASS/FAIL.
- P4 vs P0 decomposition (fixed P0 OOF, 1.1 analysis): Δ_P0=-0.279 (improvement 3.74%), Δ_P4=-1.539, Δ_rest=+0.612; training on P0 vs P4 flips P4 test sign (+0.004 vs -0.552); no general gain. η null.
- A v1.0 core block: only dipole block robust on ε primary P1 (add -2.013 CI excl 0); polarizability/frontier/gap not; eta null; gap exactly equals lumo-homo (max abs 1.8e-15); all 17 core features improve ε P1 (Δ -1.723 CI [-1.933,-0.273]) but P1 n=106 is not P0; no independent validation.
- H703 oracle high-order residual is algebraically M09 error using target; not deployable.
- No unseen source/prospective data; blind NOT_TESTED. No model gain claim overrides these failures.

## A v1.1 addendum

- After DESIGN-08 ran, A published v1.1 increment `eee35fc17d2beb6449c96a2437a7baff09b24e7e` / manifest `ae41cdcb7a1952c453951d96387fc9970e08b0d76d6315f117571a6300ec57a7` (parent v1.0 23149a3/6fde87c3; A_RECEIPT a2d3498; A HEAD f409f70e87fc60cf153c9f0342cdb6819185ac6f; 4 p24 features/24 values/6 neutral molecules; no new identities; 2.4 forbidden items excluded). B verified READY_IMPORT_VERIFIED.
- H801 is unchanged: it uses D06/D07 M09 inverse tasks, not A features; H801 remains FAIL (3/1104 released, 2 failures, diff 0.09pp CI [0,0.32pp]). H804 becomes PARTIAL_IMPORTED (B P0 overlap 5/6, P4 2/6; exploratory n=5 only). CR-H1 remains NOT_ESTIMABLE; no new blind/prospective.
