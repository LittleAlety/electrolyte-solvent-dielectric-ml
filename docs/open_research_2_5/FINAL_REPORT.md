# OPEN RESEARCH 2.5 — FINAL REPORT

- Date: 2026-12-18; branch `research/open-research-2.5` (base 2.4 `8346572029fe95539c7c11b5160cc2e9f558d593`).
- Zero new quantum calculations this round: no verifiable remaining WHU-HPC authorization/
  budget; local CPU used for analysis only. No 552 batch, no formal OR-P5, no MD, no T6 restart.
- Main question: when does a low-cost physical approximation preserve the reference model's
  relative judgment, and can upgrade-needing systems be flagged before the expensive run?
- Kept statuses: C2 PROVISIONAL, reduction axis NOT_ESTABLISHED, Li-specificity
  NOT_IDENTIFIABLE, many-body NOT_IDENTIFIABLE, OR-P5 not confirmed, B D04/D05 negatives.

## Part 1 — A package usability

- The A 1.1 increment (release `eee35fc`, manifest SHA `ae41cdcb...`, contract
  `cc499070...`) is usable by B only after the v1.0 package: 4 new `p24.*` neutral response
  features for 6 molecules, 24 new QC-A feature values; no new identities; v1.0 read-only.
- 2.4 was split into QC evidence / allowed new features / forbidden training items; K+,
  explicit water clusters, AN/DME anions, DEC and DMC-only field are **not** features.
- 2.5 results are **not** in the frozen 1.1 package; any use requires a separate version.

## Part 2 — Q1/Q2 scientific progress

### Q1 (method/geometry)

Primary historical test P3.4: **PASS** (n=155 strict; rho(charge)=0.2715,
rho(distance)=-0.1194; n=156 sensitivity rho(charge)=0.2715,
rho(distance)=-0.1199).  Historical thresholds were not changed.

Proxy metrics (low vs higher-level proxy; proxy is not experiment):

| contrast | property | n | bias | MAE | Spearman | top20 | pair inversion | failure |
|---|---|---|---:|---:|---:|---:|---:|---:|
| C1.dipole | dipole_D | 238 | 0.3501 | 0.4287 | 0.9272 | 15/20 | 0.0945 | 0.2311 |
| C1.polar | polarizability_au | 213 | 4.5987 | 5.1041 | 0.9909 | 19/20 | 0.0369 | 0.0423 |
| C1.homo | homo | 238 | -4.5571 | 4.5571 | 0.8958 | 13/20 | 0.1338 | 1.0000 |
| C1.lumo | lumo | 238 | -4.2593 | 4.2613 | 0.9508 | 12/20 | 0.0885 | 0.8319 |
| C1.gap | gap | 238 | 0.2978 | 1.4827 | 0.9708 | 14/20 | 0.0705 | 0.4328 |
| C2.dipole | dipole_D | 234 | -0.0960 | 0.1499 | 0.9864 | 19/20 | 0.0368 | 0.0085 |
| C2.gap | gap | 234 | 1.1911 | 1.1953 | 0.9575 | 18/20 | 0.0781 | 0.7564 |
| G1.dipole | dipole_D | 238 | -0.0236 | 0.0609 | 0.9966 | 20/20 | 0.0199 | 0.0000 |
| G1.polar | polarizability_au | 238 | -0.9914 | 0.9962 | 0.9999 | 20/20 | 0.0026 | 0.0000 |
| G1.homo | homo | 238 | 0.0207 | 0.0314 | 0.9982 | 20/20 | 0.0150 | 0.0000 |
| G1.lumo | lumo | 238 | 0.0830 | 0.0866 | 0.9966 | 19/20 | 0.0176 | 0.0000 |
| G1.gap | gap | 238 | 0.0623 | 0.0766 | 0.9977 | 19/20 | 0.0152 | 0.0000 |

Early warning (family-held-out 95% bounds; 500 identity bootstrap):

| contrast | n_pairs | inversions | coverage | recall | false release |
|---|---:|---:|---:|---:|---:|
| C1.dipole | 3046 | 428 | 0.0607 | 0.9813 | 0.0432 |
| C1.polar | 2533 | 141 | 0.5215 | 1.0 | 0.0 |
| C1.homo | 3046 | 481 | 0.0000 | 1.0 |  |
| C1.lumo | 3046 | 301 | 0.0000 | 1.0 |  |
| C1.gap | 3046 | 236 | 0.0923 | 1.0 | 0.0 |
| C2.dipole | 2948 | 149 | 0.3850 | 0.9329 | 0.0088 |
| C2.gap | 2948 | 272 | 0.0244 | 1.0 | 0.0 |

Hypotheses:

| id | status | evidence |
|---|---|---|
| H2.5-1 | NOT_SUPPORTED | Spearman=0.9272; top20=15/20; inversion=0.0945; failure=0.2311; n=238 |
| H2.5-2 | SUPPORTED | Spearman=0.9909; top20=19/20; inversion=0.0369; failure=0.0423; n=213 |
| H2.5-3 | NOT_SUPPORTED | Spearman=0.8958; top20=13/20; inversion=0.1338; failure=1.0000; n=238 |
| H2.5-3b | NOT_SUPPORTED | Spearman=0.9508; top20=12/20; inversion=0.0885; failure=0.8319; n=238 |
| H2.5-3c | NOT_SUPPORTED | Spearman=0.9708; top20=14/20; inversion=0.0705; failure=0.4328; n=238 |
| H2.5-4 | SUPPORTED | Spearman=0.9864; top20=19/20; inversion=0.0368; failure=0.0085; n=234 |
| H2.5-4b | NOT_SUPPORTED | Spearman=0.9575; top20=18/20; inversion=0.0781; failure=0.7564; n=234 |
| H2.5-5 | SUPPORTED | Spearman=0.9966; top20=20/20; inversion=0.0199; failure=0.0000; n=238 |
| H2.5-6 | SUPPORTED | coverage=0.0607; recall=0.9813 (CI 0.9451-1.0); false_release=0.0432 (CI 0.0-0.1299); n_pairs=3046 |
| H2.5-6b | SUPPORTED | coverage=0.0923; recall=1.0 (CI 1.0-1.0); false_release=0.0 (CI 0.0-0.0); n_pairs=3046 |
| H2.5-7 | SUPPORTED | 43 flip pairs out of 23436 pairs among 217 neutral single molecules |
| H2.5-7b | SUPPORTED | primary->ensemble 8/66; min->ensemble 3/66; current g_min vs g_ensemble 0/66 at 0.05 kcal/mol |
| H2.5-8 | PASS | n=155: rho(q)=0.2715, rho(dist)=-0.1194; n=156 sensitivity rho(q)=0.2715, rho(dist)=-0.1199; water rho(q)=0.1757, rho(dist)=-0.1171 |
| H2.5-9 | SUPPORTED | DMC gas: finite-field alpha_iso=46.824 a.u. vs analytic=46.804 a.u. (consistent within step); 2.3/2.4 HOMO shifts are separate |
| H2.5-10 | NOT_IDENTIFIABLE | B RETURN_TO_A RTA-005: L8 absent; no A/B/AB tables |
| H2.5-11 | MAINTAINED | 2.4 verdicts; no new jobs in this round |

### What boundary is supported

- **Same state + same geometry + same environment**: low-cost GFN2 vs ORCA r2SCAN-3c proxy
  comparisons are only as strong as the reported Spearman/top-20/inversion metrics; they do
  **not** establish experimental accuracy, and the higher-level proxy is not experiment.
- **Geometry and environment are part of the state**: same-method geometry changes
  (GFN2 vs ORCA optimised) and gas→water ALPB changes produce real order flips; geometry
  must be fixed before attributing a difference to method.
- **Error-bound protection cannot be certified on the same batch**: only family-held-out
  calibration is used; coverage/recall/false-release are conditional on the 14 families and
  the 95% quantile, and 500 identity-bootstrap intervals are reported.
- **P3.4** was testable on existing clean data and is reported at its frozen threshold.

### What is only descriptive (not mechanistic)

- Proxy bias/MAE/rank tables (r2SCAN-3c is a proxy, not experiment; no label used).
- Environment counterexample counts (GFN2/ALPB model environments; 6/23-molecule coverage
  and 6-molecule panel are not the 360 population).
- 2.4 polarizability panel gas vs water (6 molecules) is descriptive; no new liquid-phase claim.
- Q2 matching audit: only matched state/geometry/environment comparisons can be attributed;
  unmatched reaction-field source term, electron count, coordination and solvent shell are
  annotated, not explained away.  Total-energy polarizability is not orbital shift; many-body
  remains NOT_IDENTIFIABLE; Li-specificity remains NOT_IDENTIFIABLE; reduction axis NOT_ESTABLISHED.

### What observation is needed next (information value ranking)

1. **R1 DEC wB97X-D4/def2-TZVPD Opt+AnFreq** — tests whether DEC has a legal high-level C2
   minimum (2.4 r2SCAN local min is +0.0186 eV higher at wB97X SP than the saddle).  High
   value; expensive (est. ~20–40 core-hours); not executed (no verifiable budget).
2. **R3 r2SCAN-3c vs wB97X-D4 proxy check on 6 neutral molecules (SP+Polar)** — tests proxy
   adequacy for dipole/polarizability; moderate cost (~2–6 core-hours).
3. **R2 C3 TMP/DEC/rigid conformer search** — tests pool_limited/C3 coverage (~5–15 core-hours).
4. **R4 AN/DME new electron-binding route** — different functional/basis/EOM-EA, not a repeat
   of STAB-failed input (~4–10 core-hours).
5. **R5 neutral DMC/water dimer/trimer many-body response** — opens L8; single dimer cannot
   infer liquid phase (~6–15 core-hours).
See `RESOURCE_COST_TABLE.csv`; all routes are NOT_EXECUTED this round.

## Files

`PREREGISTRATION.md`, `PREDICTION_AUDIT.csv`, `P34_RESULT.csv`, `PROXY_METRICS.csv`,
`RANK_BOUNDARIES.csv`, `RANK_PAIRS.csv`, `EARLY_WARNING_METRICS.csv`,
`COUNTEREXAMPLES.md`, `COUNTEREXAMPLE_TABLE.csv`, `STATE_VALIDITY.csv`,
`Q2_MATCHING_AUDIT.csv`, `FIELD_TENSOR_AUDIT.csv`, `RESOURCE_COST_TABLE.csv`,
`HYPOTHESIS_RESULTS.csv`, `PREDICTION_REGISTER_2_5.csv`.
