# OPEN RESEARCH 2.5 — PREREGISTRATION (frozen before analysis)

- Date: 2026-12-18; branch `research/open-research-2.5` (from 2.4 `8346572029fe95539c7c11b5160cc2e9f558d593`); zero new
  quantum jobs in this round: no verifiable remaining WHU-HPC authorization/budget is
  available to this session, and the local CPU is used only for analysis.  No 552 batch,
  no formal OR-P5, no MD, no T6 restart.
- Main question: given the same molecule and an explicit electronic state, under what
  conditions does a low-cost physical approximation preserve the reference model's
  **relative** judgment, and can upgrade-needing systems be identified before the
  expensive calculation?  Q1 = molecule/method/geometry; Q2 = chemical environment.
- Frozen statuses (kept unless a matching new evidence appears): C2 PROVISIONAL;
  reduction axis NOT_ESTABLISHED; Li-specificity NOT_IDENTIFIABLE; many-body
  NOT_IDENTIFIABLE; OR-P5 not confirmed; 2.4 explicit water shell is not an unsalted
  pure-liquid monomer; B D04/D05 negatives preserved.

## Primary historical test (WP2502)

- **P3.4** (frozen 2.1; unchanged threshold): after excluding donor_atoms=0 and negative
  Li-charge states, Li Mulliken charge and Li-donor distance remain weak predictors of
  D_orb/Li response: **PASS if |Spearman| < 0.4 for both charge and distance; FAIL if
  |Spearman| >= 0.6 for either; otherwise UNRESOLVED**.  Direction: weak predictor.
- Data: W21 gas D_orb (`gfn2_D_orb_gas_ev`) vs B `w21_li_coordination_layer.csv`
  (`li_mulliken_q`, `li_min_dist_A`); neutral single donors (eligible_neutral_single=1,
  donor_atoms>0, no negative-Li keys).  Primary n=155 (NMA excluded as unresolved
  tautomer; 1.1 strict selection); sensitivity n=156 (literal P3.4 exclusion only);
  water D_orb sensitivity reported.  No threshold change; same-dataset reference errors
  are not used to certify this test.  No label/epsilon used.

## Q1 method information plan (WP2503-2508)

- Same state (neutral singlet), same geometry (GFN2 opt), same environment (gas),
  same observable: GFN2 vs ORCA r2SCAN-3c SP; B3LYP vs ORCA SP; GFN2 vs B3LYP.
- Same method (ORCA r2SCAN-3c) across geometry: SP@GFN2 vs Opt@ORCA (geometry choice).
- Joint method+geometry (GFN2@GFN2 vs ORCA-Opt@ORCA): joint difference only; missing
  crossed cells (GFN2/B3LYP at ORCA geometry) are not computed.
- Tolerances: dipole 0.5 D absolute; polarizability 15% relative; HOMO/LUMO/gap 1.0 eV.
- Decision metrics: Spearman (PASS >=0.8, FAIL <0.6), top-20 overlap (PASS >=18/20,
  FAIL <15/20), pairwise inversion rate (PASS <5%, FAIL >=10%), failure rate
  (PASS <10%, FAIL >=20%).  Combined status: SUPPORTED only if all four pass;
  NOT_SUPPORTED if any fail condition is met; otherwise PARTIAL.  Geometry-choice
  hypotheses use Spearman PASS >=0.9 / FAIL <0.8 with the same other thresholds.
- Pair intervals (WP2505): for every pair, Delta_low and Delta_ref (same molecule pair);
  interval half-widths = tol_i + tol_j (deterministic tolerances, worst-case shared-error
  correlation, not sqrt(2)).  ROBUST_FLIP only if both intervals exclude zero and have
  opposite signs; any interval crossing zero = UNRESOLVED (never counted as a flip).
- Early warning (WP2506-2507): family-held-out 95th-percentile of |low-ref| on training
  families gives bound q_f; pair protected if |Delta_low| > 2 q_f.  Evaluate on pairs
  whose molecules are both in the held-out family; report coverage, recall
  P(warn | inversion), false release P(inversion | protected); 500 molecule-identity
  bootstrap resamples rebuilding pairs; no guarantee from same-batch reference errors.
- Counterexamples (WP2508): (a) W21 neutral single gas vs water free HOMO: opposite
  signs with |Delta|>0.2 eV in both; (b) ORCA SP vs ORCA Opt: opposite signs with both
  gaps above tolerance (dipole 0.5 D; HOMO/LUMO/gap 1.0 eV; polar 15% rel);
  (c) STRICT-48 M state g_min vs g_ensemble: opposite signs with both |Delta|>0.05
  kcal/mol.  Report denominators and selection rule; no cherry-picking.

## Q2 plan (WP2509-2516)

- Matching audit of fixed-geometry gas/medium, uniform field, point-charge
  approximation and real ions; unmatched reaction-field source term, electron count,
  coordination geometry or solvent shell is annotated case by case.
- Same-state level differences, total-energy response, density difference and
  common-origin dipole change are kept distinct; total-energy polarizability is never
  equated with orbital shift.
- Existing finite-field checks: +-field symmetry, step, direction, rotational covariance,
  nonlinearity; only available components are reported.
- No new DEC optimisation/frequency (2.4 r2SCAN vs wB97X; both sides coincide), no
  repeated AN/DME same-input STAB, no C3 conformer search, no B-gap pair calculation
  in this zero-new-job round; resource/cost route table and next-batch information value
  ranking are provided instead.

## New predictions frozen for future independent samples (WP2502)

- P2.5-1: On a new independent neutral solvent set under the same protocol, GFN2 vs
  ORCA r2SCAN-3c SP dipole ordering has Spearman >=0.8.
- P2.5-2: Family-held-out 95% bounds give false release <10% on new families (Q1 proxy).
- P2.5-3: Gas-HOMO vs water-HOMO ordering has >=1% opposite-sign pairs among new neutral
  solvents (environment changes relative order).
- P2.5-4: ORCA SP vs ORCA Opt geometry choice flips >=5% of top-20 pair decisions for
  HOMO or gap.
- P2.5-5: On a new independent donor set, |Spearman(li_mulliken_q, D_orb)|<0.4 and
  |Spearman(li_min_dist_A, D_orb)|<0.4.
- P2.5-6: On a new molecule set, r2SCAN-3c vs wB97X-D4 proxy errors stay within dipole
  0.5 D and gas polarizability 15% relative (proxy is not measurement).
