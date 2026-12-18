# OPEN RESEARCH 2.5 — COUNTEREXAMPLES

Criteria were frozen in `PREREGISTRATION.md` before the scan.  All examples come from existing
2.1–2.4 data; no label was used; full rows are in `COUNTEREXAMPLE_TABLE.csv`.

## 1. Environment response flips a static ordering (gas vs ALPB water)

- Data: W21 neutral single molecules, GFN2/ALPB free HOMO in gas and water; NMA excluded;
  217 molecules / 23436 pairs.
- Criterion: opposite sign of Delta_gas and Delta_water, both |Delta| > 0.2 eV.
- Result: **43 flip pairs** (0.18%).
- Examples (largest min(|Delta_gas|, |Delta_water|)): see table.
- Implication: a static gas-phase ranking cannot be assumed to protect an environmental
  ranking; ALPB 80.4 is a model parameter, not experimental epsilon.  This is a
  model-environment counterexample, not an experimental claim.

## 2. Geometry choice changes judgement (same method r2SCAN-3c, GFN2 vs ORCA geometry)

- Data: CORE239 neutral single (NMA excluded), ORCA SP@GFN2 vs ORCA Opt@ORCA;
  per-property n is in `PROXY_METRICS.csv`; tolerances: dipole 0.5 D, HOMO/LUMO/gap 1.0 eV,
  polarizability 15% relative.
- Criterion: both differences exceed the tolerance sum and have opposite signs.
- Result: G1.dipole: 0/28203; G1.polar: 0/28203; G1.homo: 0/28203; G1.lumo: 0/28203; G1.gap: 0/28203 (flip pairs / all pairs; both gaps exceed tolerance and opposite sign).
  The full rows are in `COUNTEREXAMPLE_TABLE.csv`; denominators are in `RANK_BOUNDARIES.csv` /
  `PROXY_METRICS.csv`.
- Implication: geometry is part of the state; a method-level comparison must fix geometry
  (only the ORCA SP/Opt pair is a clean same-method geometry contrast; GFN2/B3LYP at the ORCA
  geometry are uncomputed crossed cells).

## 3. Conformational ensemble can change the order (2.1 WP4 + current STRICT-48 M check)

- Current scan: STRICT-48 M state, 12 molecules / 66 pairs; g_min vs g_ensemble, temperature
  298.15 K; criterion opposite sign with both |Delta| > 0.05 kcal/mol.
- Result: **0 flip pairs** at this pre-registered criterion.
- Historical pre-specified 2.1 WP4 pair flips (same 12 molecules / 66 pairs):
  primary→ensemble **8/66**, min→ensemble **3/66**; rows in
  `COUNTEREXAMPLE_TABLE.csv` (`ensemble_historical_flip`).
- Implication: conformational/ensemble choice can change pair order (2.1 WP4); the current
  g_min vs g_ensemble order is stable at 0.05 kcal/mol, so the flips live in the
  primary→ensemble / min→ensemble transitions.  12/360 coverage cannot be extrapolated to
  all 360 (3.33%).

## Selection-bias note

These examples are chosen by explicit thresholds on existing data and are not a random
sample; they demonstrate existence, not prevalence in a new population.  The full denominators
are given so that prevalence claims remain testable (P2.5-3, P2.5-4).
