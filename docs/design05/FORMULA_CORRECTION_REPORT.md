# FORMULA CORRECTION REPORT (WP0501/WP0502)

- Date 2026-12-17; branch `design05` from `design04` `f0fde1d`.
- Outputs: `outputs/design05/wp0501/*`, `outputs/design05/wp0502/*`, `scripts/design05/mix_reference.py`, `tests/design05/test_physics_reference.py`.

## 1. Impact map

`outputs/design05/wp0501/HISTORICAL_FORMULA_IMPACT_MAP.csv` has 19 artifact rows (8 critical). It maps:
- `scripts/design03/inverse_error_theory.py` (analytic derivatives + MC mixing with x instead of phi),
- `error_propagation_matrix.py` (x-based MC and F_p), `designability_theory.py` (F_x = dy/dphi), `blind_validation.py` (risk feature only),
- outputs `analytic_sensitivity.csv`, `task_precision_requirements.csv`, `error_propagation_benchmark.csv`,
  `error_propagation_matrix.csv`, `designability_scores.csv`,
- docs DESIGN03B/C/A/D/E/F/G/H and DESIGN03_GATE_STATUS.csv,
- downstream DESIGN-04 audit/error_theory/risk (already corrected).
Historical files and commits were not modified. No historical status changed (`corrected_gate_comparison.csv`, `statuses_changed=0`).

Key corrected quantities from the DESIGN-04 audit and DESIGN-05 recomputation:
- finite-difference mismatch of stored analytic derivatives for Lichtenecker/Looyenga/CM: 100%; corrected phi-aware derivatives: 0%;
- |F_x| changes >20% for 17.7% of 8,685 task-rule rows; delta_max >20% for 9.2%;
- "rule-correct information sufficient" fraction 0.490 -> 0.459;
- Looyenga unreachable/boundary tasks 15.5% (target outside allowed x range);
- corrected error-matrix hit rates: independent Gaussian Lichtenecker/Looyenga 0.449/0.492 (stored x-based 0.514/0.543);
  CRAFT residual 0.321/0.349; M0 0.267/0.284.

Corrected tables (current reference):
- `corrected_task_precision_requirements.csv`: 8,685 rows (1,737 tasks x 5 rules), phi-aware F_x/F_p, delta_max, hit probability, boundary/unreachable flags, merged S1 actual hit where available.
- `corrected_design_results.csv`: 5,211 rows (1,737 tasks x 3 benchmarked rules) with corrected sensitivities and actual outcomes.
- `corrected_gate_comparison.csv`: historical vs corrected evidence; all statuses preserved (D3-G1 PARTIAL, D3-G2 PARTIAL, D3-G3 FAIL, D3-G4 PARTIAL, D3-G5 FAIL, D3-G6 PARTIAL, D3-G7 PASS_RETROSPECTIVE, D3-G8 NOT_ACHIEVED, D3-G9 PASS_PRELIMINARY).

## 2. Numerical/software audit (WP0502)

`mix_reference.py` is an independent implementation (not importing `mix_utils`): phi/dphi/d2phi, 5 rules,
closed-form partials, central finite differences, pure limits, swap symmetry, dense-grid root finder,
nominal vs actual volume fraction with V^E. `tests/design05/test_physics_reference.py` verifies:
- analytic vs finite-difference partials for all 5 rules over 10 random parameter sets (rtol 2e-4, atol 1e-3);
- pure-component limits x=0 and x=1; exchange symmetry y(x;e1,e2)=y(1-x;e2,e1);
- unit conversion and phi derivative; nominal vs actual phi with positive V^E;
- non-monotone synthetic curve with multiple extrema; single root for Looyenga; unreachable target yields no root;
- Fisher identifiability formula Var(Ahat)=sigma^2/s(x)^2 and symmetric-shape midpoint optimality;
- numerical stability at boundaries and finite values.

## 3. Limits

- V^E is not available for the binary dielectric mixtures; actual-volume phi is tested only with synthetic V^E.
  Thus real-data volume fractions remain nominal pure-component ideal-mixing values (phi from measured density where available; declared).
- The impact map is artifact-level; it does not re-run every historical plotting script.
- Corrected analyses are delivered in design05 outputs; historical conclusions are not retroactively rewritten.
