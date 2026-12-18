# DESIGN-08 THEOREMS AND ASSUMPTIONS

1. **Feasible set**: h_low=max_i[z_i-r_i-L|x-m_i|], h_high=min_i[z_i+r_i+L|x-m_i|], F=F0+q h; compatible iff h_low<=h_high (dense check in (supervisor)); empty set -> ASSUMPTION_CONFLICT, never enlarge L silently.
2. **Midpoint geometry**: sup_{[0,1]} q(x)|x-1/2|=1/(12√3), x*=(3±√3)/6. For exact midpoint, h±=±L(x-1/2) share endpoints/midpoint; minimax max absolute error radius L/(12√3). This is classical Lipschitz interpolation geometry, not new; positivity/monotonicity/reachability can invalidate witness legality and must be verified.
3. **R(m)**: max_x q(x)[L|x-m|+delta/q(m)] bounds the midpoint-estimator error; midpoint is minimax on symmetric domain with uniform noise (numeric and optimization check in metrics/THEORY_CHECKS.csv); target restriction/nonuniform noise/endpoint uncertainty can move optimum.
4. **Decision quantifiers**: fixed x,t,tau: all feasible curves hit -> GUARANTEED_HIT; all miss -> GUARANTEED_MISS; legal hit/miss witnesses -> AMBIGUOUS; crossing envelope without double witness -> UNRESOLVED; empty -> CONFLICT; no upper bound -> UNBOUNDED. min_x sup_F and sup_F min_x are not interchangeable; ranking LP uses sign-pattern enumeration and HiGHS.
5. **Noise**: deterministic delta bounds separate from standard deviation; endpoint/volume uncertainty propagated as conservative box (no independence claim).
6. **Limits**: no new theorem claimed for classical interpolation; no empirical L from finite noisy curves; H801 uses empirical calibration only and exchangeability is not guaranteed.
