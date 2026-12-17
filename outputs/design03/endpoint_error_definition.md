# Endpoint error definition (DESIGN-03A)

DESIGN-02A perturbs each pure-component permittivity by an independent Gaussian
e ~ N(0, delta^2).  **delta is the standard deviation sigma**, not the MAE and not
a deterministic absolute-error bound.  For a Gaussian:

- MAE = sigma * sqrt(2/pi) = 0.7979 * sigma
- RMSE = sigma

So the reported threshold 'delta = 0.77 for 80% hit (aprotic, Lichtenecker)' means
MAE = 0.61, and 'delta = 1.08 (Looyenga)' means MAE = 0.86.  The empirical
perturbation distribution is Gaussian by construction in DESIGN-02A; real model
residuals are NOT Gaussian (DESIGN-03B tests correlated, biased, relative,
heteroscedastic, heavy-tailed, and residual-resampled errors).
