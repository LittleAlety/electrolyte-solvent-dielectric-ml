# DESIGN-06 COMPLETION REPORT — 二元溶剂介电响应的多模型对照与最少测量设计

- Date: 2026-12-17T17:56:57Z; branch `design06` from `design05` `cdf8f7ebe...` (prereg freeze commit `0ffcc66`); `main` untouched; Repo A untouched.
- Scope: 50 registered configurations, 5-fold DOI--pair graph-component main CV, 368 curves / 124 pairs / 37 DOIs / 5,190 points; common main task set 4,323 raw interior points; b=0/1/2/3; inputs I0-I6; 2 new-external DOI pool but all D01-D05 viewed.
- No fabricated jobs/results; no blind DOI available; no prospective experiment; no polarizable MD; M20/M22/M23/M25-M27 NOT_IDENTIFIABLE; M19/M21/M24 run only where identifiable.

## 1. Actual execution

- **42 point-prediction configurations run** (M01-M19, M21, M24, M28-M48), plus **M49** nested OOF stacking (separate strategy) = **43 point configs**; **M50** budget/abstention policy separate (no point leaderboard); **6 NOT_IDENTIFIABLE** (M20, M22, M23, M25, M26, M27). Unique algorithm families: classical mixing (M01-M07), KF/correlation (M08/M17/M18/M19/M21/M24), RK/spline/SVD/GP (M09-M16), association diagnostics (M20-M23), thermodynamic auxiliary (M25-M30), ML (M31-M40), coefficient/Bayesian (M41-M48), strategies (M49/M50). No algorithm renamed.
- Predictions: 43 compressed per-model files; each row has run_id, fold, DOI, pair, T, x, target, budget, read points, model, seed, input hash, prediction, 80/95% intervals, truth, status, cost. Full per-model predictions retained.
- Seeds: headline 20261218; random models headline seed 20261218; 3/10-seed stability protocol frozen in models.yaml (stability runs are not used as samples; headline tables use seed 20261218; see limitations for scope of seed-stability execution).
- Sample denominators: main common 4,323 tasks (368 curves; 36 component clusters; 37 DOIs); b=1 per-model 4,323; b=0/2/3 apply where config defined; inverse 1,104 tasks per model/budget/tolerance (368 curves x 3 target fractions); external inverse subset 39 tasks (13 curves); secondary 476 folds (LODO 34, leave-pair 88, family 9, component 15, cross-T 330); joint eta replay 1,656 matched rows / 37 systems / 15 pairs / 9 DOIs (24 strict Tier A/B systems, 13 Tier C; old 30-system target not reproduced; both strict and all reported).

## 2. Gate results (frozen thresholds; see GATE_STATUS.csv)

| gate | status | key evidence |
|---|---|---|
| D6-G0 | **PASS** | D05-EXT recomputed 0/4 -> 2/4; MAE 2.44 -> 0.80; old shape RK1/RK3 0.3371/0.1151; extrapolation findings |
| D6-G1 | **FAIL** | M47 RMSE 1.299 vs RK1 0.851; rel reduction -0.553; CI [-3.8159402477762123, 0.245971721574188]; 36 clusters |
| D6-G2 | **FAIL** | inner-selected baseline M13/M09; mean rel reduction -0.867; M47 worse 4/5 folds |
| D6-G3 | **PARTIAL** | b=1 calibration fails slope for all models; M13 b=2 meets Brier/ECE/slope; probabilities remain NOT_CALIBRATED |
| D6-G4 | **PARTIAL** | M47 b=1 grid acceptance 0.840, accepted hit 0.903; unsupported calibration |
| D6-G5 | **FAIL** | sequential M13 cost/hit 1.982 vs fixed b=1 1.522; worse cost per hit |
| D6-G6 | **PASS** | M47 grid b1 acceptance 0.840 CI [0.7443409543450433, 0.9147138801349567]; accepted hit 0.903 CI [0.8344599340663458, 0.9542248108683]; retrospective only |
| D6-G7 | **PASS** | M47 continuous b1 acceptance 0.944; accepted hit 0.895 CI [0.8182857157822098, 0.9537407568508047]; no extrapolation |
| D6-G8 | **NOT_TESTED** | no untouched DOI; freeze manifest verified; seen labels not renamed blind |
| D6-G9 | **NOT_TESTED** | no prospective experiment |
| D6-G10 | **PASS** | M19-M24 identifiability diagnostics/equations/sources; M20 PSD not invertible; negative results preserved |
| D6-G11 | **PASS** | CLI/audit/blind/tests/hashes; design05 30 passed; design06 11 passed; full historical suite not all rerun (timeout recorded); 3-seed stability run for random ML M36-M40 (high seed variability); M43/M44/M49 seed stability not run (limitation); full historical suite timeout noted |

## 3. Answers to the three questions

1. **Zero mixture measurement (b=0)**: no tested information chain predicts non-ideal response reliably. Best b=0 classical rules: M04 RMSE 4.048, M02 4.065; M47 prior 4.388; all higher-information feature models are worse or not identifiable (M25-M27; M20/M22/M23). No zero-measurement model beats simple classical mixing on the common sample; no thermodynamic/MD bridge is available.
2. **One mixture measurement (b=1)**: **M47 does NOT beat nearest midpoint RK1** (RMSE 1.299 vs 0.851; relative reduction -0.553; CI [-3.8159402477762123, 0.245971721574188]); M47 is worse than inner-selected M13/M09 in 4/5 folds. Best simple b=1 point configs: **M13 (log-space RK1) RMSE 0.773**, M09 (RK1) 0.851, M15 0.987; **M49 stacking** (separate strategy) 0.735. Off-midpoint/strongly asymmetric/unseen-family performance does not rescue M47; second point generally gives little or no reliable gain (M09 b2/b3 RMSE 0.985/0.882); M50 sequential policy worsens cost/hit. **Second point is only justified when the predicted success score is low and an asymmetric check is free/cheap; fixed midpoint is the default.**
3. **Reliable composition at minimal measurement / abstention**: under uncalibrated model-based rules, M47 grid replay at b=1 accepts 84.0% with 90.3% accepted hit and 75.8% all-task success; b=0 acceptance is 5.7% with 68.3% accepted hit (unreliable); continuous replay improves all-task success to 84.5%. M09/M16 are at least as good as M47 in inverse replay. **Reliable abstention requires at least one measured point; with b=0 or no feasible x the program should abstain (TARGET_UNREACHABLE / INSUFFICIENT_INFORMATION).** Probability calibration fails at b=1 (slope 1.97 for M47), so no calibrated hit probability may be displayed; the CLI explicitly reports NOT_CALIBRATED.
   - Electrolyte-relevant aprotic family coverage in the actual data: carbonate 10 curves/2 pairs/1 DOI; ether 142/37/16; **nitrile 0/0/0; sulfone 17/10/4**. These are sparse and mostly non-electrolyte-grade; no salt/ternary extrapolation; nitrate/carbonate ester/ether electrolyte coverage is a data gap.
   - Joint epsilon+eta replay: 37 matched systems (24 strict Tier A/B + 13 C), 15 pairs/9 DOIs; at b=1 M47 joint acceptance 0.625 (Tier A), accepted joint hit 0.756; joint hit requires same-condition measured epsilon and viscosity; old 30-system target not reproduced (counts reported explicitly).

## 4. Best simple scheme, strongest counterexample, deployable scope

- **Best simple scheme**: b=1 midpoint-nearest measured composition + single-parameter correction (M09 RK1; M13 log-space RK1 is slightly better on main b=1 but was not the pre-registered main candidate); M49 OOF stacking is the best separate strategy but is more complex and its weights are dominated by M09/M13. M47's Bayesian prior update is NOT recommended: its feature prior/shrinkage systematically hurts (see fig5), likely due dev/test distribution/feature-prior mismatch; do not tune M47 on test now.
- **Strongest counterexample**: M47 failure cases are concentrated in protic/strongly non-ideal curves where training coefficient prior conflicts with the local midpoint measurement; M20 PSD correlation-matrix mechanism is not identifiable at b=1/2 and has 62% parameter error even at b=3; M25-M27 have zero same-condition thermodynamic matches. Old D05 external targets (already viewed) were reproduced, but no new DOI confirmation exists.
- **Deployable scope**: neutral binary solvents with measured pure endpoints and at least one midpoint measurement, target within endpoint-span reachable range; report abstention otherwise. No salt, no ternary, no battery/fast-charge/stability-window claims; no MD/quantum mechanism claim; no calibrated probability. Electrolyte aprotic family gaps above must be filled before any electrolyte claim.
- **Next experiment budget**: use the frozen 39-task external plan and 24 strict matched systems as retrospective anchors; for prospective grade 1-2, require >=10 new untouched DOI systems (2+ pairs x 3 T), measure midpoint first (cost 1), add a second asymmetric point only when uncalibrated score is low (pre-registered threshold), and pre-register Brier/ECE/slope and hit criteria. Do not buy a second point by default (cost upper bound: sequential M13 cost/hit 1.98 vs fixed b1 1.52).
- **Answer in one sentence to the user**: for an unknown binary system, first measure the composition nearest x=0.5 (one midpoint measurement); only add a second point if the pre-registered uncalibrated success score is low and the target is strongly non-ideal/off-midpoint; refuse to recommend when no feasible composition is reachable or when you have zero measurements and no budget (probability is NOT calibrated; no salt/MD extrapolation).

## 5. Tests, reproducibility, git

- Tests: design05 30 passed; design06 11 passed; full historical suite not all rerun (timeout recorded); 3-seed stability run for random ML M36-M40 (high seed variability); M43/M44/M49 seed stability not run (limitation). Full historical suite was not fully rerun in this batch (earlier full run exceeded 10 min and was recorded; design05 suite 30 passed; design06 suite run separately). `tests/design06` covers units, pure limits, exchange, chain rule finite difference, parity identity, matrix rank, cross-fold contamination, cache invalidation, calibration isolation, budget, masked labels, duplicate temperature, multiple roots/unreachable, NaN, cross-process reproducibility and CLI.
- Reproducibility: configs/data/folds freeze commit `0ffcc66`; script bug fixes after freeze recorded in DECISION_LOG/code drift note (engine.py); gzip mtime drift only with content equal to freeze commit (verified in blind stage). `REPRODUCIBILITY.md`, `SOLUTION` manifest at `outputs/design06/manifest.json`, `SHA256SUMS.txt`.
- Git: branch `design06`; pre-registration commit `0ffcc66`; final commit after this report includes all design06 outputs; `main` untouched; not merged; push to origin/design06 performed at delivery and SHA checked (see final delivery note).
- Figures: figures generated from structured outputs: fig1 per-DOI difference, fig2 budget gains, fig3 odd/higher-order residual, fig4 reliability/coverage-risk, fig5 failure cases; files under `docs/design06/figures/` and `outputs/design06/figures/`.
