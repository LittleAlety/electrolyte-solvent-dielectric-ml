#!/usr/bin/env python
"""DESIGN-06.1 erratum docs, impact matrix, gate reassessment and D7 input lock."""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/design06_1"; DOC = ROOT / "docs/design06_1"; DOC.mkdir(parents=True, exist_ok=True)
D6 = ROOT / "outputs/design06"


def sha(p, content=False):
    b = Path(p).read_bytes()
    if content and str(p).endswith(".gz"):
        b = gzip.decompress(b)
    return hashlib.sha256(b).hexdigest()


def jload(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def main():
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    snap = jload(OUT / "snapshot_checks.json")["snapshot"]
    wmain = pd.read_csv(OUT / "weights/main_weight_comparison.csv")
    hand = jload(OUT / "weights/weights_audit.json")["hand"]
    inf = jload(OUT / "metrics/main_contrast_corrected.json")
    oldm = inf["old_saved_main_contrast"]
    cm = inf["corrected_main_contrast"]
    sec = pd.read_csv(OUT / "metrics/secondary_contrasts_corrected.csv")
    inner = pd.read_csv(OUT / "metrics/M47_vs_inner_selected_baseline_corrected.csv")
    old_inner = pd.read_csv(D6 / "metrics/M47_vs_inner_selected_baseline.csv")
    m50 = pd.read_csv(OUT / "decision/M50_by_tol.csv")
    dec = jload(OUT / "decision/decision_audit.json")
    prop = pd.read_csv(OUT / "propagation_matrix.csv")
    wsumm = jload(OUT / "weights/weights_audit.json")["main"]
    # old vs new weight values from CSV
    wrow = {r["mode"]: r for r in wmain.to_dict("records")}
    old_w = wrow["old"]; cor_w = wrow["correct"]
    # rows for impact matrix
    imp = [
        {"artifact": "task_weights (D06 metrics.py)", "affected": "yes", "old_value": f"sum w={wsumm['old_sum_w']:.4f}; max w={old_w['max_w']:.4f}; unique w={int(old_w['unique_w'])}",
         "new_value": f"sum w={cor_w['sum_w']:.4f}; max w={cor_w['max_w']:.4f}; unique w={int(cor_w['unique_w'])}",
         "difference_source": "old n_doi=curves per DOI (not D), n_pair=curves per pair, extra T-per-pair factor; not normalized", "conclusion_change": "weight-affecting metrics changed; hierarchy itself unchanged",
         "evidence": "outputs/design06_1/weights/main_weight_comparison.csv", "residual_uncertainty": "weights depend on evaluated sample; primary formula fixed before D7"},
        {"artifact": "main contrast M47 vs RK1 b=1", "affected": "yes", "old_value": f"R={oldm['relative_reduction']:.6f}; CI95=[{oldm['ci95'][0]:.3f},{oldm['ci95'][1]:.3f}]; tail={oldm['p_one_sided']:.4f}; weighted RMSE {old_w['rmse_M47']:.4f}/{old_w['rmse_RK1']:.4f}",
         "new_value": f"R={cm['point']['R']:.6f}; D={cm['point']['D']:.6f}; CI_R=[{cm['ciR95'][0]:.3f},{cm['ciR95'][1]:.3f}]; tail={cm['bootstrap_tail_fraction_R_le_0']:.4f}; RMSE {cm['point']['rmse_new']:.4f}/{cm['point']['rmse_base']:.4f}",
         "difference_source": "buggy old task_weights; plus old bootstrap merged on float w (no row loss on this sample) and old CI crossed zero", "conclusion_change": f"old: not proven better (CI crosses 0); corrected: 95% CI R entirely <0; M47 still FAIL (R<0.10); practical criterion unchanged",
         "evidence": "outputs/design06_1/metrics/main_contrast_corrected.json", "residual_uncertainty": "conditional on fixed OOF predictions; no retraining variance; CI upper -0.0035 near zero but delete-one R all negative [-0.787,-0.338]; not a calibrated H0 test"},
        {"artifact": "secondary contrasts (18 baselines, Holm)", "affected": "yes", "old_value": "old R/CI/tail/Holm from buggy weights",
         "new_value": "corrected R/D/CI/tail; 6 baselines with R<0 and tail>0.88; 11 baselines R>0; Holm tail (descriptive) preserves ordering",
         "difference_source": "buggy task_weights in metrics.secondary loop", "conclusion_change": "no baseline ranking reversal vs M47 direction; formal Holm tail is descriptive, not calibrated p",
         "evidence": "outputs/design06_1/metrics/secondary_contrasts_corrected.csv", "residual_uncertainty": "bootstrap tail proportions are not H0 p-values; multiple comparisons"},
        {"artifact": "inner-selected baseline outer contrast", "affected": "yes (outer), inner choices no",
         "old_value": f"old choices M13/M09/M13/M09/M13; old mean R={-0.867 if False else np.mean([r['relative_reduction'] for r in pd.read_csv(D6/'metrics/M47_vs_inner_selected_baseline.csv').to_dict('records')]):.3f}",
         "new_value": f"revised choices unchanged; mean R={inner.R.mean():.3f}; fold R={[round(x,3) for x in inner.R]}",
         "difference_source": "outer contrast used buggy weights; inner selection metric was already nested MSE; averaged RMSE over inner folds would flip choices (caught and rejected: keep MSE aggregation before sqrt)",
         "conclusion_change": "D6-G2 FAIL retained; M47 worse in 4/5 folds",
         "evidence": "outputs/design06_1/metrics/M47_vs_inner_selected_baseline_corrected.csv; outputs/design06_1/revised_inner.log", "residual_uncertainty": "inner folds = 3; small fold-level clusters (7-8)"},
        {"artifact": "M50 policy fixed-b1 success", "affected": "yes (reporting denominator)", "old_value": "fixed_b1 M13 all_hit=0.6572 (mixed tol 1.0 and 0.5, n=2208)",
         "new_value": "primary tol=1.0: fixed_b1 0.7364, sequential 0.7754, cost/hit 1.359 vs 1.590; tol=0.5: 0.5779 vs 0.6123, cost/hit 1.730 vs 2.478",
         "difference_source": "M50 merged tol=1.0 and tol=0.5 without filtering primary tolerance; equal n average", "conclusion_change": "D6-G5 FAIL retained; sequential improves hit ~+4pp but cost/hit worse; primary tolerance must be reported separately",
         "evidence": "outputs/design06_1/decision/M50_by_tol.csv", "residual_uncertainty": "M50 policy thresholds uncalibrated; M13-only policy; two tolerances"},
        {"artifact": "D05/D6 shape benchmark values", "affected": "no (explained difference)", "old_value": "D05 stored RK1 0.337127, RK3 0.115113; D6 audit independent 0.336068, 0.115168",
         "new_value": "recompute: measured-phi old-style %s; ideal-phi %s" % (snap["legacy_shape_phi_reconciliation"], ""),
         "difference_source": "D05 used measured mixture phi_a; D6 audit used ideal pure-volume phi; not zero difference", "conclusion_change": "no gate change; D6 'reproduced' is approximate and phi-convention dependent; D7 T1 uses explicit phi definition and λ=0 uses φ base",
         "evidence": "outputs/design06_1/snapshot_checks.json", "residual_uncertainty": "phi measurement uncertainty; old grid extrapolates 168 curves/355 points"},
        {"artifact": "leaderboard hier_metric", "affected": "no", "old_value": "same", "new_value": "explicit correct weights reproduce old leaderboard to 1.8e-15",
         "difference_source": "none; hier_metric already used nested curve->pair->DOI groupby", "conclusion_change": "none", "evidence": "outputs/design06_1/metrics/leaderboard_weight_recheck.csv", "residual_uncertainty": "none"},
        {"artifact": "inverse grid/continuous, calibration, inverse bootstrap, M49, seed stability", "affected": "no", "old_value": "unweighted task outcomes", "new_value": "re-audited: choose_cal order 0.5/0.25/0.75; dynamic grid shrinks; continuous no extrapolation; M50 tolerance mix fixed only in reporting",
         "difference_source": "no task_weights used", "conclusion_change": "D6-G6/G7 retrospective PASS and calibration FAIL/PARTIAL unchanged", "evidence": "outputs/design06_1/decision/decision_audit.json", "residual_uncertainty": "grid upper bound falls with b; M47/M09/M13 decision metrics differ; no blind DOI"},
        {"artifact": "M49 stacking", "affected": "no", "old_value": "RMSE 0.735", "new_value": "same; strict nested OOF verified by code audit (inner folds within outer training; unweighted nnls; base models fixed-form/M16 amplitude inner-train)",
         "difference_source": "no task_weights", "conclusion_change": "M49 separate strategy remains best separate b=1; still dominated by M09/M13", "evidence": "outputs/design06/metrics/M49_stacking_weights.csv; scripts/design06/stacking.py", "residual_uncertainty": "not seed-stability; inner folds 3; base set fixed"},
    ]
    pd.DataFrame(imp).to_csv(OUT / "impact_matrix_full.csv", index=False)
    pd.DataFrame(imp)[["artifact", "affected", "old_value", "new_value", "difference_source", "conclusion_change", "evidence"]].to_csv(
        DOC / "IMPACT_MATRIX.csv", index=False)
    # gates
    gates = [
        {"gate": "D6-G0", "old_status": "PASS", "revised_status": "PASS_RETAINED_WITH_ERRATUM",
         "old_evidence": "D05-EXT recomputed; shape 'reproduced'", "revised_evidence": "external 0/4->2/4 and 2.44->0.80 exact; shape difference 0.3371/0.1151 vs 0.3361/0.1152 traced to measured-vs-ideal phi; not zero difference",
         "conclusion_change": "retained; audit statement corrected; frozen files untouched", "residual_uncertainty": "phi source convention; legacy grid extrapolation 168 curves/355 points"},
        {"gate": "D6-G1", "old_status": "FAIL", "revised_status": "FAIL_CONFIRMED",
         "old_evidence": "R=-0.5527, CI [-3.816,0.246], tail 0.8875; RMSE 1.299 vs 0.851", "revised_evidence": "R=-0.5259, D=+0.4476, CI_R [-1.558,-0.0035], CI_D [+0.0031,+0.9022], tail 0.9759; n=4323; 36 clusters",
         "conclusion_change": "FAIL retained; old CI crossed zero (only not proven better); corrected CI entirely below zero (conditional evidence M47 worse); criterion R>=0.10 lower>0 clearly fails",
         "residual_uncertainty": "conditional fixed-OOF component bootstrap; no retraining variance; upper CI near zero but delete-one all negative; no calibrated p-value"},
        {"gate": "D6-G2", "old_status": "FAIL", "revised_status": "FAIL_CONFIRMED",
         "old_evidence": "old mean R=-0.867, choices M13/M09", "revised_evidence": f"choices unchanged M13/M09; corrected mean R={inner.R.mean():.3f}; folds {[round(x,3) for x in inner.R]}",
         "conclusion_change": "FAIL retained; effect estimate changed", "residual_uncertainty": "3 inner folds, 7-8 component clusters per outer fold"},
        {"gate": "D6-G3", "old_status": "PARTIAL", "revised_status": "PARTIAL_RETAINED",
         "old_evidence": "b=1 calibration slope fails; M13 b=2 passes", "revised_evidence": "unchanged (inverse calibration does not use task_weights)",
         "conclusion_change": "none", "residual_uncertainty": "probability NOT_CALIBRATED at primary b=1"},
        {"gate": "D6-G4", "old_status": "PARTIAL", "revised_status": "PARTIAL_RETAINED",
         "old_evidence": "accept .84/hit .90 b=1, uncalibrated", "revised_evidence": "unchanged", "conclusion_change": "none", "residual_uncertainty": "uncalibrated"},
        {"gate": "D6-G5", "old_status": "FAIL", "revised_status": "FAIL_CONFIRMED",
         "old_evidence": "M50 fixed b1 0.657 vs sequential 0.694; cost/hit 1.522 vs 1.982 (mixed tolerance)", "revised_evidence": "primary tol 1.0: fixed b1 0.7364 vs sequential 0.7754; cost/hit 1.359 vs 1.590; tol 0.5: 0.5779 vs 0.6123; cost/hit 1.730 vs 2.478",
         "conclusion_change": "FAIL retained; mixed-tolerance reporting corrected; no cost/hit gain", "residual_uncertainty": "M13-only policy, uncalibrated threshold"},
        {"gate": "D6-G6", "old_status": "PASS", "revised_status": "PASS_RETAINED_RETROSPECTIVE",
         "old_evidence": "M47 grid b1 acceptance .840, accepted hit .903", "revised_evidence": "unchanged; grid shrink audited: dynamic oracle .831/.813/.779 for b=1/2/3; common-grid oracle .779 constant; M47 b1 common-grid all-success .724 vs dynamic .758",
         "conclusion_change": "PASS retained as retrospective; mechanical grid shrink identified; not blind/prospective; not transplanted to M09/M13",
         "residual_uncertainty": "dynamic vs common vs continuous grid; no new DOI"},
        {"gate": "D6-G7", "old_status": "PASS", "revised_status": "PASS_RETAINED_RETROSPECTIVE",
         "old_evidence": "M47 continuous b1 acceptance .944, accepted hit .895", "revised_evidence": "unchanged; 614/19872 rows not evaluable (NO_EXTRAPOLATION), accepted out-of-range=0; held-out PCHIP excludes calibration points",
         "conclusion_change": "PASS retained as retrospective; no extrapolation/calibration leakage found", "residual_uncertainty": "3.1% non-evaluable; no blind DOI"},
        {"gate": "D6-G8", "old_status": "NOT_TESTED", "revised_status": "NOT_TESTED_RETAINED",
         "old_evidence": "no untouched DOI", "revised_evidence": "no new source found; not renamed blind", "conclusion_change": "none", "residual_uncertainty": "requires new untouched data"},
        {"gate": "D6-G9", "old_status": "NOT_TESTED", "revised_status": "NOT_TESTED_RETAINED",
         "old_evidence": "no prospective experiment", "revised_evidence": "none", "conclusion_change": "none", "residual_uncertainty": "requires prospective experiment"},
        {"gate": "D6-G10", "old_status": "PASS", "revised_status": "PASS_RETAINED",
         "old_evidence": "identifiability diagnostics M19-M24", "revised_evidence": "unchanged; M20 PSD rank deficient b<=2; noisy b=3", "conclusion_change": "none", "residual_uncertainty": "mechanism non-identifiability"},
        {"gate": "D6-G11", "old_status": "PASS", "revised_status": "PASS_RETAINED_WITH_ERRATUM",
         "old_evidence": "tests/hashes", "revised_evidence": "D6.1 tests added; old artifact hashes verified; D6 predictions not overwritten",
         "conclusion_change": "pass retained; erratum added", "residual_uncertainty": "historical full suite not all rerun"},
    ]
    pd.DataFrame(gates).to_csv(DOC / "GATE_REASSESSMENT.csv", index=False)
    # D7 input lock
    lock_files = [
        "outputs/design06/data/curves.csv", "outputs/design06/data/points.csv.gz",
        "outputs/design06/data/main_tasks.csv.gz", "outputs/design06/folds/main_folds.csv",
        "outputs/design06/folds/secondary_folds.json", "outputs/design06/metrics/leaderboard.csv",
        "outputs/design06/design/inverse_grid_replay.csv.gz",
        "outputs/design06/design/inverse_continuous_replay.csv.gz",
        "outputs/design06/metrics/calibration_inverse.csv",
        "outputs/design06/predictions/M09.csv.gz", "outputs/design06/predictions/M13.csv.gz",
        "outputs/design06/predictions/M47.csv.gz", "outputs/design06/predictions/M02.csv.gz",
        "outputs/design06/predictions/M04.csv.gz", "outputs/design06/predictions/M16.csv.gz",
        "outputs/design06/predictions/M49.csv.gz",
        "outputs/design06_1/metrics/main_contrast_corrected.json",
        "outputs/design06_1/metrics/secondary_contrasts_corrected.csv",
        "outputs/design06_1/metrics/cluster_level_results.csv",
        "outputs/design06_1/weights/main_weight_comparison.csv",
        "configs/design06/models.yaml", "configs/design06/gates.yaml",
        "docs/design06_1/ERRATUM.md", "docs/design06_1/IMPACT_MATRIX.csv",
    ]
    lock = {"schema": "design07.input_lock/v1", "created_utc": now,
            "base_design06_commit": "252127265d6cd6ac5df6bac5f4e78e8e49752a39",
            "note": "D7 inputs locked after D06.1 correction; original D6 frozen files unchanged; all D01-D06 data are retrospective development/stress only",
            "files": [{"path": p, "sha256_bytes": sha(ROOT / p), "sha256_content": sha(ROOT / p, content=True)} for p in lock_files if (ROOT / p).exists()]}
    (OUT / "D7_INPUT_LOCK.json").write_text(json.dumps(lock, indent=2, ensure_ascii=False), encoding="utf-8")
    # docs
    erratum = f"""# DESIGN-06.1 ERRATUM — independent statistical correction of DESIGN-06

- Date: {now}; branch `design06.1` from D6 `252127265d6cd6ac5df6bac5f4e78e8e49752a39`; worktree `electrolyte_design06_1`; original D6 frozen files untouched; old gates and revised gates are shown side by side (`GATE_REASSESSMENT.csv`). No new model fitting was done for this correction.

## A01 Snapshot

- Verified: {snap['n_curves']} curves / {snap['n_pairs']} pairs / {snap['n_dois']} DOIs / {snap['n_components']} graph components / {snap['n_points']} points; main b=1 tasks {snap['main_tasks_b1']}; inverse tasks 1,104 per model/budget/tolerance.
- Main vs secondary: main 37 DOIs / 124 pairs; LODO has {snap['secondary_LODO_folds']} folds (excluded single-curve DOIs: {snap['LODO_excluded_single_curve_dois']}); leave-pair {snap['secondary_leave_pair_folds']} folds (excluded {snap['leave_pair_excluded_single_curve_pairs']} single-curve pairs).
- Modifications traced: raw rows dev/test/external {snap['raw_splits']}; bad endpoints/V=0; curves with <4 interior=0; duplicate curve-x=0 after DESIGN-06 grouping (raw duplicate DOI-pair-T-x rows recorded in snapshot_checks.json); x is mole fraction of A in canonical pair order; T in K; no duplicate curve per (DOI,pair,T) in assembled curves (same curve_id rows were aggregated).
- Legacy shape difference: old stored RK1 0.337127 / RK3 0.115113 use **measured** mixture phi_a; D6 audit's "independent replication" 0.336068 / 0.115168 used **ideal pure-volume** phi. Recompute both conventions: `{snap['legacy_shape_phi_reconciliation']}` — difference is phi convention, not rounding; old gate unchanged.

## A02/A03 Weights

- Correct weights: `w_i = 1/[D * P(d) * C(d,p) * n(d,p,c)]`, validated by explicit implementation and independent nested groupby; sums to 1. Old `task_weights`: `n_doi` was curves per DOI (not D), `n_pair` was curves per pair, multiplied by T-per-pair and n per curve; old sum of weights on main task = **{wsumm['old_sum_w']:.4f}**, max weight {old_w['max_w']:.4f}, unique weights {int(old_w['unique_w'])} vs correct sum **{cor_w['sum_w']:.4f}**, max {cor_w['max_w']:.4f}, unique {int(cor_w['unique_w'])}.
- Synthetic A03 hand example: correct/nested MSE = 5.75 exactly (RMSE 2.3979), DOI sums 0.5/0.5, pair sums A 0.25/0.25, B 0.5; old MSE 4.8571, old weight sum 0.5833, DOI sums 0.333/0.25 (not normalized, imbalanced). Edge cases (shuffle, duplicate T sensitivity, replicated points, empty, single DOI, zero errors, duplicate key rejected, missing tasks) in `outputs/design06_1/weights/synthetic_counterexamples.csv`; old merge on float `w` had no row loss on current sample (4323=4323) but is a latent join-key risk; new merge uses identity keys with one-to-one assertion.

## A04/A05 Direction & inference

- Define R = 1 − RMSE_new/RMSE_base (positive beneficial); D = RMSE_new − RMSE_base (negative beneficial). New M47 vs RK1 base:
  - R = **{cm['point']['R']:.6f}**, D = **{cm['point']['D']:.6f}**; RMSE {cm['point']['rmse_new']:.4f} vs {cm['point']['rmse_base']:.4f}.
  - 95% component-bootstrap CI (10,000 fixed seed draws, shared across models): R **[ {cm['ciR95'][0]:.4f}, {cm['ciR95'][1]:.4f} ]**; D **[ {cm['ciD95'][0]:.4f}, {cm['ciD95'][1]:.4f} ]**; bootstrap tail fraction R<=0 **{cm['bootstrap_tail_fraction_R_le_0']:.4f}** (not a calibrated H0 p-value).
  - Old buggy weights: R −0.5527, CI [−3.816, 0.246], tail 0.8875 (exact old 2000 reproduction: R −0.552729, CI [−3.81594, 0.24597], tail 0.8875). Decomposition: old weights distorted RMSE (old weighted 1.5594/1.0043 vs correct 1.2989/0.8512); old CI crossed zero → old text could only say "not proven better"; corrected CI lies entirely below zero → conditional evidence M47 is worse than RK1 (not just "not proven better"). Practical D6-G1 criterion (R≥0.10, lower>0) still FAILS; do not claim equivalence.
  - Conditional vs retraining: fixed OOF predictions conditional on the fitted DESIGN-06 folds/models; no retraining variance is included. Cluster sizes min/median/max {cm['cluster_sizes']}; max component weight {cm['max_component_weight']:.4f}; effective clusters {cm['effective_clusters_weight']:.2f}; delete-one R range [{cm['delete_one_R_min']:.3f}, {cm['delete_one_R_max']:.3f}]; extreme clusters recorded in `decision_audit.json`.
  - Revised inference rule: "improvement ≥10% with 95% CI lower>0" (or lower>0.10 if claiming confident ≥10%); intervals crossing zero = not proven better, not significant worse/equivalence. Old wording "CI upper<0" for a positive relative improvement was internally inconsistent; preserved in D6 docs and flagged.
- Secondary contrasts: corrected all 18; shared draw matrix; Holm on bootstrap tail proportions is descriptive only (`secondary_contrasts_corrected.csv`). Inner selection choices unchanged (M13/M09) because inner metric was already nested MSE; averaging fold RMSEs would have flipped choices, so MSE aggregation before sqrt is retained; fixed-choice outer contrasts recomputed with corrected weights (mean R {inner.R.mean():.3f}; folds {[round(x,3) for x in inner.R]}).
- Propagation matrix in `outputs/design06_1/propagation_matrix.csv`: leaderboard `hier_metric` unchanged (explicit weights reproduce to 1.8e-15); per-DOI, inverse, calibration, inverse bootstrap, M49, sec stability unaffected; main/secondary/inner-outer and M50 reporting changed. M49 strict nested OOF audited: inner folds within outer training, unweighted NNLS, base models fixed/M16 amplitude inner-train; M43/M44 random sources identified (tree prior seed, GP44 sample seed), M49 deterministic; seed stability for M43/M44 not rerun here (recorded limitation; M36–M40 3-seed stability already exists).

## A07 Decision audit

- `choose_cal` order 0.5→0.25→0.75; b=2 calibration is asymmetric (0.5,0.25); b=3 adds 0.75. Dynamic candidate grid shrinks with b: mean grid size {dec['choose_cal']['grid_size_by_budget']}; oracle upper bound M47 {[(k, round(v['oracle'],3), round(v['grid_size'],2)) for k,v in dec['choose_cal']['oracle_upper_bound_by_budget_M47'].items()]}.
- **Common unmeasured grid** (fixed validation points excluding union of all design calibration points): oracle common hit **0.779** constant across b; M09 all-success b1/b2/b3 0.726/0.736/0.734; M13 0.703/0.747/0.763; M47 0.724/0.724/0.724 (b=1..3); see `common_grid_summary.csv`. Historical dynamic-grid oracle decline (0.831/0.813/0.779) is therefore partly mechanical grid shrink, not model degradation.
- **Continuous/independent validation grid**: PCHIP on held-out measured points excluding calibration; 614/19,872 rows NOT_EVALUABLE (NO_EXTRAPOLATION); accepted out-of-range = 0; no extrapolation; held-out range support per row; calibration-point exclusion verified by construction (spot check 300 accepted rows; full code audit). No calibration point enters design fit; PCHIP is evaluation oracle only.
- **M50 mixed tolerance**: M50 merged tol=1.0 and tol=0.5 rows (n=2208); fixed b1 M13 0.6572 is the equal-n average of primary-tol 0.7364 and tol0.5 0.5779. Primary tol 1.0: fixed b1 0.7364, sequential 0.7754 (+3.9 pp), cost/hit 1.359 vs 1.590 (worse +17%); tol0.5: 0.5779 vs 0.6123, cost/hit 1.730 vs 2.478. D6-G5 FAIL retained; primary tolerance must be reported separately.
- M47 gate results are **not** transplanted to M09/M13: model-specific decision metrics in `decision_audit.json`; M09/M16 are at least as good as M47 in grid replay; M13 best at b=2/3 continuous; M47 b=1 conditional claims limited.

## A08 Residual uncertainty and release

- Frozen D6 files were not rewritten; all new files under `outputs/design06_1/` and `docs/design06_1/`. `D7_INPUT_LOCK.json` locks D7 inputs (hashes).
- Residual uncertainty: component bootstrap conditional on fixed OOF predictions; no retraining; 36 clusters; CI upper for R is close to zero (−0.0035) though delete-one all negative; bootstrap tail is not a calibrated p-value; no new DOI/prospective data; M43/M44 seed stability not rerun here; M50 uses M13-only uncalibrated rule.
- Files: `source_manifest.csv`, `prediction_inventory.csv`, `snapshot_checks.json`, `weights/*`, `metrics/*`, `decision/*`, `propagation_matrix.csv`, `D7_INPUT_LOCK.json`, `docs/design06_1/{{ERRATUM.md,IMPACT_MATRIX.csv,GATE_REASSESSMENT.csv,REPRODUCIBILITY.md}}`.
"""
    (DOC / "ERRATUM.md").write_text(erratum, encoding="utf-8")
    repro = f"""# DESIGN-06.1 REPRODUCIBILITY

- Branch `design06.1` from `design06` `252127265d6cd6ac5df6bac5f4e78e8e49752a39`; worktree `E:/Claude Code/电解质ML/electrolyte_design06_1`; original D6 frozen files untouched (`docs/design06/SHA256SUMS.txt` and D6 manifest verified).
- Environment: main repo `.venv/Scripts/python.exe` (Python 3.12.14, numpy/pandas/scipy/scikit-learn); CPU only; no HPC.

## Commands

```
python scripts/design06_1/audit.py          # A01-A07 tables, 28 s
python scripts/design06_1/common_grid.py    # A07 common-grid replay, 94 s
python scripts/design06_1/revised_inner.py  # A06 re-selection + fixed-choice outer contrast, 83 s
python scripts/design06_1/report.py         # erratum/impact/gates/lock
python -m pytest tests/design06_1 -q
```
- `audit.py` uses independent weight implementations in `scripts/design06_1/weights.py`; exact old 2000-draw reproduction matches saved D6 `main_contrast.json` (R −0.552729, CI [−3.81594, 0.24597], tail 0.8875).
- Corrected 10,000-draw bootstrap: fixed seed 20261218; shared component draw matrix across models; repeated clusters kept by index-matrix multiplicity (no groupby collapse); delete-one and cluster sizes reported.
- No old freeze script run; no D6 output overwritten; D7 input lock in `outputs/design06_1/D7_INPUT_LOCK.json`.
- Tests: `tests/design06_1` covers weight identities, synthetic hand case 5.75, old-bug discrepancy/unbalanced example, direction R/D, shared bootstrap/RNG, duplicate-key rejection, empty/single-cluster, M50 tolerance mix, continuous no-extrapolation, frozen-file immutability and end-to-end outputs/docs. (Test counts reported in delivery.)
"""
    (DOC / "REPRODUCIBILITY.md").write_text(repro, encoding="utf-8")
    print("design06_1 report written")


if __name__ == "__main__":
    main()
