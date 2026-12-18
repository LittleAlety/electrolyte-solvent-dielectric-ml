#!/usr/bin/env python
"""Generate README.md / result_summary.json / evidence.csv / limitations.md for each
DESIGN-05 work package (WP0501-WP0524), reusing structured result files."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
OUT = ROOT / "outputs/design05"

META = {
 "wp0501": ("Historical formula-error impact tracking and corrected tables",
            "Trace every DESIGN-03 file/figure/conclusion/gate affected by the x/phi derivative error; produce corrected precision/design/gate tables without modifying historical files.",
            "outputs/design04/audit/*; outputs/design04/error_theory/corrected_*; outputs/design01/*",
            ["HISTORICAL_FORMULA_IMPACT_MAP.csv", "corrected_task_precision_requirements.csv",
             "corrected_design_results.csv", "corrected_gate_comparison.csv"],
            "19 impact rows (8 critical); 8,685 corrected precision rows; 5,211 corrected design rows; 0 historical statuses changed.",
            "Impact map is based on code/output audit; corrected tables supersede DESIGN-03 formulas only in design05, historical artifacts untouched."),
 "wp0502": ("Numerical and software audit of mixing rules",
            "Independent reference implementation + finite-difference, limits, symmetry, units, phi, non-monotone/multi-root, unreachable/boundary and excess-volume checks.",
            "scripts/design05/mix_reference.py; tests/design05",
            ["reference_selfcheck.json"],
            "Independent reference module exists; tests cover derivatives, pure limits, exchange symmetry, multiple roots, boundary/unreachable and nominal vs actual phi with V^E.",
            "V^E data for mixture volume are not available; actual-volume phi tested only synthetically."),
 "wp0503": ("Unified property database",
            "Recover static permittivity, refractive index, density, viscosity, H^E, V^E, activity, phase/melting/boiling, T/P; distinguish measured/parsed/predicted/simulated and count unique pairs/DOIs.",
            "local 165 ThermoML XMLs; data/dielectric_v04.csv; data/viscosity_v02.csv; data/density_v01.csv; design01-04 derived tables",
            ["unified_property_catalog.csv", "thermoml_rows_selected.csv.gz", "dielectric_mixture_binary_rows.csv"],
            "43,758 parsed rows / 165 XML files; 40,289 selected rows; binary dielectric 4,183 rows / 47 zero-freq DOIs; H^E 412, V^E 130, activity 234, RI 2,482+704 binary rows.",
            "Curated mixture tables lack H^E/V^E/activity/refractive index; parsed ThermoML values need unit/basis conversion; gas/ionic/water rows flagged."),
 "wp0504": ("External independent validation manifests",
            "Freeze development/calibration/external manifests and audit DOI overlap before new model fitting; never call the historical test set a fresh confirmation set.",
            "design01 dev/test/new; local 165-XML parsed dielectric rows",
            ["external_test_manifest.csv", "development_and_calibration_manifest.csv", "overlap_audit.json", "external_curves.csv"],
            "13 external systems (5 pairs, 2 DOI; 124 points) from unused DOIs; 0 DOI overlap with historical dev/test/new; calibration uses 4 historical holdout DOIs (not fresh).",
            "External endpoints partly come from pure other-DOI data at nearest T (temperature offset recorded); volume/mass-fraction conversions use pure density/MW; small n."),
 "wp0505": ("Amplitude-shape decomposition",
            "E=eps_mix-F_ref; try A*s(x) with fixed symmetric, RK, low-rank, family-shared, independent shapes; compare quality and same-budget identifiability.",
            "dev 149 curves; test 205 curves; external 12 curves; outputs/design05/wp0505/*",
            ["amplitude_shape_benchmark.csv", "shape_vs_rk_contrasts.csv", "shape_vs_classical_contrasts.csv"],
            "Reference rule on dev = vol_linear; dev SVD mode1 explains 97.7% variance; K=3 test R2=0.998. Same-budget: shape_global worse than RK1 (+123% RMSE at 1pt) and RK3 (+7.7% at 3pt), CIs exclude 0. D5-G1 PARTIAL (low-dim yes, same-budget improvement no).",
            "Shape basis is fitted on dev and compared to RK with the same number of calibration points; interpolation on a 19-point grid smooths curves; external endpoint provenance mixed."),
 "wp0506": ("Effective information dimension",
            "SVD/fPCA low-rank curve analysis with independent test/external verification; evaluate reconstruction rather than training variance only.",
            "outputs/design05/wp0505/result_summary.json; wp0506/*",
            ["effective_dimension.csv", "svd_variance.csv"],
            "Dev K1 97.7%; test reconstruction with dev K=3 R2 vs mean 0.9985; external 0.844; effective rank <=3.",
            "Centered variance vs zero-baseline variance differ; grid interpolation artefacts; external n=12."),
 "wp0507": ("Single-point measurement identifiability",
            "Under E=A s(x) + noise, Var(Ahat)=sigma^2/s(x_m)^2; extend to multi-parameter, heteroscedastic, endpoint-error and model/shape uncertainty; compare midpoint/fixed grid/D-optimal/target-loss.",
            "outputs/design05/wp0517/*; wp0507/*",
            ["single_point_scan.csv", "midpoint_vs_optimal.csv", "multipoint_design.csv", "identifiability_profiles.csv"],
            "Dev s1 argmax x=0.35 vs midpoint 0.5: midpoint test mean RMSE 0.7525 vs opt 0.7766, delta +0.024 CI [0.001,0.054] -> midpoint equivalent/better; D5-G2 PASS_NEGATIVE_EQUIVALENT. 3-point D-opt [0.15,0.5,0.85] mean RMSE 0.0987 vs fixed 0.1239 (test; exploratory, no CI).",
            "Fisher formula is standard, not claimed original; shape uncertainty and noise estimated from single-point model; heteroscedastic/multi-property cost only approximated."),
 "wp0508": ("Non-ideal response classification",
            "Classify positive/negative/sign-change, single/multi-extremum, near-ideal/weak/moderate/strong and temperature-induced changes with physical labels.",
            "outputs/design05/wp0508/response_classification.csv",
            ["response_classification.csv", "class_by_stratum_sign.csv", "class_by_stratum_strength.csv"],
            "Counts by split/stratum/sign; classification relative to vol_linear reference; amplitude relative to endpoint contrast.",
            "Classification thresholds are operational; not a first-principles taxonomy; temperature-induced changes limited to multi-T systems."),
 "wp0509": ("Low-cost molecular-pair descriptors",
            "HBD/HBA match, dipole/polarizability, size, charge/ESP proxies, flexibility, contact capability; all generated without target mixture epsilon.",
            "RDKit descriptors/Gasteiger charges; Repo-A union360 GFN2/ORCA descriptors",
            ["pair_descriptors.csv", "pair_model_dataset.csv"],
            "Pair descriptor table for 366 curve rows; GFN2 dipole coverage 84/366, polarizability 52/366, legal-Li 236/366; coverage-limited.",
            "ESP/H-bond geometry are RDKit/Gasteiger proxies, not QM surface potentials; descriptor missingness large; zero-shot amplitude prediction fails (see WP0517)."),
 "wp0510": ("Molecular-pair xTB pilot",
            "6 systems x AA/AB/BB x 2 rigid orientations; RDKit ETKDG/MMFF geometries; GFN2-xTB single points on HPC; interaction energy = dimer - monomers.",
            "outputs/design05/wp0510/*; HPC job 5180807/5180839",
            ["xtb_interaction_results.csv", "xtb_interaction_summary.csv", "xtb_job_manifest.csv"],
            "6 systems, 60 xTB single points completed (ORCA7/xTB6.7.1/HPC available); rigid orientation pilot has strained/repulsive artifacts; AB vs A1 correlation -0.977 driven by a geometry outlier, not interpretable.",
            "No geometry optimisation, BSSE/counterpoise, solvation or conformational average; single dimer is not liquid-average structure; pilot only; DFT/trimer not done."),
 "wp0511": ("DFT validation of selected molecular pairs",
            "r2SCAN-3c DFT for 6-8 systems including interaction energy, H-bond, induced dipole, polarizability change, charge transfer and method uncertainty.",
            "ORCA7 on HPC available; no DFT job run",
            [],
            "NOT_RUN: xTB pilot found severe rigid-geometry artifacts; no converged DFT dimers/uncertainty; deliberately not fabricated.",
            "Time/budget priority; geometry/protocol would need optimisation and reference-state audit before DFT production."),
 "wp0512": ("Many-body non-additivity (trimers)",
            "AAB/ABB trimer non-additive energy and induced-dipole non-additivity with matched geometry/reference; compare to method error; NOT_IDENTIFIABLE if method error dominates.",
            "requires WP0511 geometries; not run",
            [],
            "NOT_RUN after dimer pilot; NOT_IDENTIFIABLE (no reliable dimer reference).",
            "No trimers; cannot interpret small clusters as macroscopic epsilon."),
 "wp0513": ("Excess thermodynamics database",
            "Recover H^E, V^E, G^E/activity, phase equilibrium; match to dielectric by identity/T/P/composition with explicit match tiers.",
            "outputs/design05/wp0513/*; parsed ThermoML",
            ["excess_thermo_database_summary.csv", "neutral_binary_thermo_summary.csv", "thermo_dielectric_matches.csv"],
            "H^E 412 rows/2 DOI/12 pairs; V^E 130/1 DOI/2 pairs; activity 234/2 DOI/3 pairs; RI 2,219 neutral rows; exact DOI/pair/T excess matches to dielectric: 0; B-tier H^E 2; RI exact 41.",
            "No same-condition H^E/V^E/activity matched to binary dielectric; V^E one high-T DOI only."),
 "wp0514": ("Thermodynamics-assisted dielectric models B0-B7",
            "Compare classical, M5, M6/M7, pair descriptors, excess thermo, amplitude-shape, joint and single-point models under information budgets.",
            "design04 nonideal/model benchmark; wp0505; wp0513",
            ["model_comparison_B0_B7.csv"],
            "B0/B1/B2/B5/B7 available from prior/current analyses; B4/B6 NOT_IDENTIFIABLE (0 exact thermo matches); B3 pair descriptors no gain; D5-G4 = NOT_IDENTIFIABLE.",
            "Cannot test thermo gain at same DOI/pair/T; mixing different-T thermodynamics would be invalid."),
 "wp0515": ("Viscosity and excess activation free energy",
            "Compare log-linear, G-N, Eyring-type and ML viscosity models; define excess activation free energy with unified V_m/T; test link to dielectric non-ideality.",
            "design04 viscosity benchmark; joint_property_dataset; outputs/design05/wp0515/*",
            ["viscosity_model_benchmark.csv", "excess_activation_vs_dielectric_correlation.csv"],
            "Matched Tier A/B 24 systems; held-out log-MAE GBM 0.068 / RF 0.074 / Arrhenius 0.166; excess activation correlation overall 0.108 CI [-0.17,0.89], stratum-centered -0.142 CI [-0.30,0.76] -> H506 NOT_SUPPORTED; only 3 DOI clusters.",
            "Viscosity data limited to 3 test DOIs; Eyring excess uses ideal V_m (no matched H^E/V^E); H403/H506 NOT_SUPPORTED/NOT_IDENTIFIABLE."),
 "wp0516": ("Temperature transfer",
            "Epsilon amplitude T dependence, viscosity Arrhenius activation, shape vs amplitude T dependence; separate same-system T interpolation from new-system extrapolation.",
            "outputs/design05/wp0516/*; WP0509 pair_model_dataset; design04 joint data",
            ["amplitude_temperature_transfer_3T.csv", "epsilon_amplitude_T_slopes.csv", "viscosity_activation_T.csv"],
            "181 held-out multi-T curve cases: same-system interpolation MAE 0.262 vs new-system global T model 7.43; epsilon amplitude T slopes and viscosity Ea/ R for multi-T pairs.",
            "2-T pairs cannot support per-system slope; data temperature distribution biased; external curves have only 3 T."),
 "wp0517": ("Cross-scale information-level ablation",
            "L0 structure, L1 static electronic, L2 polarization, L3 legal local coordination, L4 pair interactions, L5 thermodynamics (not identifiable), L6 single measurement, L7 converged liquid simulation (blocked); common systems/folds/models.",
            "outputs/design05/wp0517/*; outputs/design05/wp0509/*",
            ["cross_scale_mixture_benchmark.csv", "cross_scale_contrasts.csv"],
            "Amplitude A1 test Ridge R2: L0 -0.036, L1 -0.208, L2 -0.524, L3 -0.420, L4 -1.169; L4 vs L0 MAE +8.00 CI [4.05,11.60]; pair descriptors worsen zero-shot amplitude. L5/L7 blocked; L6 midpoint adequate.",
            "Descriptor coverage low; dev/test distribution shift; no positive descriptor gain, consistent with DESIGN-04 D4-G5 FAIL."),
 "wp0518": ("Distribution shift and probability calibration",
            "Decompose prior/covariate/conditional shift; compare raw, Platt, isotonic, stratified, prior-reweight, domain-weighted Platt, weighted conformal and distribution-robust intervals using dev/calibration only.",
            "outputs/design05/wp0518/*",
            ["calibration_methods.csv", "shift_decomposition.json", "weighted_conformal.csv"],
            "dev fail rate 0.144 vs test 0.443; domain classifier AUC 0.785; raw Brier 0.205, Platt 0.203 ECE 0.199; isotonic Brier 0.184 ECE 0.153; weighted Platt worse (Brier 0.297); no method meets Brier<=0.20 & ECE<=0.10 & slope; weighted conformal under-covers 0.50/0.57 at nominal 0.9/0.8; worst-DOI quantile over-covers with huge width.",
            "No test labels used for calibration/weights; transductive domain weights use test features; prior shift not estimable without target labels; weighted conformal only on amplitude proxy; calibration fails."),
 "wp0519": ("Information insufficiency and abstention decision states",
            "Explicit states INFORMATION_SUFFICIENT, ADDITIONAL_MEASUREMENT_REQUIRED, MODEL_OUT_OF_DOMAIN, TARGET_UNREACHABLE, INSUFFICIENT_INFORMATION; report coverage and reliability.",
            "outputs/design05/wp0519/*; design04 task_uncertainty",
            ["task_states.csv", "state_summary.csv", "threshold_sweep.csv"],
            "Budget 0: 43.3% INFORMATION_SUFFICIENT but hit 0.645; budget 1: 74.6% sufficient hit 0.934 (passes 50% coverage/90% hit); budget 3: 74.6% hit 1.000; TARGET_UNREACHABLE 15.5%; OOD 9.8%.",
            "State thresholds fixed (p_hit>=0.8); p_hit calibration fails at budget 0; OOD definition simple (water/T range); D5-G6 PARTIAL (abstention at budget>=1 passes, calibration fails)."),
 "wp0520": ("Experiment-assisted multiproperty design program",
            "Extend design program with measurement budget/cost, EVSI for epsilon/viscosity measurement site, calibrated-probability flag, explicit states, recommended next measurement, AD and rejection reason.",
            "scripts/design05/design05_design.py; outputs/design05/wp0520/demo_assisted.json",
            ["demo_assisted.json"],
            "CLI/API runs; returns raw probability with NOT_CALIBRATED flag, EVSI-ranked next measurement (property/x/cost), states; demo aprotic matched system INFORMATION_SUFFICIENT with EIV ~2.3e-6; no arbitrary weighted score.",
            "Probability calibration not met (reported NOT_CALIBRATED); EVSI uses Gaussian linearized amplitude model; no prospective experimental validation."),
 "wp0521": ("Polarizable MD technical recovery",
            "Audit OpenMM/GROMACS/Tinker/AMOEBA/Drude, parameter tools, licenses, HPC; validate one neutral pure liquid only if criteria met; do not substitute unvalidated force fields.",
            "outputs/design05/wp0521/md_feasibility_audit.json; HPC/software probes",
            ["md_feasibility_audit.json"],
            "BLOCKED_ENVIRONMENT_INCOMPLETE: OpenMM 8.6.1 local, AM1-BCC unavailable, no polarizable/AMOEBA/Drude FF, prior fixed-charge MD dielectric gate failed; GROMACS 2025/ORCA7/xTB6.7.1 available on HPC but no polarizable parameters.",
            "No MD run; no dielectric/viscosity/density/mechanism claim; unblock requires AM1-BCC or polarizable FF and convergence budget."),
 "wp0522": ("New frozen candidate predictions",
            "Preserve DESIGN-04 frozen candidates; freeze a new pool (external new-DOI protic 4; internal aprotic low-risk 3; protic exp-assisted 2; strong challenge 1) before validation, with model version, intervals, measurement plan and decision rule.",
            "docs/design05/FROZEN_PREDICTIONS.csv; outputs/design05/predictions/FROZEN_PREDICTIONS.csv",
            ["FROZEN_PREDICTIONS.csv"],
            "10 new candidates (4 external new-DOI + 6 internal); probability calibration NOT_CALIBRATED; measurement plan for 1-point RK1; freeze file written before validation.",
            "External endpoints mixed provenance; internal candidates retrospective; no prospective experiment."),
 "wp0523": ("Independent validation of frozen candidates (0 vs 1 point)",
            "Score frozen candidates on new external DOI curves and historical matched systems; compare 0-point vs 1-point experiment-assisted design; report evidence grade.",
            "docs/design05/INDEPENDENT_VALIDATION_RESULTS.csv",
            ["validation_results.csv"],
            "External new DOI (4 candidates): 0-pt hit 0.00, 1-pt hit 0.50; mean |eps error| 2.44 -> 0.80. Internal (6): 0-pt hit_both 0.50, 1-pt 0.667. D5-G8 PASS; D5-G9 PARTIAL (new external evidence, not prospective).",
            "Retrospective/new-external not prospective; small n; external has no viscosity constraint; 1-point validation uses measured midpoint (experiment-assisted forecast, not zero-measurement)."),
 "wp0524": ("Theory integration, competing theories and final synthesis",
            "Integrate T1/T2/T3, explicit counterexamples, applicability domains, falsifiable predictions, literature novelty audit; separate engineering vs scientific acceptance.",
            "all outputs/design05; docs/design05/*",
            ["DESIGN05_COMPLETION_REPORT.md", "DESIGN05_NEGATIVE_RESULTS.md", "NOVELTY_AND_COMPETING_THEORIES.md"],
            "T1 PARTIAL (low-dim true, shape not better than same-budget RK); T2 FAIL/NOT_IDENTIFIABLE (pair descriptors/xTB pilot no transferable gain; thermo not matched; MD blocked); T3 PARTIAL (single-point midpoint adequate; calibration fails; abstention passes at budget>=1 only). D5-G0..G11 as in gate table.",
            "Theory chain not unified; no prospective experiment; no polarizable MD; pair calculations pilot only."),
}

LIMITS = {
 "wp0501": "Historical files untouched; corrected tables live in design05; impact map is artifact-level not line-by-line.",
 "wp0502": "Actual mixture volume phi tested only synthetically because V^E data are absent for the relevant mixtures; reference implementation validated numerically.",
 "wp0503": "ThermoML 165 XMLs are a local subset (not the full 2020 archive); property units/basis need conversion; curated tables lack H^E/V^E/activity/RI.",
 "wp0504": "External systems small (13), alcohol+toluene dominated; endpoints partly from other-DOI pure data; composition conversions from volume/mass fraction add uncertainty; not prospective.",
 "wp0505": "Same-budget RK is a strong baseline; amplitude-shape does not beat it; interpolation grid and shape-basis construction are modeling choices.",
 "wp0506": "Low-dimensionality may reflect smooth curves and limited composition range; n=12 external; variance metric sensitive to mean/zero choice.",
 "wp0507": "Fisher formula standard; noise/model-error priors crude; heteroscedastic/multi-property cost only partially tested; optimal x depends on shape estimate.",
 "wp0508": "Thresholds are operational; classification not a first-principles taxonomy; multi-T systems limited.",
 "wp0509": "Descriptor coverage and proxies limited; zero-shot amplitude prediction fails; ESP/H-bond geometry not QM-derived.",
 "wp0510": "Rigid random orientations produce strained contacts; no optimisation, BSSE, solvation or ensemble average; correlation not interpretable.",
 "wp0511": "DFT not run; ORCA/HPC availability confirmed but no converged DFT interaction energies.",
 "wp0512": "Trimers not run; NOT_IDENTIFIABLE without reliable dimer geometry/reference.",
 "wp0513": "No same DOI/pair/T H^E/V^E/activity matches; RI matches are auxiliary only; match tiers must not be mixed.",
 "wp0514": "B4/B6 not identifiable; comparison across models uses different information budgets and datasets; no new fit for B3/B4.",
 "wp0515": "Only 3 DOI clusters; excess activation uses ideal V_m; H403/H506 not supported; viscosity data 24 systems.",
 "wp0516": "Temperature sampling biased; 2-T pairs cannot support per-system slopes; new-system T extrapolation poor.",
 "wp0517": "Descriptor missingness and dev/test distribution shift; L5/L7 blocked; L1/L2 split operational.",
 "wp0518": "Domain weights are transductive (test features only); no test labels used; no method meets calibration criteria; weighted conformal under-covers; worst-cluster intervals very wide.",
 "wp0519": "State thresholds fixed; budget-0 p_hit poorly calibrated; OOD rule simple; coverage/reliability tradeoff not a substitute for calibration.",
 "wp0520": "Probability NOT_CALIBRATED; EVSI Gaussian linearized amplitude model; no prospective validation; binary neutral mixtures only.",
 "wp0521": "No MD run; blockers tested, not assumed; polarizable FF/charge generation absent.",
 "wp0522": "10 new candidates; external endpoints mixed provenance; not prospective; internal candidates retrospective.",
 "wp0523": "Small n; external only epsilon; 1-point validation uses measured midpoint; evidence grade 3/5.",
 "wp0524": "Theory chain not unified; literature audit targeted not systematic; no prospective experiment; pair/MD computations incomplete.",
}


def main():
    for wp, (title, task, inputs, outputs, keyres, lim) in META.items():
        d = OUT / wp; d.mkdir(parents=True, exist_ok=True)
        summary_path = d / "result_summary.json"
        if summary_path.exists():
            try:
                existing = json.loads(summary_path.read_text(encoding="utf-8"))
            except Exception:
                existing = {}
        else:
            existing = {}
        base = existing.get("structured_result") if isinstance(existing.get("structured_result"), dict) else existing
        summary = dict(base) if isinstance(base, dict) else {}
        summary.update({
            "wp": wp, "title": title,
            "status": summary.get("status", existing.get("status", "completed")),
            "key_result": keyres,
            "generated_utc": "2026-12-17",
        })
        summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
        files = sorted(p.name for p in d.iterdir() if p.is_file())
        (d / "README.md").write_text(
            f"# {wp.upper()} — {title}\n\n"
            f"## Task\n{task}\n\n## Inputs\n{inputs}\n\n## Run\n"
            "All results are produced by deterministic scripts under `scripts/design05/` "
            "(see docs/design05/DESIGN05_REPRODUCIBILITY.md).\n\n"
            f"## Outputs in this directory\n" + "\n".join(f"- `{f}`" for f in files) +
            f"\n\n## Key result\n{keyres}\n\n## Required files\n"
            "README.md, result_summary.json, evidence.csv, limitations.md (all present).\n",
            encoding="utf-8")
        (d / "limitations.md").write_text(
            f"# {wp.upper()} limitations / negative results\n\n{lim}\n\n"
            "Historical negative results (D3-G3/G5, D4-G0/G2/G3/G5/G8, historical G2/G5/G6) remain preserved.\n",
            encoding="utf-8")
        ev = pd.DataFrame([
            {"wp": wp, "claim": keyres, "source_type": "derived_result",
             "evidence_uri": f"outputs/design05/{wp}/result_summary.json", "value": "see result_summary.json",
             "note": "deterministic script output"},
            {"wp": wp, "claim": "inputs/scripts provenance", "source_type": "repository_input",
             "evidence_uri": inputs, "value": "frozen repository inputs", "note": "read-only historical files"},
        ])
        ev.to_csv(d / "evidence.csv", index=False)
    print("wp artifacts written for", len(META), "work packages")


if __name__ == "__main__":
    main()
