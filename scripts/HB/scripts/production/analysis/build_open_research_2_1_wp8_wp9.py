#!/usr/bin/env python3
"""OPEN RESEARCH 2.1 WP8/WP9: frozen independent predictions and open questions.

Synthesis only (zero new calculations).  Predictions are prospective and marked
FROZEN_FOR_FUTURE_VALIDATION or NOT_READY; none is claimed as validated.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from pathlib import Path as _ReorgPath

_reorg_sys = sys
_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402

REPO = _paths.REPO_ROOT
OUT8 = REPO / "outputs/physics_completion/open_research_2_1/wp8_20261217"
OUT9 = REPO / "outputs/physics_completion/open_research_2_1/wp9_20261217"
DATE_LABEL = "2026-12-17"


def _write_csv(path: Path, rows: list, fields: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    predictions = [
        {
            "prediction_id": "P2.1A", "source_hypothesis": "H2.1-2/H2.1-3",
            "prediction": ("In an independent W21-like GFN2/ALPB sample, pairs with signed |SNR|<1 and |r_delta|<0.3 "
                           "will have static |rho|>0.8 but gas->water response |rho|<0.5."),
            "physical_baseline": "A high static correlation should imply a high response correlation.",
            "alternative": "Static nonlinearity/state switching, not SNR/residual covariance, controls response.",
            "test_data": "New independent molecules (not W21-246/A23/CORE239), same GFN2/ALPB free HOMO+IP layers.",
            "metric": "Pearson static rho and response rho; signed SNR; r_delta",
            "threshold": "static |rho|>0.8 and response |rho|<0.5; |SNR|<1; |r_delta|<0.3",
            "failure_condition": "response |rho|>=0.7 or static |rho|<0.8 at low SNR.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Pair A in W21 is the discovery counterexample; not an independent confirmation.",
        },
        {
            "prediction_id": "P2.1B", "source_hypothesis": "H2.1-2",
            "prediction": ("In an independent GFN2/ALPB sample, pairs with signed SNR>2 will have response |rho|>0.8 "
                           "(high-high control, like Li D_orb vs D_IP)."),
            "physical_baseline": "Response signal dominates residual change.",
            "alternative": "Method/state-dependent residual dominates even at high SNR.",
            "test_data": "Independent Li-coordination D_orb/D_IP rows (same protocol).",
            "metric": "response Pearson rho; SNR",
            "threshold": "SNR>2 and response |rho|>0.8",
            "failure_condition": "SNR>2 but response |rho|<0.7.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Pair C is discovery; independent Li complexes required.",
        },
        {
            "prediction_id": "P3.1", "source_hypothesis": "H2.1-5",
            "prediction": ("An external +1 point charge at the Li position will produce a smaller HOMO response "
                           "than real LiM+ by at least 1.0 eV (same geometry/medium)."),
            "physical_baseline": "Li-specific electronic/Pauli/charge-transfer contribution beyond pure electrostatics.",
            "alternative": "LiM+ response is purely electrostatic/charge-state; point charge reproduces it within 0.5 eV.",
            "test_data": "Neutral molecule + external point charge +1 vs LiM+ at same geometry; gas and water.",
            "metric": "Delta HOMO response (LiM+ - point charge)",
            "threshold": "|Delta| >= 1.0 eV",
            "failure_condition": "|Delta| < 0.5 eV (electrostatic dominance).",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Requires new calculations; point charge has no electrons/Pauli.",
        },
        {
            "prediction_id": "P3.4", "source_hypothesis": "H2.1-6",
            "prediction": ("After excluding donor_atoms=0 and negative Li-charge states, Li Mulliken charge and "
                           "Li-donor distance remain weak predictors of D_orb/Li response (|Spearman|<0.4)."),
            "physical_baseline": "Local Li charge/distance controls response.",
            "alternative": "After cleaning, local charge/distance become strong (|rho|>=0.6).",
            "test_data": "Independent neutral donor Li complexes (same GFN2 protocol).",
            "metric": "Spearman correlations",
            "threshold": "|rho|<0.4 for both charge and distance",
            "failure_condition": "|rho|>=0.6 for either.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Discovery n=156; salt/ion pairs excluded from primary test.",
        },
        {
            "prediction_id": "P4.1", "source_hypothesis": "H2.1-8",
            "prediction": ("In an independent strict-ensemble set, molecules with large primary offsets will show "
                           "|C_reference_D| > |C_statistical_D| in at least 70% of cases."),
            "physical_baseline": "Historical ensemble lowering is mostly true statistical sampling.",
            "alternative": "Reference-conformer selection dominates the historical D_ens.",
            "test_data": "Independent ensemble molecules with primary vs min vs ensemble labels.",
            "metric": "|C_ref_D| > |C_stat_D| fraction; TMP-type mechanism",
            "threshold": ">=70%",
            "failure_condition": "<50% or statistical dominates.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Discovery 7/12 reference-dominated; 8/12 historical |D_ens|>|C_stat|.",
        },
        {
            "prediction_id": "P4.2", "source_hypothesis": "H2.1-8",
            "prediction": ("True statistical D contributions in the current protocol will remain small: "
                           "|C_statistical_D| < 0.05 eV for at least 75% of independent molecules."),
            "physical_baseline": "Conformational ensembles usually contribute >0.1 eV to redox shifts.",
            "alternative": "Complete conformer search reveals larger statistical contributions.",
            "test_data": "Independent strict ensembles with full conformer coverage.",
            "metric": "|C_statistical_D| distribution",
            "threshold": ">=75% below 0.05 eV",
            "failure_condition": "<50% below 0.05 eV.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Historical max |C_stat| 0.0275 eV; coverage pool_limited in many states.",
        },
        {
            "prediction_id": "P5.1", "source_hypothesis": "H2.1-10",
            "prediction": ("An independent protocol-matched Li-Gibbs sample of >=77 molecules will show "
                           "Pearson r < 0.6 and ratio-of-means > 1.15 (OR-P5 pattern)."),
            "physical_baseline": "OR-P5 point estimates (r=0.382, ratio=1.369) but wide CI.",
            "alternative": "r >= 0.6 or ratio <= 1.15; orbital shift is a sufficient free-energy proxy.",
            "test_data": "Independent neutral molecules with LiM+/LiM2+ Gibbs and HOMO at same protocol.",
            "metric": "Pearson r; ratio-of-means; bootstrap CI",
            "threshold": "r<0.6 AND ratio>1.15",
            "failure_condition": "r>=0.6 OR ratio<=1.15 at the frozen sample.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "Requires new calculations and budget; not executed.",
        },
        {
            "prediction_id": "P6.1", "source_hypothesis": "H2.1-11",
            "prediction": ("Adding diffuse basis + STAB + adiabatic EA on the 22 paired molecules will change "
                           "at least 5/22 EA-sign or legality labels relative to current ORCA values."),
            "physical_baseline": "Current ORCA labels are robust to basis/stability/relaxation.",
            "alternative": "Current labels are method-limited; diffuse/STAB/adiabatic changes them substantially.",
            "test_data": "22 paired molecules; ORCA ma-def2-TZVPP + STAB + anion optimization.",
            "metric": "number of changed EA-sign/legality labels",
            "threshold": ">=5/22",
            "failure_condition": "<3/22 changed.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "No new calculations in 2.1; audit only.",
        },
        {
            "prediction_id": "P7.1", "source_hypothesis": "H2.1-12",
            "prediction": ("In a full AnFreq/ensemble method audit, the DEC|SL C2 pair remains method-sensitive "
                           "with |D(S4)-D(S2)| > 0.2 eV (from frozen-SP current 1.126 eV)."),
            "physical_baseline": "Current frozen-SP method sensitivity is an artifact of vertical SP only.",
            "alternative": "Full ensemble method audit removes the large sensitivity.",
            "test_data": "DEC/SL C2 LiMR ensembles at S2 and S4 with full method audit.",
            "metric": "pair D difference S4-S2",
            "threshold": ">0.2 eV",
            "failure_condition": "<0.05 eV.",
            "status": "FROZEN_FOR_FUTURE_VALIDATION", "frozen_date": DATE_LABEL,
            "notes": "DEC LiMR+ also missing; required before formal validation.",
        },
    ]
    _write_csv(OUT8 / "wp8_prediction_register.csv", predictions,
               list(predictions[0].keys()))
    _write_csv(REPO / "INDEPENDENT_PREDICTION_REGISTER.csv", predictions,
               list(predictions[0].keys()))
    wp8_summary = {
        "schema": "open_research_2_1.wp8.predictions/v1",
        "date": DATE_LABEL,
        "n_predictions": len(predictions),
        "n_frozen": sum(1 for p in predictions if p["status"] == "FROZEN_FOR_FUTURE_VALIDATION"),
        "status": "PROSPECTIVE_FROZEN_NOT_VALIDATED",
        "statement": ("Nine predictions are frozen for future independent validation; none has been validated "
                      "in 2.1. Baselines and alternatives are specified. No new calculations were run."),
        "notes": ["Predictions derived from 2.1 discovery results; not independent confirmations.",
                  "Frozen before future validation data exist."],
    }

    # Internal cross-family robustness (not independent validation)
    import numpy as np
    charge_path = REPO / "outputs/physics_completion/open_research_2_1/wp3_20261217/wp3_charge_state_responses.csv"
    pair_path = REPO / "outputs/physics_completion/open_research_2_1/wp2_20261217/wp2_molecule_responses.csv"
    cross_rows = []
    if charge_path.exists():
        with charge_path.open(encoding="utf-8") as fh:
            charge = list(csv.DictReader(fh))
        charge = [r for r in charge if r["valid_neutral_donor_li"] == "1"]
        from collections import Counter
        fams = Counter(r["family"] for r in charge)
        for fam, count in sorted(fams.items()):
            if count < 5:
                continue
            sub = [r for r in charge if r["family"] == fam]
            cross_rows.append({
                "analysis": "charge_state_by_family", "group": fam, "n": len(sub),
                "neutral_mean": float(np.mean([float(r["neutral_resp"]) for r in sub])),
                "cation_mean": float(np.mean([float(r["cation_resp"]) for r in sub])),
                "li_mean": float(np.mean([float(r["li_resp"]) for r in sub])),
                "metric": "HOMO response gas->water (eV)",
            })
        # non-family charge-state summary
        cross_rows.append({
            "analysis": "charge_state_all_valid", "group": "all", "n": len(charge),
            "neutral_mean": float(np.mean([float(r["neutral_resp"]) for r in charge])),
            "cation_mean": float(np.mean([float(r["cation_resp"]) for r in charge])),
            "li_mean": float(np.mean([float(r["li_resp"]) for r in charge])),
            "metric": "HOMO response gas->water (eV)",
        })
    if pair_path.exists():
        with pair_path.open(encoding="utf-8") as fh:
            pairs = list(csv.DictReader(fh))
        for pid, label in (("A_free_HOMO_IP", "pair_A_leave_one_family_out"),
                           ("C_Li_Dorb_DIP", "pair_C_leave_one_family_out")):
            sub = [r for r in pairs if r["pair_id"] == pid]
            fams = sorted(set(r["family"] for r in sub))
            for drop in fams:
                keep = [r for r in sub if r["family"] != drop]
                if len(keep) < 10:
                    continue
                xg = np.array([float(r["X_g"]) for r in keep])
                yg = np.array([float(r["Y_g"]) for r in keep])
                dx = np.array([float(r["dx"]) for r in keep])
                dy = np.array([float(r["dy"]) for r in keep])
                cross_rows.append({
                    "analysis": label, "group": f"drop:{drop}", "n": len(keep),
                    "neutral_mean": None, "cation_mean": None, "li_mean": None,
                    "metric": f"static={np.corrcoef(xg, yg)[0,1]:.4f}; response={np.corrcoef(dx, dy)[0,1]:.4f}",
                })
    _write_csv(OUT8 / "wp8_cross_family_robustness.csv", cross_rows,
               list(cross_rows[0].keys())) if cross_rows else None
    # summarize
    charge_groups = [r for r in cross_rows if r["analysis"] == "charge_state_by_family"]
    pair_a_groups = [r for r in cross_rows if r["analysis"] == "pair_A_leave_one_family_out"]
    pair_c_groups = [r for r in cross_rows if r["analysis"] == "pair_C_leave_one_family_out"]
    wp8_summary["internal_cross_family_robustness"] = {
        "status": "INTERNAL_ROBUSTNESS_NOT_INDEPENDENT_VALIDATION",
        "n_families_charge_state": len(charge_groups),
        "all_charge_families_cation_and_li_above_neutral": all(
            r["cation_mean"] > r["neutral_mean"] and r["li_mean"] > r["neutral_mean"]
            for r in charge_groups),
        "charge_family_rows": charge_groups,
        "pair_A_leave_one_family_out_range": {
            "n_folds": len(pair_a_groups),
            "static_values": [r["metric"] for r in pair_a_groups],
        },
        "pair_C_leave_one_family_out_range": {
            "n_folds": len(pair_c_groups),
            "static_values": [r["metric"] for r in pair_c_groups],
        },
        "note": ("Leave-one-family-out on W21-246; internal robustness only, not an external "
                 "independent validation. WP8 predictions remain unvalidated."),
    }
    (OUT8 / "wp8_summary.json").write_text(
        json.dumps(wp8_summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    # competing mechanisms matrix
    mechanisms = [
        {"mechanism_id": "M1_charge_state", "mechanism": "Charged-state / electron-state effect (net charge and open/closed shell)",
         "scope": "gas->water HOMO response, W21-246 GFN2", "evidence_for": "neutral -0.058; M+ +4.578; LiM+ +3.388 eV; cation/Li r=0.756",
         "evidence_against": "M+ radical cation vs LiM+ closed shell; net charge not isolated",
         "discriminating_control": "same-electron closed-shell +1 point-charge/Na+ control",
         "current_status": "SUPPORTED_CONDITIONAL", "source_wp": "WP3"},
        {"mechanism_id": "M2_Li_specific", "mechanism": "Li-specific coordination/Pauli/charge transfer beyond net charge",
         "scope": "LiM+ vs charge-matched controls", "evidence_for": "LiM+ differs from M+ (median 0.747x; r=0.756); polarizability subset correlation",
         "evidence_against": "both +1 states large; no same-electron control yet",
         "discriminating_control": "external +1 point charge, Na+, frozen geometry",
         "current_status": "PARTIAL_NOT_IDENTIFIABLE", "source_wp": "WP3"},
        {"mechanism_id": "M3_Born_charge", "mechanism": "Born-type charge stabilization baseline",
         "scope": "IP/charge stabilization, not HOMO", "evidence_for": "dIP -2.262 vs Born q=1 -3.280 eV; ratio 0.690; Spearman 0.935",
         "evidence_against": "Born directly applied to HOMO gives wrong sign/scale; radius proxy",
         "discriminating_control": "radius/basis/continuum calibration; separate orbital response",
         "current_status": "SUPPORTED_FOR_TOTAL_ENERGY_ONLY", "source_wp": "WP3"},
        {"mechanism_id": "M4_polarization", "mechanism": "Molecular polarizability/electronic softness",
         "scope": "Li D_orb/Li response, CORE239 subset", "evidence_for": "Spearman -0.468/-0.626 (n=69)",
         "evidence_against": "subset confounded by family/size; weak in full neutral set",
         "discriminating_control": "matched size/family series; polarizability vs volume control",
         "current_status": "SUPPORTED_WEAK", "source_wp": "WP3"},
        {"mechanism_id": "M5_geometry", "mechanism": "Li-donor distance / coordination geometry",
         "scope": "Li local descriptors", "evidence_for": "distance correlation ~0; donor count -0.32..-0.38",
         "evidence_against": "distance no correlation; donor count likely family/size proxy",
         "discriminating_control": "distance scan at fixed molecule/geometry; denticity series",
         "current_status": "WEAK_NOT_SUPPORTED", "source_wp": "WP3"},
        {"mechanism_id": "M6_family", "mechanism": "Chemical family / structural class",
         "scope": "residual structure across W21/CORE", "evidence_for": "family eta2 0.27-0.68; residual family eta2 0.25-0.27 after li_q+li_dist",
         "evidence_against": "family likely bundles multiple physical variables; not mechanism-specific",
         "discriminating_control": "within-family matched series; family fixed-effects validation",
         "current_status": "SUPPORTED_AS_STRATIFIER", "source_wp": "WP2/WP3"},
        {"mechanism_id": "M7_reference_conformer", "mechanism": "Reference-conformer selection (G_min-G_primary)",
         "scope": "Repo A strict ensemble, 12 molecules", "evidence_for": "7/12 reference-dominated; TMP C_ref_D +0.253 eV vs C_stat -0.0107 eV",
         "evidence_against": "only 12 molecules; pool_limited coverage",
         "discriminating_control": "independent strict ensembles; full conformer search",
         "current_status": "SUPPORTED_CONDITIONAL", "source_wp": "WP4"},
        {"mechanism_id": "M8_statistical_ensemble", "mechanism": "True within-pool statistical ensemble contribution",
         "scope": "Repo A strict ensemble", "evidence_for": "31/48 states |C_stat|<0.01 eV; max 0.0275 eV",
         "evidence_against": "coverage limited; missing conformers could increase C_stat",
         "discriminating_control": "complete conformer search/coverage",
         "current_status": "SUPPORTED_SMALL_BUT_POOL_LIMITED", "source_wp": "WP4"},
        {"mechanism_id": "M9_environment_intercept", "mechanism": "Environment-dependent intercept/mean residual",
         "scope": "Pair A free HOMO/IP", "evidence_for": "b 2.478->0.595; mean IP response -2.25 vs HOMO -0.03 eV",
         "evidence_against": "only gas/water + 3 media; GFN2 level",
         "discriminating_control": "independent media set; ORCA method",
         "current_status": "SUPPORTED_CONDITIONAL", "source_wp": "WP2"},
        {"mechanism_id": "M10_static_nonlinearity", "mechanism": "Static nonlinearity of Y(X)",
         "scope": "Pairs A/B/C", "evidence_for": "Pair B quadratic R2 0.656->0.710; family eta2 0.68",
         "evidence_against": "Pair A linear R2 0.962; no differential rescue",
         "discriminating_control": "out-of-sample nonlinear fit; state-specific model",
         "current_status": "PARTIAL_NOT_MAIN", "source_wp": "WP2"},
        {"mechanism_id": "M11_method_sensitivity", "mechanism": "Method/functional/basis sensitivity",
         "scope": "CORE239, C2, reduction axis", "evidence_for": "S2/S4 h_method 0.18-0.74 eV; DEC|SL flip; ORCA gas legal 0/28; paired kappa 0",
         "evidence_against": "some ordering robust; method audit incomplete",
         "discriminating_control": "full AnFreq method audit; diffuse/STAB",
         "current_status": "STRONG_CONCERN / METHOD_LIMITED", "source_wp": "WP2/WP6/WP7"},
        {"mechanism_id": "M12_invalid_li_states", "mechanism": "Chemically invalid Li states (no donor, negative Li charge)",
         "scope": "W21-246 Li layer", "evidence_for": "60 donor_atoms=0; 2 Li q~-8; distort Pearson",
         "evidence_against": "some non-donor Li-C species may be real organolithium chemistry not target",
         "discriminating_control": "strict donor/charge/geometry QC; exclude or reclassify",
         "current_status": "DATA_QUALITY_CONFIRMED", "source_wp": "WP3"},
        {"mechanism_id": "M13_unknown_nonadditive", "mechanism": "Nonadditive/multibody coupling",
         "scope": "explicit local environment", "evidence_for": "C2 changes IP/EA; no A/B/AB decomposition",
         "evidence_against": "not identifiable from current data",
         "discriminating_control": "1/2/3 coordination or A/B/AB same-reference series",
         "current_status": "NOT_IDENTIFIABLE", "source_wp": "WP7"},
    ]
    _write_csv(OUT9 / "competing_mechanisms_matrix.csv", mechanisms,
               list(mechanisms[0].keys()))
    _write_csv(REPO / "COMPETING_MECHANISMS_MATRIX.csv", mechanisms,
               list(mechanisms[0].keys()))

    open_questions = [
        {"question_id": "Q2.1-1", "question": "Why does cation/LiM+ SOMO shift positive (+4.5/+3.4 eV) while IP shifts negative (-2.26 eV)?",
         "why_important": "Could be orbital relaxation/SMD artifact or real charged-state orbital response; affects interpretation of Li HOMO shifts.",
         "required_data": "ORCA same-set cation/Li HOMO vs total-energy IP; SMD/gas; orbital-resolved analysis",
         "proposed_control": "ORCA 22 paired molecules; compare xTB vs ORCA HOMO/IP shifts",
         "relation": "WP2/WP3", "priority": "P0"},
        {"question_id": "Q2.1-2", "question": "Can Li-specific term be separated from net charge with same-electron, same-charge controls?",
         "why_important": "Central to WP3; historical Li-specific claim is confounded.",
         "required_data": "point-charge/Na+/frozen-geometry controls",
         "proposed_control": "Li+ vs external +1 point charge at same position; Na+; distance scan",
         "relation": "WP3", "priority": "P0"},
        {"question_id": "Q2.1-3", "question": "Is polarizability a genuine control of Li response after family/size matching?",
         "why_important": "Subset negative correlation could be a proxy for size/family.",
         "required_data": "matched-series/within-family polarizability and response",
         "proposed_control": "matched pairs or within-family regression; polarizability vs volume",
         "relation": "WP3", "priority": "P1"},
        {"question_id": "Q2.1-4", "question": "How many W21 Li states are chemically invalid/ target-incompatible?",
         "why_important": "Invalid Li-C/no-donor states distort correlation and training labels.",
         "required_data": "donor atoms, Li charge, bond graph, spin/charge localization",
         "proposed_control": "QC pipeline; compare inclusion/exclusion sensitivity",
         "relation": "WP3/WP6", "priority": "P0"},
        {"question_id": "Q2.1-5", "question": "How much of C_stat is missing because of incomplete conformer search?",
         "why_important": "Most states pool_limited; statistical contribution may be underestimated.",
         "required_data": "complete conformer search on subset",
         "proposed_control": "conformer coverage audit; compare C_stat vs n_eff",
         "relation": "WP4", "priority": "P1"},
        {"question_id": "Q2.1-6", "question": "Does the DEC|SL C2 order survive a full AnFreq/ensemble method audit?",
         "why_important": "Current S2/S4 SP shows sign flip; DEC LiMR+ missing.",
         "required_data": "DEC LiMR+ minimum; S2/S4 full method audit",
         "proposed_control": "optimize DEC LiMR+; run method-axis AnFreq on DEC/SL/DME/DOL",
         "relation": "WP7", "priority": "P0"},
        {"question_id": "Q2.1-7", "question": "Can charged-state HOMO response be linked to liquid ionic conductivity/transport?",
         "why_important": "Q3 bridge; avoid claiming liquid behavior from gas-phase ions.",
         "required_data": "Repo B liquid/transport data; charged-state descriptors",
         "proposed_control": "two-repo held-out test; no target leakage",
         "relation": "Q3/Repo B interface", "priority": "P2"},
        {"question_id": "Q2.1-8", "question": "Does reference-conformer selection propagate into ML labels/uncertainty?",
         "why_important": "D_ens includes reference selection; may bias ML targets and feature attribution.",
         "required_data": "ensemble labels and ML ablations",
         "proposed_control": "compare primary/min/ensemble targets in Repo B; leakage audit",
         "relation": "WP4/Q4", "priority": "P1"},
        {"question_id": "Q2.1-9", "question": "Can a dimensionless response SNR be defined for screening without overfitting?",
         "why_important": "Potential decision metric; currently algebraic and pair-specific.",
         "required_data": "independent pairs, uncertainty propagation",
         "proposed_control": "pre-registered SNR threshold validation",
         "relation": "WP2/WP5", "priority": "P2"},
        {"question_id": "Q2.1-10", "question": "Do explicit first-shell nonadditive effects exist beyond second-shell increments?",
         "why_important": "Determines whether a local-response additive model is valid.",
         "required_data": "A/B/AB or 1/2/3 coordination same-reference series",
         "proposed_control": "minimal explicit cluster series; same protocol",
         "relation": "WP7", "priority": "P1"},
    ]
    _write_csv(OUT9 / "wp9_open_questions.csv", open_questions,
               list(open_questions[0].keys()))
    wp9_summary = {
        "schema": "open_research_2_1.wp9.open_questions/v1",
        "date": DATE_LABEL,
        "n_questions": len(open_questions),
        "new_hypotheses_proposed": [
            "H2.1-15: charged-state orbital response (cation/Li SOMO) is not a solvation free energy and can be positive.",
            "H2.1-16: after family/size control, polarizability may be a negative predictor of Li shift.",
            "H2.1-17: reference-conformer selection is a first-order error source in historical ensemble labels.",
            "H2.1-18: donor-free/negative-Li-charge W21 states are chemically invalid for Li+ coordination and require QC flags.",
            "H2.1-19: the S2/S4 C2 pair-order sensitivity is a method-limited result requiring full AnFreq audit.",
        ],
        "status": "OPEN_EXPLORATION_ONGOING",
        "statement": ("WP9 remains open-ended; the listed questions are new 2.1 questions, not confirmations. "
                      "Priorities reflect scientific value, not compute authorization."),
    }
    (OUT9 / "wp9_summary.json").write_text(
        json.dumps(wp9_summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8", newline="\n")

    print(f"WP8/WP9 OK  predictions={len(predictions)}  mechanisms={len(mechanisms)}  open_questions={len(open_questions)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
