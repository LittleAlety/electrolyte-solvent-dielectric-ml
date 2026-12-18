"""B770-B779 v7.7 contracts.

Each assertion encodes a scientific constraint that v7.7's claims depend on. They
would fail if the corresponding discipline were violated -- several already caught
real errors during this round (see the script comments under scripts/b770..b773).

  * every quarantined historical salt is quarantined for a stated, measured reason
  * the three-way chemical classification is not collapsed (proton transfer is
    never auto-called an error)
  * the bond-change scope really is intra-fragment (fragment explosion), not
    inter-fragment proton chemistry
  * the 5 neutral-fragment encodings are LIQUID_STATE_UNKNOWN, not errors
  * B772 packages have LF joblists and sane interionic separations
  * B773 shows the historical dipole is NOT the corrected dipole, and the
    18.106 figure is explicitly retracted
  * B771 does not claim captured records it did not capture
"""

from __future__ import annotations

import csv
import io
import json
import math
from pathlib import Path

import pytest

REPO_ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
B770 = REPO_ROOT / "outputs" / "b770_geometry_remediation"
B771 = REPO_ROOT / "outputs" / "b771_independent_data"
B773 = REPO_ROOT / "outputs" / "b773_corrected_transfer"
B761 = REPO_ROOT / "outputs" / "b761_ionic_representation"


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        return []
    header = text.splitlines()[0] if text.splitlines() else ""
    delim = ";" if header.count(";") > header.count(",") else ","
    return list(csv.DictReader(io.StringIO(text, newline=""), delimiter=delim))


def load_json(path: Path):
    if not path.exists():
        return None
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            return json.loads(raw.decode(enc))
        except Exception:
            continue
    return None


def num(v):
    try:
        f = float(v)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


# --------------------------------------------------- B770 chemical integrity
def test_all_27_salts_are_accounted_for():
    reg = load_csv(B770 / "ionic_identity_registry.csv")
    integ = load_csv(B770 / "chemical_integrity_audit.csv")
    prot = load_csv(B770 / "proton_transfer_registry.csv")
    quar = load_csv(B770 / "historical_descriptor_quarantine.csv")
    assert len(reg) == 27
    assert len(integ) == 27
    assert len(prot) == 27
    assert len(quar) == 27
    assert {r["inchikey"] for r in reg} == {r["inchikey"] for r in integ}


def test_classification_is_three_way_and_not_collapsed():
    integ = load_csv(B770 / "chemical_integrity_audit.csv")
    classes = {r["anomaly_class"] for r in integ}
    assert classes <= {"INPUT_GEOMETRY_ERROR", "GAS_PHASE_CHEMISTRY_CHANGE",
                       "LIQUID_STATE_UNKNOWN", "NO_ANOMALY"}
    # the 22 explicit-ion salts are input defects; the 5 neutral ones are unknown
    counts = {}
    for r in integ:
        counts[r["anomaly_class"]] = counts.get(r["anomaly_class"], 0) + 1
    assert counts["INPUT_GEOMETRY_ERROR"] == 22
    assert counts["LIQUID_STATE_UNKNOWN"] == 5
    # a proton transfer must NEVER be silently reclassified as an error
    for r in integ:
        if r["inter_fragment_proton_changes"] not in ("", "0"):
            assert r["anomaly_class"] == "GAS_PHASE_CHEMISTRY_CHANGE", r["name"]


def test_bond_changes_are_intra_fragment_not_proton_transfer():
    """The historical failure is fragment explosion, not proton chemistry."""
    integ = load_csv(B770 / "chemical_integrity_audit.csv")
    tot_intra = sum(int(r["intra_fragment_breaks"]) for r in integ)
    tot_proton = sum(int(r["inter_fragment_proton_changes"]) for r in integ)
    tot_heavy = sum(int(r["inter_fragment_heavy_changes"]) for r in integ)
    assert tot_intra == 213, tot_intra
    assert tot_proton == 0, tot_proton
    assert tot_heavy == 0, tot_heavy


def test_initial_contacts_were_interpenetrating():
    integ = load_csv(B770 / "chemical_integrity_audit.csv")
    explicit = [r for r in integ if r["structural_encoding"] == "explicit_ions"]
    assert len(explicit) == 22
    for r in explicit:
        ratio = num(r["initial_interionic_ratio"])
        assert ratio is not None and ratio < 0.8, (r["name"], ratio)


def test_neutral_fragment_cases_are_unknown_not_error():
    integ = load_csv(B770 / "chemical_integrity_audit.csv")
    neutral = [r for r in integ if r["structural_encoding"] == "neutral_fragment_pair"]
    assert len(neutral) == 5
    for r in neutral:
        assert r["anomaly_class"] == "LIQUID_STATE_UNKNOWN", r["name"]
        assert r["initial_interionic_ratio"] in ("", None)


def test_every_quarantine_has_a_measured_reason():
    quar = load_csv(B770 / "historical_descriptor_quarantine.csv")
    assert sum(1 for r in quar if r["descriptor_quarantined"] == "true") == 27
    for r in quar:
        assert r["why"]
        assert r["failing_quantity"]


def test_proton_transfer_registry_never_calls_neutral_a_calculation_error():
    prot = load_csv(B770 / "proton_transfer_registry.csv")
    neutral = [r for r in prot if r["structural_encoding"] == "neutral_fragment_pair"]
    assert len(neutral) == 5
    for r in neutral:
        assert r["proton_transfer_status"] == "NOMINAL_ONLY"
        assert "error" not in r["proton_transfer_status"].lower()


def test_geometry_errata_states_the_retraction():
    txt = (B770 / "GEOMETRY_ERRATA.md").read_text(encoding="utf-8")
    assert "18.106" in txt
    assert "不作数" in txt or "隔离" in txt
    assert "片段内" in txt  # intra-fragment
    assert "质子转移" in txt


def test_b770_summary_is_self_describing():
    d = load_json(B770 / "integrity_summary.json")
    assert d["schema"].startswith("b770.")
    assert d["n_salts_audited"] == 27
    assert d["bond_scope_totals"]["inter_fragment_proton_changes"] == 0


# ------------------------------------------------------ B772 ORCA package
def test_preflight_package_is_lf_and_geometrically_sane():
    pkg = B770 / "preflight_nonimidazolium"
    man = load_json(pkg / "manifest.json")
    assert man is not None
    assert man["n_salts"] == 4
    assert man["n_jobs"] == 12
    # the 4 target salts are all non-imidazolium
    assert all(e["cation_family"] != "imidazolium" for e in man["jobs"])
    # LF joblist (a CRLF joblist broke every Slurm cd once already)
    assert b"\r" not in (pkg / "joblist.txt").read_bytes()
    # every geom file exists, atom count matches, separation is 2.4 A
    for e in man["jobs"]:
        geom = pkg / "jobs" / e["run"] / "geom.xyz"
        assert geom.exists()
        assert int(geom.read_text(encoding="utf-8").splitlines()[0]) == e["n_atoms"]
        assert abs(e["min_interionic_A"] - 2.4) < 0.05


def test_preflight_is_not_presented_as_a_result():
    pkg = B770 / "preflight_nonimidazolium"
    man = load_json(pkg / "manifest.json")
    # a package may only be STAGED or SUBMITTED; results need job.out files
    assert man["status"] in ("STAGED_NOT_SUBMITTED", "SUBMITTED")
    # if it was submitted, a submission record must exist and say results are pending
    rec = load_json(pkg / "submission_record.json")
    assert rec is not None, "submitted package must carry a submission record"
    assert rec["status"].startswith("SUBMITTED")
    assert "NOT_COLLECTED" in rec["status"]
    assert rec["submission"]["job_id"]


def test_full_remediation_package_has_three_orientations_per_salt():
    man = load_json(B770 / "optimization_inputs" / "manifest.json")
    assert man is not None
    from collections import Counter
    c = Counter(j["inchikey"] for j in man["jobs"])
    assert len(c) == 18
    assert set(c.values()) == {3}
    assert all(abs(j["min_interionic_A"] - 2.4) < 0.05 for j in man["jobs"])


# ------------------------------------------------------ B773 descriptor shift
def test_historical_dipole_is_not_the_corrected_dipole():
    d = load_json(B773 / "b773_summary.json")
    assert d is not None
    ratio = d["finding"]["dipole_ratio_corrected_over_historical"]
    assert ratio["median"] is not None and ratio["median"] > 1.5, ratio
    assert all(r > 1.2 for r in ratio["values"]), ratio


def test_b773_retracts_18106_explicitly():
    d = load_json(B773 / "b773_summary.json")
    txt = json.dumps(d, ensure_ascii=False)
    assert "18.106" in txt
    assert "quarantin" in txt.lower() or "retract" in txt.lower() or "隔离" in txt
    # and it must say what is NOT retracted
    assert d["what_is_NOT_retracted"]


def test_b773_scope_is_honestly_three_salts():
    rows = load_csv(B773 / "descriptor_shift.csv")
    assert len(rows) == 3
    d = load_json(B773 / "b773_summary.json")
    assert "3 pilot salts" in d["scope"]
    # the n=3 ordering check must be labelled an explorer, not a test
    assert "explorer" in d["ordering_check_n3"]["caveat"].lower()


# --------------------------------------------------------------- B775 spectra
def test_spectral_window_is_declared_uncovered():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra" / "b775_summary.json")
    assert d is not None
    assert d["n_curves"] == 64
    # the window is 1-18 GHz, which does not span a full relaxation
    assert d["frequency_window_Hz"] == [1.0e9, 1.8e10]
    cov = d["coverage_class_counts"]
    # almost no curve reaches both plateaus
    assert cov.get("FULL_RELAXATION", 0) <= 2, cov
    assert cov.get("WINDOW_PARTIAL_NEITHER_PLATEAU", 0) >= 20, cov


def test_spectra_refuse_to_fit_unidentifiable_parameters():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra" / "b775_summary.json")
    ident = d["identifiability"]
    for key in ("delta_eps_relaxation_strength", "tau_characteristic_time", "f_peak"):
        assert "NOT_TESTABLE" in ident[key], (key, ident[key])
    assert "COMPUTABLE" in ident["microwave_dispersion"]


def test_spectral_indices_are_per_curve_not_per_point():
    """No random frequency split: indices are one row per (salt, T) curve."""
    rows = load_csv(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                    / "spectral_indices.csv")
    keys = {(r["salt_label"], r["temperature_K"]) for r in rows}
    assert len(keys) == len(rows)


# --------------------------------------------------------------- B774 descriptors
def test_ionic_descriptors_cover_22_salts_and_30plus_columns():
    rows = load_csv(REPO_ROOT / "outputs" / "b774_ionic_descriptors"
                    / "ionic_multiscale_descriptors_v77.csv")
    assert len(rows) == 22
    assert len(rows[0]) >= 30


def test_size_asymmetry_is_a_normalised_fraction():
    rows = load_csv(REPO_ROOT / "outputs" / "b774_ionic_descriptors"
                    / "ionic_multiscale_descriptors_v77.csv")
    for r in rows:
        av = num(r["size_asymmetry_AV"])
        if av is not None:
            assert 0.0 <= av < 1.0, (r["name"], av)


def test_interaction_descriptors_are_declared_not_testable():
    d = load_json(REPO_ROOT / "outputs" / "b774_ionic_descriptors" / "b774_summary.json")
    nt = d["NOT_TESTABLE_this_round"]
    for key in ("interaction_energy_E_int", "deformation_energy_E_def",
                "non_additive_polarizability_delta_alpha"):
        assert key in nt
    # the vdW-volume caveat must be stated
    assert any("NOT a liquid molar volume" in c for c in d["caveats"])


def test_pilot_salts_carry_conformer_sensitivity():
    rows = load_csv(REPO_ROOT / "outputs" / "b774_ionic_descriptors"
                    / "ionic_multiscale_descriptors_v77.csv")
    pilot = [r for r in rows if r["dipole_sensitivity_S_mu"] not in ("", "None")]
    assert len(pilot) == 3


def test_relaxation_decomposition_recovers_static_for_c2_only():
    rows = load_csv(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                    / "nakamura_relaxation.csv")
    assert len(rows) == 11
    by = {r["salt_label"]: r for r in rows}
    # C2 salts: the two processes recover the static value (deficit ~ 0)
    for lbl in ("C2MIMBF4", "C2MIMTFSI"):
        assert num(by[lbl]["deficit_fraction"]) == 0.0, lbl
    # C8MIMPF6: a large deficit -> strength lives outside the resolved processes
    assert num(by["C8MIMPF6"]["deficit_fraction"]) > 0.4


def test_deficit_grows_with_alkyl_chain():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_relaxation_summary.json")
    by_nc = d["Q2_relaxation_completeness"]["deficit_fraction_by_alkyl_carbon"]
    # keys are strings after JSON round-trip
    vals = [by_nc[k] for k in sorted(by_nc, key=lambda x: int(x))]
    assert vals == sorted(vals), vals  # monotone non-decreasing
    assert vals[0] == 0.0 and vals[-1] > 0.4


def test_fast_relaxation_is_near_universal():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_relaxation_summary.json")
    q1 = d["Q1_fast_process_tau1"]
    assert 15 <= q1["median_ps"] <= 30
    assert q1["max_ps"] - q1["min_ps"] <= 10


# --------------------------------------------------------------- B776 transport
def test_transport_declares_nernst_einstein_not_testable():
    d = load_json(REPO_ROOT / "outputs" / "b776_liquid_properties" / "b776_summary.json")
    assert d is not None
    assert d["nernst_einstein"]["status"] == "NOT_TESTABLE"
    assert "self-diffusion" in d["nernst_einstein"]["why"]


def test_transport_numbers_are_physical():
    rows = load_csv(REPO_ROOT / "outputs" / "b776_liquid_properties"
                    / "transport_diagnostics.csv")
    assert len(rows) == 11
    for r in rows:
        lam = num(r["molar_conductivity_S_cm2_per_mol"])
        if lam is not None:
            assert 0 < lam < 100, (r["salt_label"], lam)
        eta = num(r["viscosity_Pa_s"])
        if eta is not None:
            assert 0 < eta < 100


def test_bennett_extrapolation_is_shown_invalid():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_reconciliation_summary.json")
    assert d is not None
    assert d["n_matched"] >= 8
    # the extrapolation systematically undershoots the independent static value
    assert d["mean_signed_diff_poly0_minus_static"] < 0
    assert d["n_negative"] >= 7
    # protic salts fail catastrophically
    protic_diffs = [abs(float(p["diff"])) for p in d["protic_salts"]]
    assert protic_diffs and max(protic_diffs) > 40
    # both interpretations must be kept unresolved
    assert len(d["two_interpretations_not_separable_here"]) >= 2
    assert "UNRESOLVED" in d["status"]


def test_l0_vs_l1_increment_does_not_overclaim():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
                  / "b779_increment_summary.json")
    assert d is not None
    assert d["status"] == "EXPLORATORY"
    assert d["scope"].startswith("L0 vs L1 only")
    # the bootstrap interval must straddle zero -> no significant gain claimed
    ci = d["paired_bootstrap_over_salts"]["ci95"]
    assert ci is not None and ci[0] < 0 < ci[1], ci


def test_b776_local_ionic_properties_and_walden():
    d = load_json(REPO_ROOT / "outputs" / "b776_liquid_properties"
                  / "b776_extension_summary.json")
    assert d is not None
    loc = d["local_ionic_properties"]
    assert loc["n_ionic_compounds"] >= 20
    # BMIM NTf2 is a genuine gap in the frozen 27 but present locally
    names = [n["name"] for n in loc["new_compounds"]]
    assert any("bis(trifluoromethylsulfonyl)imide" in n for n in names), names
    fw = d["fractional_walden"]
    assert fw["n_salts"] == 11
    # slope should be negative (higher viscosity -> lower conductivity)
    assert fw["fitted_slope"] < 0
    assert fw["r2"] is not None and fw["r2"] > 0.8


def test_source_concordance_calibrates_the_threshold():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
                  / "b779_concordance_summary.json")
    assert d is not None
    assert d["n_salts"] == 6
    assert d["n_independent_pairs"] == 10
    # cross-team disagreements exceed the plan's 1.0 unit practical threshold
    assert d["pair_abs_diff"]["max"] >= 3.0
    assert d["pair_abs_diff"]["n_exceed_1p0"] >= 3
    # the water-not-matched caveat must be kept (spread is an upper bound)
    assert "UPPER BOUND" in d["caveat"]


def test_controlled_comparison_does_not_overclaim_one_ion():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_controlled_summary.json")
    assert d is not None
    fc = d["fix_cation_design"]["anion_series"]
    fa = d["fix_anion_design"]["cation_series"]
    # both controlled designs span a comparable, substantial range
    assert fc["ratio_max_over_min"] > 4 and fa["ratio_max_over_min"] > 4
    # the corrected conclusion must NOT claim a single ion dominates
    assert "NEITHER" in d["which_ion_dominates"]


def test_candidate_register_is_discovery_not_capture():
    d = load_json(REPO_ROOT / "outputs" / "b771_independent_data"
                  / "b771_candidate_summary.json")
    assert d is not None
    assert d["status"] == "DISCOVERY_ONLY"
    assert d["n_new"] >= 20
    assert d["n_new_open_access"] >= 5
    # a discovered DOI must never be called a captured measurement
    assert "not a captured" in d["honesty_note"].lower()
    rows = load_csv(REPO_ROOT / "outputs" / "b771_independent_data"
                    / "candidate_doi_register.csv")
    # existing program DOIs must be flagged, not re-counted as new
    assert any(r["in_program"] == "true" for r in rows)


def test_oa_extraction_scan_tracks_verified_tables_and_duplicate_lineage():
    base = REPO_ROOT / "outputs" / "b771_independent_data"
    summary = load_json(base / "oa_extraction_summary.json")
    recovery = load_json(base / "sonnleitner_table_recovery_summary.json")
    registry = load_json(base / "verified_table_registry.json")
    assert summary["status"] == "VERIFIED_TABLES_RECOVERED_NO_NEW_STATIC_CLUSTER"
    dielectric_tables = [r for r in registry["records"] if r["kind"] == "DIELECTRIC_FIT_PARAMETERS"]
    assert {(r["pdf_page"], r["table"]) for r in dielectric_tables} == {(67, "3.4"), (68, "3.5")}
    assert summary["n_true_numeric_tables_after_manual_check"] == len(dielectric_tables)
    assert {r["pdf_sha256"] for r in dielectric_tables} == {recovery["source_pdf_sha256"]}
    assert len(recovery["source_pdf_sha256"]) == 64
    assert recovery["n_neat_salt_temperature_rows"] == 14
    assert recovery["n_static_duplicates_in_existing_source_layer"] == 14
    assert recovery["n_new_static_observations_in_repository"] == 0
    assert recovery["n_new_primary_window_observations"] == 0
    assert recovery["n_new_original_dois"] == recovery["n_new_teams"] == 0
    assert recovery["main_database_modified"] is False


def test_sonnleitner_parameter_and_property_recovery_preserves_scope():
    base = REPO_ROOT / "outputs" / "b771_independent_data"
    parameters = load_csv(base / "sonnleitner_table34_35_parameters_long.csv")
    properties = load_csv(base / "sonnleitner_table31_liquid_properties.csv")
    dedup = load_csv(base / "sonnleitner_carrier_deduplication.csv")
    summary = load_json(base / "sonnleitner_table_recovery_summary.json")
    assert len(parameters) == summary["n_fit_parameter_cells"] == 300
    assert len(properties) == summary["n_property_observations"] == 52
    static = [r for r in parameters if r["parameter"] == "epsilon_static"]
    assert len([r for r in static if r["cohort"] == "NEAT_EAN_PAN"]) == 14
    isotope = [r for r in static if r["cohort"] == "ISOTOPE_CONTROL"]
    assert len(isotope) == 1 and isotope[0]["source_name"] == "d3-EAN"
    assert all(r["row_uncertainty"] == "" for r in parameters)
    assert any(r["fixed_parameter"] == "True" for r in parameters)
    assert any(r["interpolated"] == "True" for r in parameters)
    assert {r["reported_error_kind"] for r in properties} == {
        "REPORTED_PRECISION", "REPORTED_REPRODUCIBILITY", "OVERALL_RELATIVE_UNCERTAINTY"
    }
    assert all(r["standard_uncertainty"] == "" for r in properties)
    property_comparisons = [r for r in dedup if r["scope"] == "EXISTING_PRIMARY_SOURCE_OBSERVABLES"]
    n_extra = sum(r["already_present"] == "False" for r in property_comparisons)
    assert n_extra == summary["n_additional_property_rows_vs_existing_primary_tables"]
    assert all(r["values_agree"] == "True" for r in dedup if r["already_present"] == "True")


def test_bennett_nakamura_crosscheck_corroborates_H4():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_crosscheck_summary.json")
    assert d is not None
    assert d["n_overlap_salts"] == 8
    # Q1: eps'(18GHz) tracks independent eps_inf, slightly above, all positive
    assert d["Q1_eps18_vs_eps_inf"]["pearson_r"] > 0.9
    assert d["Q1_eps18_vs_eps_inf"]["all_positive"] is True
    # Q2: sub-GHz gap grows with chain length (two independent teams)
    gap = d["Q2_low_frequency_gap_vs_chain"]["static_minus_eps1GHz_by_alkyl_carbon"]
    vals = [gap[k] for k in sorted(gap, key=lambda x: int(x))]
    assert vals == sorted(vals), vals
    assert d["Q2_low_frequency_gap_vs_chain"]["pearson_r_gap_vs_chainlength"] > 0.9
    # it must be labelled a genuine cross-team check
    assert "cross-team" in d["significance"].lower() or "cross team" in d["significance"].lower()


def test_synthesized_loss_spectra_are_labelled_model_not_measured():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_loss_spectra_summary.json")
    assert d is not None
    assert d["n_salts"] == 11
    # must be explicitly flagged as model synthesis, not a measurement
    assert "MODEL-SYNTHESISED" in d["PROVENANCE_WARNING"] or "MODEL-SYNTH" in d["PROVENANCE_WARNING"]
    assert d["status"].startswith("MODEL_SYNTHESIS")
    # each salt has a loss peak reported as a MODEL value
    assert all(p["loss_peak_freq_Hz"] for p in d["per_salt"])


def test_model_vs_measured_reproduces_measured_curve():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_model_vs_measured_summary.json")
    assert d is not None
    assert d["n_overlap_salts"] == 8
    # Nakamura's model reproduces Bennett's measured eps'(f) with high correlation
    assert d["agreement"]["pearson_r_median"] > 0.95
    assert d["agreement"]["rmse_median"] < 0.6
    # the beta assumption must be recorded
    assert "beta" in d["assumption"].lower()


def test_density_is_weakly_related_to_molecular_size():
    d = load_json(REPO_ROOT / "outputs" / "b776_liquid_properties" / "density_vs_mw.json")
    assert d is not None
    assert d["n_molecules"] >= 500
    # density only weakly tracks MW -> narrow density band independent of size
    assert abs(d["pearson_density_vs_mw"]) < 0.5
    meds = [v["density_median"] for v in d["density_by_mw_quartile"].values()]
    assert all(1000 < m < 1450 for m in meds), meds


def test_ionic_packing_characterisation_is_physical():
    d = load_json(REPO_ROOT / "outputs" / "b776_liquid_properties"
                  / "ionic_packing_characterisation.json")
    assert d is not None
    assert d["n_molecules"] >= 500
    # ionic liquid densities cluster in a physical band (~1-1.5 g/cm3)
    assert 900 < d["density_kg_m3"]["median"] < 1500
    # V_m per heavy atom is a plausible few cm3/mol/atom
    assert 8 < d["Vm_per_heavy_atom"]["median"] < 18


def test_expanded_alpha_crosscheck_quantifies_optical_vs_static():
    d = load_json(REPO_ROOT / "outputs" / "b776_liquid_properties"
                  / "b776_expanded_validation.json")
    assert d is not None
    cc = d["alpha_crosscheck"]
    assert cc["n_salts"] == 3
    # optical ~5% above static for rigid salts, but not universal (a salt deviates)
    ratios = cc["ratios"]
    assert max(ratios) > 1.0 and min(ratios) < 0.95
    # V_m family medians are physical (small anions small, NTf2 large)
    fam = d["vm_by_anion_family"]
    assert fam["formate"]["median"] < fam["bis(trifluoromethylsulfonyl)imide"]["median"]


def test_expanded_ionic_polarizability_is_physical():
    rows = load_csv(REPO_ROOT / "outputs" / "b776_liquid_properties"
                    / "ionic_polarizability_expanded.csv")
    assert len(rows) >= 150, f"only {len(rows)} ionic polarizabilities"
    NA = 6.02214076e23
    for r in rows:
        n = num(r["n_D"]); vm = num(r["molar_volume_cm3_mol"])
        rm = num(r["molar_refraction"]); a = num(r["alpha_LL_A3"])
        assert None not in (n, vm, rm, a)
        assert abs((n * n - 1) / (n * n + 2) * vm - rm) < 0.02
        assert abs(3 * rm / (4 * 3.141592653589793 * NA) * 1e24 - a) < 0.05
    bmim = [r for r in rows if "1-butyl-3-methylimidazolium tetrafluoroborate" in r["name"]]
    assert bmim and 15 < num(bmim[0]["alpha_LL_A3"]) < 23


def test_expanded_ionic_molar_volume_is_physical():
    rows = load_csv(REPO_ROOT / "outputs" / "b776_liquid_properties"
                    / "ionic_molar_volume_expanded.csv")
    assert len(rows) >= 500, f"only {len(rows)} ionic molar volumes"
    # unit consistency: V_m == (MW/1000)/rho*1e6
    for r in rows:
        mw = num(r["mw_g_mol"]); rho = num(r["density_kg_m3"]); vm = num(r["molar_volume_cm3_mol"])
        assert None not in (mw, rho, vm) and rho > 0
        assert abs((mw / 1000.0) / rho * 1e6 - vm) < 0.05, r["name"]
    # a well-known salt lands on its literature value
    bmim = [r for r in rows if "1-butyl-3-methylimidazolium tetrafluoroborate" in r["name"]]
    assert bmim, "BMIM BF4 missing"
    assert abs(num(bmim[0]["molar_volume_cm3_mol"]) - 188) < 8


def test_full_archive_expands_ionic_liquid_properties():
    d = load_json(REPO_ROOT / "outputs" / "b771_independent_data"
                  / "full_thermoml_properties_summary.json")
    assert d is not None
    # a large expansion of ionic density/RI coverage beyond the local subset
    assert d["n_ionic_with_density"] >= 500
    assert d["n_new_ionic_with_density_vs_local"] >= 500
    assert d["n_ionic_with_refractive"] >= 150
    assert d["total_ionic_density_records"] >= 10000
    # must be honestly labelled as needing per-value checks
    assert "per-value" in d["note"].lower()


def test_full_archive_findings_confirm_dielectric_scarcity():
    d = load_json(REPO_ROOT / "outputs" / "b771_independent_data" / "full_archive_findings.json")
    assert d is not None
    assert d["n_ionic_candidate_docs"] >= 1000
    assert d["n_new_doi_vs_local_subset"] >= 1000
    # dielectric is scarce: only a handful of docs, mostly the already-used one
    assert d["dielectric"]["n_docs_with_dielectric"] <= 6
    assert d["dielectric"]["n_instances_in_already_used_je101184s"] >= 20
    # density/RI are abundant -> the real usable new data
    assert d["density"]["n_instances"] > 1000
    assert d["refractive_index"]["n_instances"] > 500


def test_full_archive_scanner_parses_real_xml():
    """Validate the full-archive scanner's XML parser on a real local ThermoML doc."""
    import sys
    import glob
    import xml.etree.ElementTree as ET
    sys.path.insert(0, str(REPO_ROOT / "scripts" / "b771_independent_data"))
    import scan_full_thermoml_ionic as S
    files = sorted(glob.glob(str(REPO_ROOT / "data" / "raw" / "thermoml" / "*.xml")))
    assert files, "no local ThermoML xml to validate against"
    root = ET.parse(files[0]).getroot()
    names = [S.txt(next((x for x in c if S.loc(x.tag) == "sCommonName"), None))
             for c in root.iter() if S.loc(c.tag) == "Compound"]
    assert names  # parsed some compound names
    props = [S.find(p, "ePropName") for p in root.iter() if S.loc(p.tag) == "Property"]
    assert props  # parsed some property names


def test_full_archive_compare_script_exists():
    for name in ("scan_full_thermoml_ionic.py", "compare_ionic_coverage.py",
                 "parallel_download_thermoml.sh"):
        assert (REPO_ROOT / "scripts" / "b771_independent_data" / name).exists(), name


def test_full_archive_scanner_is_prepared_and_honest():
    # the scanner code exists and the download status is honestly tracked
    sc = REPO_ROOT / "scripts" / "b771_independent_data" / "scan_full_thermoml_ionic.py"
    assert sc.exists()
    d = load_json(REPO_ROOT / "outputs" / "b771_independent_data"
                  / "full_archive_download_status.json")
    assert d is not None
    # status is either downloading or downloaded-verified
    assert "DOWNLOAD" in d["status"] or "SCAN" in d["status"]
    assert d["sha256_expected"] and d["size_bytes_expected"] == 189433115
    note = d["honesty_note"].lower()
    # before completion it says not verified; after, it must mention sha256 verification
    assert ("not verified complete" in note) or ("sha256" in note)


def test_structure_dynamics_explains_H4():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_structure_dynamics_summary.json")
    assert d is not None
    assert d["n_salts"] == 11
    t = d["trends_vs_chain_length"]
    # static RISES with chain while resolved Delta-eps FALLS -> mechanistic H4
    assert t["epsilon_static"]["r_vs_chain"] > 0.7
    assert t["delta_eps_1"]["r_vs_chain"] < -0.7
    # Cole-Cole beta narrows (broadens relaxation) with chain
    bbc = d["cole_cole_beta_by_chain"]
    vals = [bbc[k] for k in sorted(bbc, key=lambda x: int(x))]
    assert vals == sorted(vals, reverse=True), vals


def test_power_analysis_gives_sample_size_requirement():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation" / "b779_power_analysis.json")
    assert d is not None
    req = d["required_n_by_effect"]
    # ~36 salts to detect a 1.0-unit gain (matches the ~40-salt plan target)
    assert 25 <= req["1.0"] <= 50, req
    # a 2.0-unit effect needs far fewer
    assert req["2.0"] < req["1.0"]
    assert d["status"] == "PLANNING_ESTIMATE"


def test_b773_feature_pipeline_verified_but_inference_not_testable():
    d = load_json(REPO_ROOT / "outputs" / "b773_corrected_transfer" / "b773_feature_pipeline.json")
    assert d is not None
    assert d["pipeline_status"] == "VERIFIED_ON_PILOT"
    assert d["n_salts"] == 3
    assert "NOT_TESTABLE" in d["status"]
    rows = load_csv(REPO_ROOT / "outputs" / "b773_corrected_transfer" / "corrected_features_pilot.csv")
    assert len(rows) == 3
    # A2 and A3 columns present and populated
    for r in rows:
        assert r["A2_dipole_D"] != "" and r["A3_S_mu"] != ""


def test_iondesc_corr_refutes_AV_but_supports_polarity():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
                  / "b779_iondesc_corr.json")
    assert d is not None
    assert d["n_salts"] == 21
    c = d["correlations"]
    # A_V (size asymmetry) does NOT predict static eps even controlling for MW
    assert abs(c["size_asymmetry_AV"]["partial_r_controlling_mw"]) < 0.3
    # cation polarity descriptors DO survive the MW partial
    assert c["charge_density_cat"]["partial_r_controlling_mw"] > 0.4
    assert c["cat_tpsa"]["partial_r_controlling_mw"] > 0.4
    assert d["status"] == "EXPLORATORY"


def test_dataset_overlap_maps_integration_feasibility():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
                  / "b779_overlap_feasibility.json")
    assert d is not None
    ov = {(m["set_a"], m["set_b"]): m["n_overlap"] for m in d["matrix"]}
    # A_V -> transport is blocked by non-overlap
    assert ov[("B774_22", "NAKA_11")] < 5
    # structure -> static eps is well populated
    assert ov[("B774_22", "STATIC_40")] >= 15
    # the blocked pair must be reported as blocked
    assert any(p["pair"] == ["B774_22", "NAKA_11"] or tuple(p["pair"]) == ("B774_22", "NAKA_11")
               for p in d["blocked_by_nonoverlap_n_lt_5"])


def test_water_confound_audit_is_honest():
    d = load_json(REPO_ROOT / "outputs" / "b775_dielectric_spectra"
                  / "b775_water_confound_audit.json")
    assert d is not None
    assert d["n_overlap_salts"] == 8
    # Bennett omits water content for all overlap salts -> confound not quantifiable
    assert d["bennett_water_blank"] == 8
    assert "NOT QUANTIFIABLE" in d["verdict"]
    assert d["status"].startswith("SELF_AUDIT_NEGATIVE")


def test_ionicity_vs_deficit_controls_for_chain_length():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
                  / "b779_ionicity_coupling.json")
    assert d is not None
    assert d["n_salts"] == 11
    c = d["correlations"]
    # raw deficit strongly anti-correlates with conductivity
    assert c["deficit_vs_molar_conductivity"] < -0.7
    # and it survives controlling for chain length
    assert c["PARTIAL_deficit_vs_lam_controlling_chain"] < -0.5
    # must be labelled exploratory
    assert d["status"] == "EXPLORATORY"
    assert "chain length" in d["caveat"] or "chain" in d["finding"]


# ------------------------------------------------------- B771 figure digitisation
def test_figure_digitisation_is_validated_and_not_admitted():
    d = load_json(REPO_ROOT / "outputs" / "b771_independent_data"
                  / "figure_digitisation_poc.json")
    assert d is not None
    v = d["validation"]
    assert v["verdict"].startswith("VALIDATED")
    assert v["relative_error_vs_anchor"] < 0.05
    # the digitised value must NOT be admitted to the static dataset
    assert d["admitted_to_static_dataset"] is False
    # lineage caveat must flag same-team (not independent)
    assert "same team" in d["lineage_caveat"].lower()
    assert "not" in d["lineage_caveat"].lower() and "source independence" in d["lineage_caveat"].lower()
    # the digitised series has a plausible value
    eps = d["digitised_series"]["eps_at_298.15K_from_fit"]
    assert 8 < eps < 25


def test_charge_delocalisation_is_flagged_scheme_dependent_not_recommended():
    d = load_json(REPO_ROOT / "outputs" / "b774_ionic_descriptors" / "b774_charge_summary.json")
    assert d is not None
    assert d["n_salts"] == 22
    # the two classical charge schemes disagree a lot -> must not be presented as a usable descriptor
    assert d["scheme_sensitivity"]["median_abs_gap"] > 0.3
    assert "NOT_RECOMMENDED" in d["status"]
    assert "QM ESP" in d["verdict"]


# ------------------------------------------------------- B773 A0/A1
def test_a0_a1_preregistration_is_frozen():
    txt = (REPO_ROOT / "outputs" / "b773_corrected_transfer"
           / "A0_A6_PREREGISTRATION.md").read_text(encoding="utf-8")
    for arm in ("A0", "A1", "A2", "A3", "A4", "A5", "A6"):
        assert arm in txt
    assert "1.0" in txt and "预注册" in txt


def test_a0_a1_result_is_honest_negative():
    d = load_json(REPO_ROOT / "outputs" / "b773_corrected_transfer" / "a0_a1_summary.json")
    assert d is not None
    assert d["status"] == "EXECUTED_A0_A1_ONLY"
    assert d["verdict"] in ("NOT_DISTINGUISHABLE_FROM_NOISE", "A1_helps")
    # the pre-registered rule: help only if CI upper < 0 AND |delta|>1.0
    ci = d["paired_salt_bootstrap_ci95"]
    delta = d["delta_mae_A1_minus_A0"]
    helps = ci[1] < 0 and abs(delta) > d["threshold"]
    assert (d["verdict"] == "A1_helps") == helps


# --------------------------------------------------------------- B772 tooling
def test_orca_parser_extracts_descriptors():
    import sys
    sys.path.insert(0, str(REPO_ROOT / "scripts" / "b772_multiconformer_orca"))
    from postprocess_orca import parse_output
    out = REPO_ROOT / "outputs" / "b750_completion" / "retry_final_20261129" / "results" \
        / "LSBXQLQATZTAPE-UHFFFAOYSA-N" / "job.out"
    assert out.exists(), "reference ORCA output missing"
    r = parse_output(out)
    assert r["terminated_normally"] is True
    assert r["energy_hartree"] is not None
    assert r["dipole_magnitude_D"] is not None and r["dipole_magnitude_D"] > 0
    assert r["alpha_iso_au"] is not None and r["alpha_iso_au"] > 0


def test_bond_integrity_detects_fragment_explosion():
    import sys, copy
    sys.path.insert(0, str(REPO_ROOT / "scripts" / "b772_multiconformer_orca"))
    from postprocess_orca import read_geom_xyz, bond_integrity
    g = REPO_ROOT / "outputs" / "b770_geometry_remediation" / "optimization_inputs" \
        / "FRZPYEHDSAQGAS-UHFFFAOYSA-M_1" / "geom.xyz"
    atoms = read_geom_xyz(g)
    # a corrected geometry checked against itself has no broken source bonds
    assert bond_integrity(atoms, atoms)["n_broken"] == 0
    # displacing one atom 8 A must be flagged as a broken source bond
    bad = copy.deepcopy(atoms)
    last = len(bad) - 1
    bad[last] = (bad[last][0], bad[last][1] + 8.0, bad[last][2], bad[last][3])
    assert bond_integrity(atoms, bad)["n_broken"] >= 1


# --------------------------------------------------------------- B779 / B777 / B778
def test_b779_multi_layer_ablation_is_declared_not_testable():
    d = load_json(REPO_ROOT / "outputs" / "b779_multiscale_evaluation" / "layer_readiness.json")
    assert d is not None
    assert d["multi_layer_model_status"]["status"] == "NOT_TESTABLE_THIS_ROUND"
    assert "3 salts" in d["multi_layer_model_status"]["why"]
    # L2/L3 must not be falsely marked ready
    assert d["layers"]["L2_ion_pair_electronic"]["ready"] is False
    assert d["layers"]["L5_collective"]["ready"] is False


def test_b779_ledgers_exist_and_have_hashes():
    out = REPO_ROOT / "outputs" / "b779_multiscale_evaluation"
    assert (out / "COMPUTATION_LEDGER.csv").exists()
    assert (out / "CLAIM_LEDGER.md").exists()
    prov = load_csv(out / "DATA_PROVENANCE.csv")
    assert prov
    # at least the single-file sources carry a sha256
    with_sha = [r for r in prov if r["sha256"]]
    assert with_sha


def test_b777_and_b778_are_conditional_and_blocked_not_faked():
    b777 = load_json(REPO_ROOT / "outputs" / "b777_ionic_clusters" / "preflight_status.json")
    b778 = load_json(REPO_ROOT / "outputs" / "b778_md_preflight" / "md_status.json")
    assert b777["status"] == "CONDITIONAL_NOT_STARTED"
    assert b777["results"] == "none (not started)"
    assert b778["status"] == "BLOCKED"
    assert "polarizable" in b778["blocking_reason"].lower()
    # the neutral total-dipole formula must be forbidden for conductive liquids
    assert "total-dipole" in b778["method_requirement_if_unblocked"]


# --------------------------------------------------------------- B771 honesty
# --------------------------------------------------------------- B779 ledgers
def test_hypothesis_verdicts_cover_h1_to_h5_honestly():
    final = REPO_ROOT / "outputs" / "b779_multiscale_evaluation" / "final"
    txt = (final / "HYPOTHESIS_VERDICTS.md").read_text(encoding="utf-8")
    for h in ("H1", "H2", "H3", "H4", "H5"):
        assert h in txt
    # H4 is the one supported hypothesis; H3 must be NOT_TESTABLE
    assert "SUPPORTED" in txt
    assert "NOT_TESTABLE" in txt
    assert "BLOCKED" in txt


def test_b779_final_directory_has_required_deliverables():
    final = REPO_ROOT / "outputs" / "b779_multiscale_evaluation" / "final"
    for name in ("COMPLETION_REPORT.md", "CLAIM_LEDGER.md", "COMPUTATION_LEDGER.csv",
                 "DATA_PROVENANCE.csv", "SHA256_MANIFEST.json", "VERIFICATION.json"):
        assert (final / name).exists(), f"missing required deliverable: {name}"


def test_claim_ledger_is_complete_and_honest():
    # Source-v2 consumer: original bytes/failure and old registry bindings are
    # preserved in consumer_migration_20261217_v1; historical ledgers stay frozen.
    from importlib.util import module_from_spec, spec_from_file_location

    script = REPO_ROOT / "scripts/b779_multiscale_evaluation/read_reviewed_stage_20261217.py"
    spec = spec_from_file_location("v77_reviewed_claim_consumer", script)
    reader = module_from_spec(spec)
    spec.loader.exec_module(reader)
    result = reader.contract(REPO_ROOT)
    assert result["package_integrity_verified"] is True
    assert result["source_pins_rehashed"] == 1996
    assert result["historical"]["historical_test_bytes_preserved"] is True
    assert result["historical"]["damaged_geometry_18_106_retracted"] is True
    assert result["historical"]["historical_cross_team_r"] == 0.986
    assert result["historical"]["historical_dipole_ratio_median"] == 2.446
    assert result["semantic_check"]["status"] == "STRUCTURED_CURRENT_CLAIM_RESTRICTIONS_VERIFIED"
    assert result["scientific_closure"] is False
    assert result["full_QA_pass"] is False


def test_b778_md_capability_audit_has_three_concrete_gaps():
    d = load_json(REPO_ROOT / "outputs" / "b778_md_preflight" / "md_capability_audit.json")
    assert d is not None
    assert d["verdict"]["status"] == "BLOCKED_ENVIRONMENT_INCOMPLETE"
    # gap 1: BF4- missing B-F bond params
    assert "MISSING" in d["gap1_ff_coverage"]["bond_assignment"]["BF4-"]
    # gap 2: am1bcc unavailable
    assert "UNAVAILABLE" in d["gap2_partial_charges"]["availability"]["am1bcc"]
    # gap 3: no polarizable FF
    assert d["gap3_polarizable"]["polarizable_ff_present"] is False
    # must not claim any MD result
    assert "no md" in d["honesty_note"].lower()


def test_b771_does_not_claim_uncaptured_records():
    d = load_json(B771 / "availability_probe.json")
    assert d is not None
    honesty = d["honesty_note"].lower()
    assert "no new ionic measurement has been downloaded" in honesty
    assert d["status"] in ("PARTIAL", "BLOCKED_QUERY_FORMAT", "BLOCKED")
    # the existing database count must be stated truthfully
    assert d["existing_database"]["n_measurements"] == 48


def test_bennett_inventory_counts_are_honest():
    d = load_json(B771 / "b771_inventory_summary.json")
    assert d is not None
    assert d["n_bennett_salts"] == 64
    assert d["n_non_imidazolium"] == 36
    assert d["n_overlap_frozen_27"] == 9
    assert d["n_new_independent_salts"] == 55
    assert d["n_new_independent_non_imidazolium"] == 33


def test_bennett_salts_are_not_relabelled_as_static():
    d = load_json(B771 / "b771_inventory_summary.json")
    assert d["static_epsilon_status"]["usable_as_static_labels"] is False
    assert "re-labelling" in d["static_epsilon_status"]["why"]


def test_ntf2_series_spans_multiple_cation_families():
    d = load_json(B771 / "b771_inventory_summary.json")
    series = d["fixed_anion_ntf2_series"]
    assert series["n_salts"] >= 10
    assert len(series["cation_families_spanned"]) >= 6
