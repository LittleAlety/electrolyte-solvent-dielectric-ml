"""AnFreq cost basis + G3 re-assessment invariants.

Each test pins a way the cost side of the WPB5 acceptance could quietly become
wrong:

  * pricing the wrong leg (the accepted neutral ``M`` slot is the TZVPD
    ``M_tzvpd`` run, NOT the cheaper TZVP ``M`` run -- an earlier revision of the
    builder made exactly this mistake and reported a complete but wrong basis);
  * letting a local wall clock masquerade as a cluster TotalCPU;
  * declaring the basis complete while a leg has no measurement at all;
  * reporting a cost saving that is really just a different number of labels, or
    a whole-pool denominator that does not exist;
  * turning "no quality advantage" into a cost-effectiveness certification.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
RR = REPO / "outputs" / "physics_completion" / "active_learning" / "wpb5_full12_20261211"
COST = REPO / "outputs" / "physics_completion" / "cost"
BASIS_CSV = COST / "anfreq_cost_basis.csv"
BASIS_JSON = COST / "anfreq_cost_basis.json"
REASS = RR / "cost_reassessment" / "cost_reassessment.json"
LEDGER = COST / "production_cost_ledger.csv"
ENSEMBLE = REPO / "outputs" / "physics_completion" / "ensembles" / "production_ensemble_structures.csv"

SLOTS = ("M", "M_plus", "LiM_plus", "LiM_2plus")
MOLS = ["DMC", "EMC", "DEC", "EC", "PC", "DME", "DOL", "GBL", "SL", "DMSO", "AN", "TMP"]


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str((REPO / rel).parent))
    sys.path.insert(0, str(REPO / "scripts" / "production"))
    spec.loader.exec_module(m)
    return m


def _rows(p: Path) -> list:
    with p.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


@pytest.fixture(scope="module")
def basis():
    assert BASIS_JSON.is_file(), "run build_anfreq_cost_basis.py first"
    return json.loads(BASIS_JSON.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def basis_rows():
    return _rows(BASIS_CSV)


@pytest.fixture(scope="module")
def reass():
    assert REASS.is_file(), "run build_wpb5_cost_reassessment.py first"
    return json.loads(REASS.read_text(encoding="utf-8"))


# --------------------------------------------------------------- the basis
def test_basis_covers_all_48_accepted_labels(basis, basis_rows):
    assert basis["accepted_states"] == 48
    assert basis["complete"] == 48
    assert basis["missing"] == 0
    keys = {(r["molecule"], r["state"]) for r in basis_rows}
    assert keys == {(m, s) for m in MOLS for s in SLOTS}


def test_basis_prices_the_leg_the_evidence_came_from(basis_rows):
    """The neutral M slot must be the M_tzvpd leg, never the TZVP M leg."""
    accepted = {(r["name"], r["slot"]): r["log_path"] for r in _rows(ENSEMBLE)
                if r["status"] == "ready" and r["member_role"] == "primary"}
    for r in basis_rows:
        path = accepted[(r["molecule"], r["state"])]
        leg = r["cohort_leg"]
        mol, state = leg.split("/")
        assert mol == r["molecule"]
        # the leg named in the basis is the leg the accepted log_path points at
        assert ("%s_%s" % (mol, state)) in path or ("%s/%s" % (mol, state)) in path, \
            (leg, path)
        # and the accepted M slot really is the TZVPD leg
        if r["state"] == "M":
            assert state == "M_tzvpd", (r["molecule"], state)


def test_no_accepted_row_is_priced_by_the_tzpv_m_leg(basis_rows):
    """The TZVP M legs are not part of the accepted label set."""
    assert not [r for r in basis_rows if r["cohort_leg"].endswith("/M")]


def test_every_row_declares_a_real_measure(basis_rows):
    allowed = {"sacct_TotalCPU", "refill_sacct_TotalCPU", "log_wallclock_x_nprocs"}
    for r in basis_rows:
        assert r["cost_status"] == "complete"
        assert r["measure"] in allowed
        assert float(r["core_hours"]) > 0.0
        # a wall-derived row must say so in its own note, not silently pass
        if r["measure"] == "log_wallclock_x_nprocs":
            assert "wall-derived" in r["note"]
            assert r["local_wall_core_hours"] == r["core_hours"]
        else:
            assert r["total_cpu_seconds"] != ""


def test_basis_never_edits_the_ledger(basis):
    assert basis["ledger_untouched"] is True
    # the ledger is still the legacy opt_numfreq tier it always was
    rows = _rows(LEDGER)
    assert rows and all(r["phase"] == "opt_numfreq" for r in rows)


def test_cluster_utilisation_makes_the_wall_fallback_an_upper_bound(basis):
    """TotalCPU / (wall x nprocs) near 1 -> wall x nprocs cannot understate cost."""
    u = basis["utilization"]
    assert u["n"] >= 30
    assert 0.8 < u["min"] <= u["mean"] <= 1.0


def test_local_and_cluster_measures_are_not_silently_equated(basis):
    cal = basis["local_vs_hpc_calibration"]
    assert cal["n_legs"] >= 8
    # the ratio is recorded precisely because it is NOT 1.0
    assert cal["ratio_min"] < 1.0
    ratios = [c["ratio_hpc_over_local"] for c in cal["legs"]]
    assert len(ratios) == cal["n_legs"]


def test_per_molecule_totals_sum_to_the_measured_total(basis):
    per = basis["per_molecule"]
    for key in ("four_state_leg_core_hours", "four_state_prep_core_hours",
                "four_state_label_core_hours"):
        assert all(v[key] is not None for v in per.values()), key
        total = sum(v[key] for v in per.values())
        costs = basis["costs"]
        want = {"four_state_leg_core_hours": costs["leg_sum_core_hours"],
                "four_state_prep_core_hours": costs["prep_sum_core_hours"],
                "four_state_label_core_hours": costs["label_sum_core_hours"]}[key]
        assert total == pytest.approx(want, abs=1e-5), key


def test_label_cost_is_the_sum_of_its_two_passes(basis, basis_rows):
    """A label costs the prep pass plus the evidence pass -- never just one."""
    for r in basis_rows:
        assert r["prep_status"] == "complete", (r["molecule"], r["state"])
        assert float(r["label_total_core_hours"]) == pytest.approx(
            float(r["core_hours"]) + float(r["prep_core_hours"]), abs=1e-6)
    assert basis["prep_pass"]["n_legs"] == 48
    assert basis["prep_pass"]["statuses"] == {"complete": 48}
    assert basis["costs"]["label_sum_core_hours"] == pytest.approx(
        basis["costs"]["leg_sum_core_hours"] + basis["costs"]["prep_sum_core_hours"],
        abs=1e-5)


def test_prep_pass_is_matched_to_the_cohort_geometry_source(basis_rows):
    """The prep run priced is the one the cohort manifest names as geometry_source."""
    for r in basis_rows:
        assert r["prep_opt_xyz"] == "work/wp2prod/%s/%s/%s_%s_opt.xyz" % (
            r["molecule"], r["cohort_leg"].split("/")[1],
            r["molecule"], r["cohort_leg"].split("/")[1])
        assert "MISMATCH" not in r["prep_note"]


def test_prep_pass_wall_values_are_labelled_wall_derived(basis):
    """The prep pass has no accounting record, and the basis says so."""
    pp = basis["prep_pass"]
    assert "log_wallclock_x_nprocs" in pp["measure"]
    assert "no accounting" in pp["measure"]
    # the upstream stage is recorded with its own magnitude, not silently ignored
    up = pp["upstream_pipeline"]
    assert up["attributed_here"] is False
    assert up["recorded_xTB_core_hours_for_48_states"] < 0.01
    assert "neither counted nor claimed to be zero" in up["still_unmeasured"]
    # and the single-point stage is named as NOT part of the label chain
    assert "orca_sp" in up["not_attributed_stage"]


# --------------------------------------------------- the re-assessment / G3
def test_complete_absolute_cost_moves_from_unassessable_to_assessable(reass):
    g3 = reass["g3_status"]
    assert g3["previous"] == "NOT_ASSESSABLE"
    assert g3["complete_absolute_cost"] == "ASSESSABLE"
    # but certification still does not follow from having a denominator
    assert g3["full_certification"] == "NOT_CERTIFIED"
    assert "no demonstrated advantage" in reass["quality_reference"]["note"].lower() \
        or reass["quality_reference"]["verdict_counts"]


def test_all_identifiability_cases_are_exact_on_the_measured_basis(reass):
    ident = reass["identifiability"]
    assert ident["all_exact"] is True
    for c in ident["cases"]:
        assert c["classification"]["verdict"] == "EXACT_COST_DIFFERENCE"
        assert not c["classification"]["unknown_components"]


def test_full_pool_cost_equals_the_sum_of_the_48_measured_labels(reass, basis):
    """Task B at n_T = n_pool pays every accepted label exactly once, both passes."""
    rows = _rows(RR / "cost_reassessment" / "cost_reprice_summary.csv")
    full = [r for r in rows if r["task"] == "B" and r["n_T"] == "12"]
    assert full
    for r in full:
        assert float(r["mean_total_core_hours"]) == pytest.approx(
            basis["costs"]["label_sum_core_hours"], abs=1e-5)
    # task A at full pool pays exactly the free pairs of all 12 molecules
    free = [r for r in rows if r["task"] == "A" and r["n_T"] == "12"]
    assert free
    for r in free:
        assert float(r["mean_labels_core_hours"]) == pytest.approx(
            reass["cost_range"]["prerequisite_core_hours"]["B"], abs=1e-5)


def test_label_free_acquisition_spends_the_same_on_both_sides(reass):
    """random/diversity cannot be steered by a model, so cost must be identical."""
    for p in reass["paired_cost"]:
        assert p["pairs"] > 0
        if p["acquisition"] in ("random", "diversity"):
            assert p["cost_identical_across_variants"] is True
            assert abs(p["mean_d_total_core_hours"]) < 1e-9


def test_cost_can_only_differ_through_model_driven_acquisition(reass):
    differing = {(p["task"], p["acquisition"]) for p in reass["paired_cost"]
                 if not p["cost_identical_across_variants"]}
    assert differing
    assert all(acq in ("uncertainty", "ranking_aware") for _t, acq in differing)


def test_focus_band_is_4_to_9_and_exhaustion_is_excluded(reass):
    focus = {p["n_T"] for p in reass["paired_cost_focus_band"]}
    assert focus == set(range(4, 10))
    exhausted = [p for p in reass["paired_cost"] if p["n_T"] == 12]
    assert exhausted and all(p["cost_identical_across_variants"] for p in exhausted)


def test_price_range_spanning_the_pool_is_reported(reass):
    cr = reass["cost_range"]
    lo, hi = cr["free_pair_min_max"]
    assert hi > 10 * lo, "the pool spans more than an order of magnitude in price"
    assert cr["prerequisite_core_hours"]["A"] == 0.0
    assert cr["prerequisite_core_hours"]["B"] > 0.0


# ------------------------------------------------------- builder behaviour
def test_refill_order_maps_array_indices_not_cohort_ordinals():
    """Regression: the refill array is flat, so element i is REFILL_ORDER[i]."""
    m = _load("anfreq_cost_basis", "scripts/production/analysis/build_anfreq_cost_basis.py")
    assert len(m.REFILL_ORDER) == 15
    assert len(set(m.REFILL_ORDER)) == 15
    assert m.REFILL_ORDER[0] == ("EC", "LiM_plus")
    assert m.REFILL_ORDER.index(("GBL", "M")) == 14
    # the cohort ordinal of EC/LiM_plus is 18, NOT its refill index 0
    idx = {(mol, st): i for i, (mol, st) in enumerate(
        (a, b) for a in m.MOLS for b in m.STATES)}
    assert idx[("EC", "LiM_plus")] == 18
    assert idx[("EC", "LiM_plus")] != m.REFILL_ORDER.index(("EC", "LiM_plus"))


def test_corrective_batch_targets_the_m_tzvpd_legs():
    """Batch 2 must cover exactly the four accepted neutral legs, at TZVPD."""
    m = _load("anfreq_cost_basis", "scripts/production/analysis/build_anfreq_cost_basis.py")
    assert m.MTZVPD_ORDER == [("PC", "M_tzvpd"), ("DME", "M_tzvpd"),
                              ("DOL", "M_tzvpd"), ("GBL", "M_tzvpd")]
    # none of them is the TZVP M leg batch 1 wrongly measured
    assert not [k for k in m.MTZVPD_ORDER if k[1] == "M"]


def test_only_one_row_is_still_wall_derived(basis, basis_rows):
    """After the corrective batch the TMP rescue leg is the only wall-derived row."""
    wall = [r for r in basis_rows if r["measure"] == "log_wallclock_x_nprocs"]
    assert len(wall) == 1
    assert (wall[0]["molecule"], wall[0]["accepted_run_provenance"]) == \
        ("TMP", "wp2prod_rescue")
    assert basis["by_measure"].get("log_wallclock_x_nprocs") == 1


def test_mistargeted_tzpv_measurements_are_kept_out_of_the_totals(basis, basis_rows):
    """Batch 1's TZVP M runs are recorded, but must not enter any molecule total."""
    extras = basis["refill_legs_not_in_basis"]
    assert len(extras) == 4
    assert all(e["in_accepted_label_set"] is False for e in extras)
    assert {(e["molecule"], e["leg_state"]) for e in extras} == \
        {(m, "M") for m in ("PC", "DME", "DOL", "GBL")}
    # and no basis row is priced by them
    assert not [r for r in basis_rows if r["cohort_leg"].endswith("/M")]
