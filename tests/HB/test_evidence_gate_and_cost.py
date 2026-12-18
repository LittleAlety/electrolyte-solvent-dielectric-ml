"""Tests for the 2026-10-27 ruling's minimum checklist (evidence gate + cost).

The ruling names EIGHT minimum cases; each maps to one test below:

 1. preflight STALE -> HOLD
 2. a submission attempt with an unclear response -> RECONCILE (never resubmit)
 3. Slurm COMPLETED but no QC yet -> FETCH/QC path (still work to do)
 4. QC failed but evidence complete -> settlement proceeds (limitation report)
 5. one array element's cost record missing -> settlement refused, not zero
 6. parent array + .batch records -> no double billing
 7. duplicate record for the same element -> refuse simple addition
 8. DMC / a third task / a reserve start mixed in -> refuse BEFORE submission
"""

from __future__ import annotations

import importlib.util
import json
import os
import pathlib
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
#: RED tamper-proofing: sandbox copies override the real dir via this env var,
#: so the tests exercise the TAMPERED copy instead of the production file
#: (which stays byte-identical on disk throughout the RED run).
PROD = Path(os.environ.get("WP_PRODUCTION_DIR",
                           REPO / "scripts" / "wp_production"))
sys.path.insert(0, str(PROD))


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, PROD / rel)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m          # dataclasses resolves cls.__module__ via this
    spec.loader.exec_module(m)
    return m


EG = _load("evidence_gate", "evidence_gate.py")
CS = _load("batch_cost_settlement", "batch_cost_settlement.py")


#: tests that need the REAL repo tree (activation json / candidates csv / the
#: real package) cannot run against a sandbox copy whose REPO-relative paths
#: land in the temp dir -- skip them there (RED only needs the pure guards).
_IN_SANDBOX = bool(os.environ.get("WP_PRODUCTION_DIR"))


def _evidence(**kw):
    base = dict(preflight_ok=True, authorization_bound=True, package_verified=True,
                budget_reserved=True, submission_status="absent",
                job_mapping_verified=True, terminal_states_verified=True,
                artifacts_verified=True, qc_results_complete=True,
                cost_settled=True, downstream_checks_ok=True,
                # audit F-4: no optimistic default -- tests must pass it
                # explicitly the way a real adapter (calling
                # batch_is_exactly_activated) would
                batch_tasks_exactly_activated=True)
    base.update(kw)
    return EG.Evidence(**base)


def test_forgotten_activation_field_fails_closed():
    """F-4: omitting batch_tasks_exactly_activated must HOLD, never pass."""
    fields = dict(preflight_ok=True, authorization_bound=True,
                  package_verified=True, budget_reserved=True,
                  submission_status="absent", job_mapping_verified=True,
                  terminal_states_verified=True, artifacts_verified=True,
                  qc_results_complete=True, cost_settled=True,
                  downstream_checks_ok=True)
    e = EG.Evidence(**fields)          # keyword omitted -> default False
    assert e.batch_tasks_exactly_activated is False
    assert EG.next_action(e) is EG.NextAction.HOLD


# ---- 1. preflight STALE -> HOLD ---------------------------------------------
def test_preflight_stale_blocks_submission():
    assert EG.next_action(_evidence(preflight_ok=False)) is EG.NextAction.HOLD


def test_all_gates_ready_then_submit_once():
    e = _evidence(submission_status="absent", downstream_checks_ok=False,
                  cost_settled=False, qc_results_complete=False,
                  artifacts_verified=False, terminal_states_verified=False,
                  job_mapping_verified=False)
    assert EG.next_action(e) is EG.NextAction.SUBMIT_ONCE
    # everything done (a SUBMITTED batch that reached the end of the chain)
    assert EG.next_action(_evidence(submission_status="submitted")) \
        is EG.NextAction.REPORT


# ---- 2. unclear submission response -> RECONCILE, never resubmit -----------
@pytest.mark.parametrize("status", ["submitting", "submit_failed", "unknown"])
def test_unclear_submission_reconciles_never_resubmits(status):
    assert EG.next_action(_evidence(submission_status=status)) \
        is EG.NextAction.RECONCILE


# ---- 3. COMPLETED but no QC yet -> fetch / run QC --------------------------
def test_completed_without_artifacts_then_fetch_then_qc():
    e = _evidence(submission_status="submitted", artifacts_verified=False)
    assert EG.next_action(e) is EG.NextAction.FETCH
    e2 = _evidence(submission_status="submitted", artifacts_verified=True,
                   qc_results_complete=False)
    assert EG.next_action(e2) is EG.NextAction.QC


def test_not_terminal_yet_then_wait():
    assert EG.next_action(
        _evidence(submission_status="submitted", terminal_states_verified=False)) \
        is EG.NextAction.WAIT


# ---- 4. QC failed but evidence complete -> settle + report, never retry -----
def test_qc_failed_still_settles_and_reports():
    """qc_results_complete means every leg HAS a verdict, not that it passed."""
    e = _evidence(submission_status="submitted",
                  qc_results_complete=True,   # explicit FAILING verdicts count
                  cost_settled=False)
    assert EG.next_action(e) is EG.NextAction.SETTLE
    assert EG.next_action(_evidence(submission_status="submitted")) \
        is EG.NextAction.REPORT


# ---- 5. missing cost record refuses settlement ------------------------------
def test_missing_cost_record_refuses_not_zero():
    rows = [{"JobIDRaw": "1_0", "AllocCPUS": "4", "ElapsedRaw": "3610"}]
    with pytest.raises(ValueError, match="MISSING"):
        CS.allocated_core_hours(rows, expected_job_ids=["1_0", "1_1"])


# ---- 6. parent array / .batch / .extern rows are not double-billed ----------
def test_parent_and_batch_rows_not_billed():
    rows = [
        {"JobIDRaw": "1",     "AllocCPUS": "4", "ElapsedRaw": "99999"},  # parent
        {"JobIDRaw": "1_0",   "AllocCPUS": "4", "ElapsedRaw": "3610"},
        {"JobIDRaw": "1_0.b", "AllocCPUS": "4", "ElapsedRaw": "3610"},   # .batch
        {"JobIDRaw": "1_0.e", "AllocCPUS": "4", "ElapsedRaw": "3610"},   # .extern
    ]
    total = CS.allocated_core_hours(rows, expected_job_ids=["1_0"])
    assert total == Decimal("4") * Decimal(3610) / Decimal(3600)


# ---- 7. duplicate record for the same element -> refuse ---------------------
def test_duplicate_record_refuses_simple_addition():
    rows = [
        {"JobIDRaw": "1_0", "AllocCPUS": "4", "ElapsedRaw": "10"},
        {"JobIDRaw": "1_0", "AllocCPUS": "4", "ElapsedRaw": "10"},
    ]
    with pytest.raises(ValueError, match="重复调度记录"):
        CS.allocated_core_hours(rows, expected_job_ids=["1_0"])


# ---- 8. batch must be EXACTLY the two activated tasks ------------------------
def test_third_task_or_dmc_mixed_in_refused(tmp_path):
    if _IN_SANDBOX:
        pytest.skip("repo-tree fixtures are not available in the RED sandbox")
    # 2026-11-02: two batches exist; this fixture is the dol_ec_recovery_v1 package,
    # so the precondition must be that batch's own two starts, not the union.
    doc = EG.activation_doc_for_package("dol_ec_recovery_v1")
    assert doc is not None
    act = EG.activation_member_keys(doc)
    assert len(act) == 2
    # build a fake package dir whose tasks.txt carries a DMC task
    pkg = tmp_path / "dol_ec_recovery_v1"
    (pkg / "tasks").mkdir(parents=True)
    keys = set(act) | {("DMC", "LiM_2plus", "tors_9_0_1_2")}
    lines = ["tasks/%s/%s__%s" % k for k in keys]
    (pkg / "tasks.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert EG.batch_is_exactly_activated(pkg) is False
    # and the gate holds on it
    assert EG.next_action(
        _evidence(batch_tasks_exactly_activated=False)) is EG.NextAction.HOLD


def test_slot_mismatch_refused(tmp_path):
    """F-3: same name+seed, WRONG slot must fail the three-way check."""
    if _IN_SANDBOX:
        pytest.skip("repo-tree fixtures are not available in the RED sandbox")
    # 2026-11-02: two batches exist; this fixture is the dol_ec_recovery_v1 package,
    # so the precondition must be that batch's own two starts, not the union.
    doc = EG.activation_doc_for_package("dol_ec_recovery_v1")
    assert doc is not None
    act = EG.activation_member_keys(doc)
    assert len(act) == 2
    pkg = tmp_path / "dol_ec_recovery_v1"
    (pkg / "tasks").mkdir(parents=True)
    lines = []
    for (name, slot, seed) in act:
        lines.append("tasks/%s/%s__%s" % (name, "M_plus", seed))  # wrong slot
    (pkg / "tasks.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert EG.batch_is_exactly_activated(pkg) is False


def test_malformed_tasks_txt_returns_false(tmp_path):
    """F-9: a malformed row fails closed (False), never raises IndexError."""
    if _IN_SANDBOX:
        pytest.skip("repo-tree fixtures are not available in the RED sandbox")
    pkg = tmp_path / "dol_ec_recovery_v1"
    (pkg / "tasks").mkdir(parents=True)
    (pkg / "tasks.txt").write_text(
        "tasks/DOL/LiM_2plus__p4_02_ring_pucker_twist nosep\n", encoding="utf-8")
    assert EG.batch_is_exactly_activated(pkg) is False


def test_mixed_batch_with_inflight_attempt_still_holds():
    """B-section order pin: mixing + submitting/submitted -> HOLD not RECONCILE."""
    for status in ("submitting", "submitted", "unknown"):
        assert EG.next_action(
            _evidence(submission_status=status,
                      batch_tasks_exactly_activated=False)) is EG.NextAction.HOLD


def test_only_absent_can_submit_once():
    """B-2b: no non-absent status may ever reach SUBMIT_ONCE."""
    for status in ("rejected", "Rejected", "complete", "", "SUBMITTED",
                   "absent "):
        assert EG.next_action(
            _evidence(submission_status=status)) is EG.NextAction.HOLD


def test_real_batch_is_exactly_the_two_activated():
    if _IN_SANDBOX:
        pytest.skip("real package is not reachable from the RED sandbox")
    pkg = REPO / "work" / "dol_ec_recovery_v1"
    if not pkg.is_dir():
        pytest.skip("machine-local work/ layer absent in this checkout")
    assert EG.batch_is_exactly_activated(pkg) is True


# ---- sacct parsing helpers ----------------------------------------------------
def test_parse_sacct_rows_and_elapsedraw():
    text = ("JobIDRaw|State|AllocCPUS|ElapsedRaw\n"
            "3782517_0|COMPLETED|4|3848\n")
    rows = CS.parse_sacct_rows(text)
    assert rows[0]["JobIDRaw"] == "3782517_0"
    assert CS.allocated_core_hours(rows, ["3782517_0"]) == Decimal("3848") * 4 / 3600
    assert CS.parse_elapsed_raw("01:04:08") == 3848
    assert CS.parse_elapsed_raw("1-02:03:04") == 93784


def test_negative_elapsed_raw_refused():
    with pytest.raises(ValueError):
        CS.parse_elapsed_raw("-5")


def test_terminal_state_verifier():
    if _IN_SANDBOX:
        pytest.skip("pure-guard test needs TERMINAL_STATES from the real submitter")
    rows = [{"JobIDRaw": "9_0", "State": "COMPLETED"},
            {"JobIDRaw": "9_1", "State": "RUNNING"}]
    assert EG.sacct_terminal_states(rows, ["9_0", "9_1"]) == {}   # still running
    rows2 = [{"JobIDRaw": "9_0", "State": "COMPLETED"},
             {"JobIDRaw": "9_1", "State": "FAILED"}]
    assert EG.sacct_terminal_states(rows2, ["9_0", "9_1"]) == \
        {"9_0": "COMPLETED", "9_1": "FAILED"}
    # a subset of expected ids present + terminal IS a valid terminal map for
    # that subset; the INCOMPLETE-set refusal is the first case (["9_0","9_1"]
    # with only 9_0 present), not this one
    assert EG.sacct_terminal_states(rows2, ["9_0"]) == {"9_0": "COMPLETED"}
    # a missing element inside a larger expectation refuses (incomplete set)
    assert EG.sacct_terminal_states([{"JobIDRaw": "9_0", "State": "COMPLETED"}],
                                    ["9_0", "9_1"]) == {}
    # ---- audit F-1/F-2 fixes: white-list + normalisation ------------------
    # CANCELLED (bare) IS terminal now (project settled 3747724 as 0-CH)
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "9_0", "State": "CANCELLED"}], ["9_0"]) == \
        {"9_0": "CANCELLED"}
    # 'CANCELLED by 59540' normalises to the same verdict as bare CANCELLED
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "9_0", "State": "CANCELLED by 59540"}], ["9_0"]) == \
        {"9_0": "CANCELLED"}
    # PENDING+ / RUNNING+ (sacct truncation marker) stays non-terminal
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "9_0", "State": "PENDING+"}], ["9_0"]) == {}
    # unknown states fail CLOSED now (white-list), never fabricated terminal
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "9_0", "State": "WEIRD_STATE"}], ["9_0"]) == {}
    # -----------------------------------------------------------------------
    # slot-blindness fix (F-3): same name+seed but the wrong SLOT must fail
    act = EG.activation_member_keys()
    assert all(len(k) == 3 for k in act), "keys must be (name, slot, seed)"


# ---- audit F-6/F-7/F-8 fixes: controlled refusals, legal zero, Elapsed form --
def test_missing_columns_raise_project_valueerror_not_keyerror():
    """F-6: a row lacking AllocCPUS must be a project ValueError, not KeyError."""
    rows = [{"JobIDRaw": "1_0", "State": "COMPLETED", "ElapsedRaw": "10"}]
    with pytest.raises(ValueError, match="MISSING_COLUMNS"):
        CS.allocated_core_hours(rows, expected_job_ids=["1_0"])


def test_invalid_elapsedraw_gets_project_message():
    rows = [{"JobIDRaw": "1_0", "AllocCPUS": "4", "ElapsedRaw": "Invalid"}]
    with pytest.raises(ValueError, match="非法费用字段"):
        CS.allocated_core_hours(rows, expected_job_ids=["1_0"])


def test_zero_alloc_zero_elapsed_is_legal_zero_ch():
    """F-7: cancelled-before-start (3747724 shape) settles as a legal 0 CH."""
    rows = [{"JobIDRaw": "1_0", "AllocCPUS": "0", "ElapsedRaw": "0"}]
    assert CS.allocated_core_hours(rows, expected_job_ids=["1_0"]) == Decimal("0")


def test_pretty_elapsed_form_used_when_raw_absent():
    """F-8: the billing path reuses parse_elapsed_raw for the Elapsed column."""
    rows = [{"JobIDRaw": "1_0", "AllocCPUS": "4", "Elapsed": "01:04:08"}]
    assert CS.allocated_core_hours(rows, expected_job_ids=["1_0"]) == \
        Decimal(4) * Decimal(3848) / Decimal(3600)


def test_negative_elapsed_component_refused():
    with pytest.raises(ValueError):
        CS.parse_elapsed_raw("1--2:03:04")
    with pytest.raises(ValueError):
        CS.parse_elapsed_raw("-01:00:00")


def test_alloc_cpu_decimal_string_accepted():
    """C-7: '4.0' should not crash with a bare int() message."""
    rows = [{"JobIDRaw": "1_0", "AllocCPUS": "4.0", "ElapsedRaw": "3600"}]
    assert CS.allocated_core_hours(rows, expected_job_ids=["1_0"]) == \
        Decimal("4.0")


# ---- pure-guard pins for the RED sandbox (no repo fixtures needed) -----------
def test_mixed_batch_gate_pin_pure():
    """Pure pin for the mixing refusal: batch_tasks_exactly_activated=False
    drives next_action to HOLD regardless of any other field (RED target)."""
    assert EG.next_action(_evidence(batch_tasks_exactly_activated=False,
                                    submission_status="submitted",
                                    downstream_checks_ok=True)) \
        is EG.NextAction.HOLD


def test_unknown_state_is_not_terminal_pure():
    """Pure pin for the F-1 white-list: WEIRD_STATE / PENDING+ / bare CANCELLED."""
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "7_0", "State": "WEIRD_STATE"}], ["7_0"]) == {}
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "7_0", "State": "PENDING+"}], ["7_0"]) == {}
    assert EG.sacct_terminal_states(
        [{"JobIDRaw": "7_0", "State": "CANCELLED"}], ["7_0"]) == {"7_0": "CANCELLED"}


# ---- per-element settlement (2026-10-28 measured swap) ----------------------
#: verbatim sacct for the reopt array.  JobIDRaw is NOT the element id: the two
#: raw ids are CROSSED (element 0 -> 3791417, element 1 -> 3791416).  The batch
#: was hand-settled with the legs SWAPPED and the total looked right because
#: 810+1004 is symmetric -- these pins exist so that can never recur.
_REOPT_SACCT = "\n".join([
    "JobIDRaw|JobID|State|ExitCode|AllocCPUS|ElapsedRaw",
    "3791417|3791416_0|COMPLETED|0:0|4|810",
    "3791417.bat+|3791416_0.b+|COMPLETED|0:0|4|810",
    "3791417.ext+|3791416_0.e+|COMPLETED|0:0|4|810",
    "3791416|3791416_1|COMPLETED|0:0|4|1004",
    "3791416.bat+|3791416_1.b+|COMPLETED|0:0|4|1004",
    "3791416.ext+|3791416_1.e+|COMPLETED|0:0|4|1004",
])
_REOPT_TASKS = ["tasks/DOL/LiM_2plus__p4_02_ring_pucker_twist",
                "tasks/EC/LiM_2plus__p4_02_ring_pucker_twist"]


def _reopt_rows():
    return CS.parse_sacct_rows(_REOPT_SACCT)


def test_per_element_uses_the_slurm_element_not_the_raw_id():
    """DOL is element 0 (raw 3791417, 810 s -> 0.900000 CH);
    EC is element 1 (raw 3791416, 1004 s -> 1.115556 CH).
    The swap this pins: the first settlement had them the other way round."""
    legs = CS.per_element_core_hours(_reopt_rows(), "3791416", _REOPT_TASKS)
    assert [l["slurm_element"] for l in legs] == ["3791416_0", "3791416_1"]
    assert [l["job_id_raw"] for l in legs] == ["3791417", "3791416"]
    assert legs[0]["core_hours"] == Decimal("0.9")            # DOL, 810 s
    assert legs[1]["core_hours"] == Decimal("1.115555555555555555555555556")


def test_per_element_is_order_invariant():
    """Shuffling the sacct rows must not move a single charge between legs."""
    rows = _reopt_rows()
    assert CS.per_element_core_hours(rows, "3791416", _REOPT_TASKS) == \
        CS.per_element_core_hours(list(reversed(rows)), "3791416", _REOPT_TASKS)


def test_per_element_refuses_a_missing_element():
    rows = [r for r in _reopt_rows() if r["JobID"] != "3791416_1"]
    with pytest.raises(ValueError, match="MISSING"):
        CS.per_element_core_hours(rows, "3791416", _REOPT_TASKS)


def test_per_element_refuses_a_duplicate_terminal_record():
    rows = _reopt_rows() + [r for r in _reopt_rows() if r["JobID"] == "3791416_0"]
    with pytest.raises(ValueError, match="重复终态记录"):
        CS.per_element_core_hours(rows, "3791416", _REOPT_TASKS)


def test_per_element_ignores_batch_and_extern_children():
    """The .batch/.extern rows repeat the same allocation; counting them would
    treble the charge (6.046667 instead of 2.015556)."""
    legs = CS.per_element_core_hours(_reopt_rows(), "3791416", _REOPT_TASKS)
    assert sum(l["core_hours"] for l in legs) == Decimal("2.015555555555555555555555556")


def test_per_element_still_charges_a_failed_element():
    rows = [dict(r) for r in _reopt_rows() if r["JobID"] in ("3791416_0", "3791416_1")]
    rows[0]["State"] = "FAILED"
    legs = CS.per_element_core_hours(rows, "3791416", _REOPT_TASKS)
    assert legs[0]["core_hours"] == Decimal("0.9")            # failure is not free
    assert legs[1]["core_hours"].quantize(Decimal("0.000001")) == Decimal("1.115556")


# ---- 9b. 2026-11-02: batches assert their own size, and cannot be cross-mixed ----
def _batch_docs():
    return {d.get("batch"): d for d in EG.activation_documents()}


def test_each_batch_asserts_its_own_size():
    """An extra leg inside one batch file must be an ERROR, never a silent widening.

    Before the split, the v1 file held 4 starts while declaring max_legs=2 -- the
    invariant was already false and every "exactly two" check was reading the union.
    """
    docs = _batch_docs()
    v2 = docs["ec_recovery_v2"]
    broken = dict(v2)
    broken["activated"] = list(v2["activated"]) + [dict(v2["activated"][0], leaf="ec_v2_extra")]
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td) / "recovery_start_activation_v2_extraleg.json"
        p.write_text(json.dumps(broken), encoding="utf-8")
        out = subprocess.run(
            [sys.executable, "-X", "utf8", "-c",
             "import sys,json;sys.path.insert(0,%r);import build_production_ensemble_manifest as m;"
             "m.ACTIVATION_DIR=__import__('pathlib').Path(%r);"
             "m.P4V2_ACTIVATION=__import__('pathlib').Path(%r);"
             "m.merged_activation()" % (str(REPO / "scripts" / "wp_production"), td, str(p))],
            capture_output=True, text=True, encoding="utf-8", errors="replace")
        assert out.returncode != 0, out.stdout
        assert "must name exactly" in (out.stderr or "") + (out.stdout or "")


def test_a_v2_package_is_judged_against_its_own_batch_only(tmp_path):
    """A package from one batch can never be validated by another batch's keys."""
    v1 = EG.activation_doc_for_package("dol_ec_recovery_v1")
    v2 = EG.activation_doc_for_package("hpc_ec_recovery_v2_p4_authorized_20261029")
    assert v1 is not None and v2 is not None and v1 is not v2
    assert EG.activation_member_keys(v1) != EG.activation_member_keys(v2)
    # the v2 package carrying the v1 task list must be refused
    pkg = tmp_path / "hpc_ec_recovery_v2_p4_authorized_20261029"
    (pkg / "tasks").mkdir(parents=True)
    lines = ["tasks/%s/%s__%s" % k for k in EG.activation_member_keys(v1)]
    (pkg / "tasks.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert EG.batch_is_exactly_activated(pkg) is False


def test_unknown_package_dir_is_refused(tmp_path):
    """A third, unauthorised package dir must not inherit any batch's authorisation."""
    pkg = tmp_path / "hpc_someone_elses_package"
    (pkg / "tasks").mkdir(parents=True)
    (pkg / "tasks.txt").write_text(
        "tasks/EC/LiM_2plus__ec_v2_p4\n", encoding="utf-8")
    assert EG.batch_is_exactly_activated(pkg) is False


def test_profile_and_cap_are_declared_per_batch():
    """A profile/cap swap is visible in the registry instead of silently accepted.

    dol_ec_recovery_v1 was authorised under the 12h production profile; the 2026-10-29
    EC campaign under a 4h / 32-CH cap.  Each document must declare its own, so a leg
    cannot borrow another batch's more generous envelope.
    """
    docs = _batch_docs()
    v1, v2 = docs["dol_ec_recovery_v1"], docs["ec_recovery_v2"]
    assert v1["resource_profile"] == "orca_production_12h_v1"
    assert v2["resource_profile"] == "orca_production_4h_v1"
    for entry in v2["activated"]:
        assert entry["resource_profile"] == "orca_production_4h_v1"
        assert int(entry["budget_cap_core_hours"]) == 32
    for entry in v1["activated"]:
        assert entry.get("resource_profile", v1["resource_profile"]) == "orca_production_12h_v1"
