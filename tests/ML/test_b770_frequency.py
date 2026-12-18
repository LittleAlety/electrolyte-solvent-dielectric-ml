"""Frequency acceptance must preserve incomplete outputs and soft imaginary modes."""

import importlib.util
from pathlib import Path

import pytest

MODULE = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML") / "scripts/b770_geometry_remediation/collect_frequency.py"
SPEC = importlib.util.spec_from_file_location("b770_frequency", MODULE)
FREQUENCY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(FREQUENCY)


def spectrum(values, normal=True):
    rows = "\n".join(f"{i}: {value:.2f} cm**-1" for i, value in enumerate(values))
    ending = "ORCA TERMINATED NORMALLY" if normal else ""
    return f"VIBRATIONAL FREQUENCIES\n{rows}\nNORMAL MODES\n{ending}"


@pytest.mark.parametrize(
    ("values", "normal", "status"),
    [
        ([0.0] * 6 + [25.0, 100.0, 300.0], True, "NUMERICAL_MINIMUM_SCREEN_PASS"),
        ([0.0] * 6 + [-21.0, 100.0, 300.0], True, "REJECTED_IMAGINARY_MODE"),
        ([0.0] * 6 + [-5.0, 100.0, 300.0], True, "REQUIRES_SOFT_MODE_REVIEW"),
        ([0.0] * 6 + [100.0], True, "INCOMPLETE_FREQUENCY_LIST"),
        ([0.0] * 6 + [25.0, 100.0, 300.0], False, "INCOMPLETE_OR_ABNORMAL_LOG"),
    ],
)
def test_frequency_evidence(values, normal, status):
    assert FREQUENCY.parse_frequencies(spectrum(values, normal), 3)["status"] == status


def test_normal_termination_alone_has_no_frequency_evidence():
    result = FREQUENCY.parse_frequencies("ORCA TERMINATED NORMALLY", 3)
    assert result["status"] == "MISSING_FREQUENCY_SECTION"


def test_archived_compressed_range_keeps_all_pending_tasks():
    accounting = (
        "4821687_[7-9%1]|PENDING|0:0\n"
        "4821687_8|RUNNING|0:0\n"
        "4821687_4|PENDING|0:0\n"
        "4830935_1|COMPLETED|0:0"
    )
    assert FREQUENCY.array_states(accounting, "4821687", 9) == {
        "4": ["PENDING", "0:0"],
        "7": ["PENDING", "0:0"],
        "8": ["RUNNING", "0:0"],
        "9": ["PENDING", "0:0"],
    }


@pytest.mark.parametrize(
    ("state", "exit_code", "identity_ok", "expected"),
    [
        ("COMPLETED", "0:0", True, "NUMERICAL_MINIMUM_SCREEN_PASS"),
        ("TIMEOUT", "0:0", True, "REVIEW_SCHEDULER_EXIT"),
        ("COMPLETED", "1:0", True, "REVIEW_SCHEDULER_EXIT"),
        ("COMPLETED", "0:0", False, "REVIEW_REMOTE_INPUT_IDENTITY"),
    ],
)
def test_numerical_pass_requires_completed_job_and_matching_remote_inputs(
    state, exit_code, identity_ok, expected,
):
    assert FREQUENCY.terminal_screen(
        "NUMERICAL_MINIMUM_SCREEN_PASS", state, exit_code, identity_ok,
    ) == expected
