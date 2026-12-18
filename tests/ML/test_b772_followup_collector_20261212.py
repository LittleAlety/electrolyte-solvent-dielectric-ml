"""Versioned collector keeps cancellations operational and inputs immutable."""
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("ML")
sys.path.insert(0, str(ROOT / "scripts/b772_multiconformer_orca"))
import collect_live_followup_20261212 as collector

spec = importlib.util.spec_from_file_location("collector_fixtures", ROOT / "tests/test_b772_followup_collector.py")
fixtures = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixtures)


def test_cancelled_zero_exit_and_even_positive_frequencies_never_pass(tmp_path):
    inputs, receipt, files = fixtures.fixture(tmp_path)
    original = fixtures.Bridge(files)

    def bridge(operation, command, *args):
        if operation == "run" and command.startswith("sacct "):
            return "4910235_[1-12%2]|CANCELLED by 59540|0:0\n"
        return original(operation, command, *args)

    result = collector.collect(inputs, receipt, tmp_path / "recovery", bridge)
    assert result["denominator"] == 12
    assert result["statuses"] == {"CANCELLED_OPERATIONAL": 12}
    assert all(r["scheduler_state"] == "CANCELLED by 59540" and r["exit_code"] == "0:0" for r in result["runs"])
    assert result["runs"][0]["numerical_status"] == "NUMERICAL_MINIMUM_SCREEN_PASS"
    assert result["runs"][-1]["missing_terminal_files"] == ["job.hess", "job.out", "job.xyz"]
    assert all(r["scientific_admission"] == "NOT_EVALUATED" for r in result["runs"])


def test_missing_full_accounting_stops_before_archive_or_download(tmp_path):
    inputs, receipt, files = fixtures.fixture(tmp_path)
    original = fixtures.Bridge(files)

    def bridge(operation, command, *args):
        if operation == "run" and command.startswith("sacct "):
            return "4910235_[1-11%2]|CANCELLED by 59540|0:0\n"
        return original(operation, command, *args)

    with pytest.raises(ValueError, match="Missing full array denominator"):
        collector.collect(inputs, receipt, tmp_path / "recovery", bridge)
    assert original.downloads == [] and not (tmp_path / "recovery").exists()


@pytest.mark.parametrize("kind", ["corrupt", "input", "helper"])
def test_byte_or_helper_drift_is_failclosed(tmp_path, monkeypatch, kind):
    inputs, receipt, files = fixtures.fixture(tmp_path)
    if kind == "input":
        (inputs / "salt_1/job.inp").write_bytes(b"changed")
    elif kind == "helper":
        original = Path.read_bytes
        target = ROOT / "scripts/b770_geometry_remediation/collect_frequency.py"
        monkeypatch.setattr(Path, "read_bytes", lambda p: original(p) + b"changed" if p.resolve() == target else original(p))
    with pytest.raises(ValueError):
        collector.collect(inputs, receipt, tmp_path / "recovery", fixtures.Bridge(files, corrupt=kind == "corrupt"))
