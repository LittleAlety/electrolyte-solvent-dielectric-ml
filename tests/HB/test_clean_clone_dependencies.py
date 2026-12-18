"""Step 12: a missing machine-local work/ layer must refuse, not degrade silently.

``work/`` is gitignored, so a clean checkout has none of it.  Measured before the
fix (simulated clean clone):

* the cost-by-family builder returned **0 rows silently** -- an empty ledger is
  not "no cost recorded", it is a skipped dependency;
* the coverage exclusion source returned an **empty set silently** -- which
  re-admits refused/cancelled members as fresh work (the very defect fixed one
  round earlier).

The plan's words: "依赖必须显式，缺失不能被静默跳过".  Both must refuse, and both
must keep working when the layer IS present.
"""
from _prod_paths import PROD_DIR, prod_script

import importlib.util
import sys
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
PROD = PROD_DIR
sys.path.insert(0, str(PROD))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, PROD / (name + ".py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---- the refusal ----------------------------------------------------------

def test_the_cost_builder_refuses_a_checkout_without_packages(tmp_path, monkeypatch):
    m = _load("build_ensemble_cost_by_family")
    monkeypatch.setattr(m, "REPO", tmp_path)          # no work/ at all
    with pytest.raises(SystemExit) as exc:
        m.build_rows()
    assert "REFUSING" in str(exc.value)
    assert "silent skip" in str(exc.value)


def test_the_probe_exclusion_source_refuses_a_missing_layer(tmp_path, monkeypatch):
    m = _load("build_coverage_reviews")
    monkeypatch.setattr(m, "REPO", tmp_path)
    with pytest.raises(SystemExit) as exc:
        m._rejected_probe_members()
    assert "REFUSING" in str(exc.value)
    assert "re-admit" in str(exc.value)


def test_the_budget_accounting_refuses_a_missing_layer(tmp_path, monkeypatch):
    """The worst case: it would print '0.0/600 core-hours', a concrete false number."""
    m = _load("build_recovery_budget_accounting")
    monkeypatch.setattr(m, "REPO", tmp_path)
    with pytest.raises(SystemExit) as exc:
        m.collect()
    assert "REFUSING" in str(exc.value)
    assert "0.0 core-hours would state that nothing was spent" in str(exc.value)


def test_the_budget_accounting_still_reports_the_real_figure():
    if not (__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB") / "work" / "wp2prod").is_dir():
        pytest.skip(
            "the machine-local work/ layer (gitignored) is absent in this checkout; "
            "this test pins the dev-tree figure, the refusal side is covered by "
            "the sibling clean-clone tests",
        )
    m = _load("build_recovery_budget_accounting")
    doc = m.collect()
    # measured: the batch total is 186.9933... core-hours (printed as 187.0/600)
    assert doc["batch_total"] == pytest.approx(186.99, abs=0.01), doc.get("batch_total")
    assert doc["batch_total"] > 100, "a real spend must not look like nothing"


# ---- normal behaviour is unchanged ---------------------------------------

def test_the_cost_builder_still_builds_from_the_real_layer():
    if not (__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB") / "work" / "wp2prod").is_dir():
        pytest.skip(
            "the machine-local work/ layer (gitignored) is absent in this checkout; "
            "this test pins the dev-tree figure, the refusal side is covered by "
            "the sibling clean-clone tests",
        )
    m = _load("build_ensemble_cost_by_family")
    rows = m.build_rows()
    # 190 was the figure when this pin was written; real runs keep landing in the
    # machine-local layer (2026-10-27: the DOL/EC reopt batch and the frontier
    # single point for the new member), so the row count GROWS.  The durable
    # invariants are "never shrinks below the recorded figure" and "one row per
    # job identity" -- pinning the exact literal would fail on every new run.
    assert len(rows) >= 190, len(rows)
    assert len({r["job_identity"] for r in rows}) == len(rows)


def test_the_probe_exclusion_source_still_lists_the_refusals():
    if not (__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB") / "work" / "wp2prod").is_dir():
        pytest.skip(
            "the machine-local work/ layer (gitignored) is absent in this checkout; "
            "this test pins the dev-tree figure, the refusal side is covered by "
            "the sibling clean-clone tests",
        )
    m = _load("build_coverage_reviews")
    got = m._rejected_probe_members()
    # measured: EC's two C=O dihedrals (refused) + DMC/LiM_2plus tors_7
    # (the cancelled element of job 3747724)
    assert "DMC|LiM_2plus|tors_7_0_1_2" in got, got
    assert any(k.startswith("EC|LiM_2plus|tors_") for k in got), got


def test_the_refusal_is_documented_as_a_dependency():
    src = (PROD / "build_ensemble_cost_by_family.py").read_text(encoding="utf-8")
    assert "WORK_LAYER" in src
    assert "gitignored" in src