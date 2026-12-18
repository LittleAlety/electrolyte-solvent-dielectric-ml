"""Guards for the recovery role / source-kind registry.

The defect class these tests exist for: a recovery member is registered, its
calculation succeeds, and the aggregator never sees it because one consumer kept
a private copy of the role whitelist.  ``recovery_v1_start`` was missing from one
such copy ("which silently blocked the whole acceptance path"), so the shortlist
of what is first-class is now a single importable registry.

These tests are deliberately *behavioural* and *structural*:

* behavioural -- the registry answers correctly for every real role;
* structural   -- no consumer keeps a private hardcoded copy again, and an
  unknown role / source_kind fails loudly instead of being skipped.
"""
from __future__ import annotations

import importlib.machinery
import importlib.util
from pathlib import Path

import pytest

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
ENSEMBLES = REPO / "scripts" / "production" / "ensembles"


def _load(name: str, path: Path):
    loader = importlib.machinery.SourceFileLoader(name, str(path))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def roles():
    return _load("_recovery_roles", ENSEMBLES / "recovery_roles.py")


# --------------------------------------------------------------------------
# 1. the registry's own answers
# --------------------------------------------------------------------------
def test_recovery_roles_are_first_class(roles):
    for role in ("round1_extra", "recovery_v1_start", "recovery_v2_start"):
        assert roles.is_first_class_extra(role), role


def test_ceiling_only_roles_are_not_first_class(roles):
    """round2_audit_extra extends the 3->6 ceiling but never clears `limited`."""
    assert not roles.is_first_class_extra("round2_audit_extra")


def test_every_recovery_role_is_recognised_by_the_semantic_predicate(roles):
    for role in ("recovery_v1_start", "recovery_v2_start", "recovery_v9_start"):
        assert roles.is_recovery_role(role), role
    assert not roles.is_recovery_role("round1_extra")


def test_unknown_role_fails_closed(roles):
    with pytest.raises(ValueError, match="unknown member_role"):
        roles.assert_known_recovery_role("recovery_from_the_future")


def test_unknown_source_kind_fails_closed(roles):
    with pytest.raises(ValueError, match="unknown source_kind"):
        roles.assert_known_source_kind("some_new_family_v9")


def test_empty_source_kind_is_allowed_for_primaries(roles):
    roles.assert_known_source_kind("")          # must not raise


def test_parameterised_production_leg_is_known(roles):
    for kind in ("production_leg:M_tzvpd", "production_leg:LiM_2plus"):
        assert roles.is_known_source_kind(kind), kind


def test_strict48_source_kind_is_registered(roles):
    """The WP2-STRICT-48 batch's own provenance must be visible to consumers."""
    assert roles.is_known_source_kind("strict48_v2_start")
    assert roles.is_recognised_probe_start("tors_0_1_2_3", "strict48_v2_start")


# --------------------------------------------------------------------------
# 2. no consumer may keep a private copy again
# --------------------------------------------------------------------------
CONSUMERS = {
    "aggregator": ENSEMBLES / "build_production_ensemble_aggregator.py",
    "coverage_reviews": ENSEMBLES / "build_coverage_reviews.py",
}


@pytest.mark.parametrize("label,path", sorted(CONSUMERS.items()))
def test_consumer_consults_the_registry(label, path):
    src = path.read_text(encoding="utf-8")
    assert "recovery_roles" in src, "%s does not import recovery_roles" % label


def test_aggregator_has_no_private_role_tuple():
    src = (ENSEMBLES / "build_production_ensemble_aggregator.py").read_text(encoding="utf-8")
    # the historical private copies -- must not come back
    assert '"round1_extra", "recovery_v1_start"' not in src
    assert "'round1_extra', 'recovery_v1_start'" not in src
    assert "recovery_roles.is_first_class_extra" in src


def test_coverage_reviews_no_longer_filters_by_a_single_version_prefix():
    src = (ENSEMBLES / "build_coverage_reviews.py").read_text(encoding="utf-8")
    assert 'startswith(RECOVERY_ROLE_PREFIX)' not in src
    assert "recovery_roles.is_recovery_role" in src
    assert "recovery_roles.is_recognised_probe_start" in src


def test_importer_role_sets_cover_both_versions():
    """A v2 role must not be invisible to the disposition/attempt bookkeeping."""
    src = (REPO / "scripts" / "production" / "ingest"
           / "import_ensemble_structures.py").read_text(encoding="utf-8")
    assert "'recovery_v2_start'" in src


# --------------------------------------------------------------------------
# 3. per-batch provenance is not relabelled by the oldest batch
# --------------------------------------------------------------------------
def test_merged_activation_resolves_source_kind_per_entry():
    """merged_activation() spans every batch; docs[0] must not own the vocabulary.

    Without the per-entry override a new batch whose ``source_kind`` differs from
    the oldest batch would be registered under the OLD provenance -- the member
    would then be invisible to `_probe_starts`, i.e. exactly the "computed but the
    number never moves" failure.
    """
    src = (ENSEMBLES / "build_production_ensemble_manifest.py").read_text(encoding="utf-8")
    assert 'entry.get("source_kind") or source_kind' in src
    assert 'entry.get("member_role")' in src


# --------------------------------------------------------------------------
# 4. test-only vocabulary must never leak into a real ledger
# --------------------------------------------------------------------------
def test_no_real_ledger_row_uses_a_test_only_source_kind(roles):
    """`synthetic_*` exists so the end-to-end test can stage a member in a
    sandbox.  If one ever appeared in the committed ledgers the inventory guard
    would be certifying a fiction."""
    import csv

    ens = REPO / "outputs" / "physics_completion" / "ensembles"
    for name in ("production_ensemble_candidates.csv",
                 "production_ensemble_structures.csv",
                 "production_ensemble_labels.csv"):
        path = ens / name
        if not path.is_file():
            continue
        with path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                kind = row.get("source_kind", "")
                assert not roles.is_test_only_source_kind(kind), (
                    "%s carries test-only source_kind %r" % (name, kind))


# --------------------------------------------------------------------------
# 5. a new package FAMILY must be importable, not merely written to disk
# --------------------------------------------------------------------------
def test_strict48_packages_are_recognised_by_the_importer():
    """Sixth appearance of "a new naming family must be wired in".

    If the importer does not glob the family, finished results sit on disk while
    every ledger stays put -- the exact "computed but the number never moved"
    failure the whole plan is guarding against.
    """
    imp_path = REPO / "scripts" / "production" / "ingest" / "import_ensemble_structures.py"
    m = _load("_imp_pkg", imp_path)
    for name in ("hpc_strict48_v2_ec_reopt_20261210",
                 "hpc_strict48_v2_dmc_repro_20261210",
                 "hpc_production_ensemble_strict_recovery_v1",
                 "hpc_torsion_probe_v2_realfragment"):
        assert m._is_round2_package(Path(name)) is True, name
    # a plain round-1 package must NOT be treated as a recovery batch
    assert m._is_round2_package(Path("hpc_production_ensemble_r1_000-017")) is False


def test_strict48_glob_finds_the_built_packages():
    imp_path = REPO / "scripts" / "production" / "ingest" / "import_ensemble_structures.py"
    m = _load("_imp_glob", imp_path)
    found = {p.name for p in m.iter_packages() if "strict48" in p.name}
    # only assert when the packages exist in this checkout
    # derive expectations from disk: any hpc_strict48_v2_* package present must
    # be discoverable.  Hardcoding the list made every new batch a test edit.
    expected = {p.name for p in (REPO / "work").glob("hpc_strict48_v2_*") if p.is_dir()}
    assert found == expected, (found, expected)
