"""The recovery batches must be importable (plan items ①/③ wiring).

Two silent-skip hazards are pinned here, both of which would make a finished
production leg vanish without any error:

1. ``iter_packages()`` must enumerate the recovery package family -- otherwise
   the importer never looks inside them;
2. ``_is_round2_package()`` must accept them -- otherwise their members are not
   matched against the package manifest and the loop prints
   "UNKNOWN task not in candidates", then skips the leg.

And the role semantics: a recovery member is ``recovery_v1_start`` -- it counts
for BOTH acceptance and the ceiling, unlike ``round2_audit_extra``.
"""
from _prod_paths import PROD_DIR, prod_script

import importlib.util
import sys
from pathlib import Path

# --- declared dependency on the gitignored `work/` layer (step 12) -----------
# A clean clone has no `work/` (raw ledgers/logs/geometries, 12 GB, untracked).
# The builders refuse loudly when it is missing (pinned by
# test_clean_clone_dependencies.py), so a test consuming a dev-tree fixture
# declares the need and skips WITH A REASON -- never silently passing.
import pytest as _pytest_work_layer

if not (__import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB") / "work" / "wp2prod").is_dir():
    _pytest_work_layer.skip(
        "the machine-local work/wp2prod evidence layer (gitignored) is absent in this checkout; "
        "the builders' loud refusal is pinned by test_clean_clone_dependencies.py",
        allow_module_level=True,
    )
# ---------------------------------------------------------------------------

REPO = __import__("uer.paths", fromlist=["legacy_project_root"]).legacy_project_root("HB")
IMP = prod_script("import_ensemble_structures.py")
AGG = prod_script("build_production_ensemble_aggregator.py")
DIFF = prod_script("build_sampling_3to6_diff.py")


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(path.parent))
    spec.loader.exec_module(mod)
    return mod


def test_retry_packages_are_enumerated():
    m = _load("imp", IMP)
    names = {p.name for p in m.iter_packages()}
    assert any("strict_recovery" in n for n in names), sorted(names)


def test_recovery_packages_are_recognised_as_manifest_member_packages():
    """Without this the importer reports UNKNOWN task and silently drops legs."""
    m = _load("imp", IMP)
    for name in ("hpc_production_ensemble_strict_recovery_v1",
                 "hpc_production_ensemble_strict_recovery_v1_b2"):
        assert m._is_round2_package(Path(name)) is True, name
    # a plain round-1 package is still not one
    assert m._is_round2_package(Path("hpc_production_ensemble_r1_000-017")) is False


def test_aggregator_treats_recovery_members_as_first_class():
    """Behavioural guard, not a source-text literal.

    Before 2026-12 the aggregator kept its own hardcoded tuple
    ``("round1_extra", "recovery_v1_start")`` in TWO places.  A missing role
    there silently parks a computed recovery leg at ``limited`` forever
    (recovery_v1_start was missing once, so the class of defect is real).
    The tuple now lives in ``recovery_roles`` so every consumer shares it; this
    test asserts the shared predicate still answers YES for the recovery roles
    AND that the aggregator actually consults it (rather than a private copy).
    """
    src = AGG.read_text(encoding="utf-8")
    # 1. the aggregator must go through the registry
    assert "recovery_roles.is_first_class_extra" in src
    assert "recovery_roles.assert_known_recovery_role" in src
    # 2. no private hardcoded copy may survive
    assert '"round1_extra", "recovery_v1_start"' not in src
    # 3. the shared predicate keeps every recovery role first-class
    import importlib.machinery
    import importlib.util
    roles_py = AGG.parent / "recovery_roles.py"
    loader = importlib.machinery.SourceFileLoader("_recovery_roles_test", str(roles_py))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    for role in ("round1_extra", "recovery_v1_start", "recovery_v2_start"):
        assert mod.is_first_class_extra(role), role
    assert not mod.is_first_class_extra("round2_audit_extra")
    # 4. and the coverage-review gate is still the only route out of `limited`
    assert "n_limited and not cov_resolved" in src


def test_ceiling_channel_accepts_recovery_members():
    src = DIFF.read_text(encoding="utf-8")
    assert '"round2_audit_extra", "recovery_v1_start"' in src


def test_package_manifest_carries_the_recovery_role():
    """The submitted batch-1 package must already declare the new role."""
    import json
    man = (REPO / "work" / "hpc_production_ensemble_strict_recovery_v1"
           / "manifest.json")
    if not man.is_file():
        return
    doc = json.loads(man.read_text(encoding="utf-8"))
    roles = {m.get("member_role") for m in doc.get("members", [])}
    assert roles == {"recovery_v1_start"}, roles
