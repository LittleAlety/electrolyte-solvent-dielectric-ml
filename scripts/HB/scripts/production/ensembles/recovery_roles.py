"""Single source of truth for recovery member roles and start source kinds.

Why this module exists
----------------------
The 2026-10-21 incident and the D7 review found the same class of defect twice:
a recovery member was registered in the candidate manifest, the calculation
completed, and the aggregator never saw it -- because one of the consumers kept
its own hardcoded copy of the role whitelist:

  * ``build_production_ensemble_aggregator.load_candidates``
  * ``build_production_ensemble_aggregator.latest_attempt_per_member``
  * ``build_coverage_reviews.RECOVERY_ROLE_PREFIX``
  * ``import_ensemble_structures`` disposition key list
  * ``build_production_ensemble_manifest`` role assignment

"recovery_v1_start was missing exactly so, which silently blocked the whole
acceptance path."  The fix is not to add a fourth copy of the list; it is to
have ONE list and make every consumer import it.

Fail-closed rule
----------------
A member whose ``member_role``/``source_kind`` is not recognised here is an
ERROR, not a silent omission.  ``assert_known_recovery_role`` /
``assert_known_source_kind`` are called on manifest ingestion so that a future
batch that forgets to register its vocabulary fails loudly at the first
consumer instead of parking its state at ``limited`` forever.
"""
from __future__ import annotations

#: Roles that make a member a FIRST-CLASS ensemble member: it counts toward the
#: state's acceptance and toward the 3->6 ceiling extension.
#: Contrast ``round2_audit_extra``, which is ceiling-only.
FIRST_CLASS_EXTRA_ROLES: tuple[str, ...] = (
    "round1_extra",
    "recovery_v1_start",
    "recovery_v2_start",
)

#: Additional extra roles that are registered but do NOT count toward
#: acceptance (ceiling-only).  Kept explicit so "not first-class" is a decision
#: rather than an accident.
CEILING_ONLY_EXTRA_ROLES: tuple[str, ...] = (
    "round2_audit_extra",
    "round3_audit_extra",
    "round4_audit_extra",
)

#: The one role name that predates the batch split; the recovery batches below
#: all used it.  First-class.
PRIMARY_ROLE = "primary"

#: Every *exact* ``source_kind`` this repo's consumers know how to reason about.
#: Enumerated from the live ledgers (2026-12-10), not from memory:
#:   candidates manifest -> free_conformer, li_motif, p4v2_screening_v1_start,
#:       production_leg:*, strict_recovery_v1_start, torsion_probe_v1_start
#:   structures ledger   -> additionally rejected_identity, round2_pool_extension
START_SOURCE_KINDS: frozenset[str] = frozenset({
    "production_leg",                 # NOTE: always parameterised, see prefix below
    "free_conformer",                 # round-1 free conformer
    "li_motif",                       # round-1 Li-motif start
    "torsion_probe_v1_start",         # strict_recovery_v1 torsion probe
    "strict_recovery_v1_start",       # strict_recovery_v1 manifest start
    "p4v2_screening_v1_start",        # 2026-10-29 P4/P7 EC campaign
    "strict48_v2_start",              # 2026-12 WP2-STRICT-48 batch
    "round2_pool_extension",          # 3->6 ceiling extension pool
    "rejected_identity",              # a recorded refusal (not a live start)
})

#: Parameterised source kinds: ``<prefix>:<detail>``.  A production leg is the
#: only today; kept as a tuple so a new family is a one-line change.
SOURCE_KIND_PREFIXES: tuple[str, ...] = ("production_leg:",)

#: TEST-ONLY source kinds.  ``tests/test_new_campaign_end_to_end.py`` stages a
#: synthetic member into a sandbox copy of the ledgers to prove the wiring.
#: These kinds must NEVER appear in a real ledger; ``test_recovery_role_registry``
#: asserts that.
TEST_ONLY_SOURCE_KIND_PREFIXES: tuple[str, ...] = ("synthetic_",)

#: Package directory names that carry recovery members in their OWN manifest.
#: The importer discovers packages by name, so a batch whose directory does not
#: match is invisible: results land on disk and the aggregator never sees them
#: ("computed but the number never moves").  Every family is listed here once and
#: both ``iter_packages`` and ``_is_round2_package`` read this tuple.
RECOVERY_PACKAGE_NAME_PATTERNS: tuple[str, ...] = (
    "hpc_production_ensemble_strict_recovery",   # 2026-10-21 recovery batches
    "hpc_torsion_probe",                         # torsion-probe family
    "hpc_strict48_v2_",                          # 2026-12 WP2-STRICT-48 batch
)

#: Glob patterns the importer enumerates for recovery-style packages.
RECOVERY_PACKAGE_GLOBS: tuple[str, ...] = (
    "work/hpc_production_ensemble_strict_recovery_v1*",
    "work/hpc_torsion_probe_v*",
    "work/hpc_strict48_v2_*",
)


def is_recovery_package_name(name: str) -> bool:
    """True when a package directory name is a recovery-style batch."""
    return any(pat in name for pat in RECOVERY_PACKAGE_NAME_PATTERNS)

#: Seeds that predate ``source_kind`` and are recognised by their prefix.
LEGACY_SEED_PREFIXES: tuple[str, ...] = ("tors_",)


def is_first_class_extra(role: str) -> bool:
    """True when a manifest ``member_role`` counts toward acceptance."""
    return role in FIRST_CLASS_EXTRA_ROLES


def is_recovery_role(role: str) -> bool:
    """True for any role belonging to the recovery ladder (v1 or v2 or later).

    This is deliberately a *semantic* test ("is this member part of a recovery
    batch?") rather than a prefix test on a single hardcoded version, so a v2
    batch cannot be silently filtered out of the coverage review.
    """
    return role.startswith("recovery_")


def is_known_source_kind(source_kind: str) -> bool:
    if source_kind in START_SOURCE_KINDS:
        return True
    if any(source_kind.startswith(p) for p in SOURCE_KIND_PREFIXES):
        return True
    return any(source_kind.startswith(p) for p in TEST_ONLY_SOURCE_KIND_PREFIXES)


def is_test_only_source_kind(source_kind: str) -> bool:
    return any(source_kind.startswith(p) for p in TEST_ONLY_SOURCE_KIND_PREFIXES)


def is_recognised_probe_start(seed: str, source_kind: str) -> bool:
    """The coverage reviewer's "was a probe registered and run?" predicate.

    Kept in ONE place: previously it lived inline in ``_probe_starts`` as
    ``seed.startswith("tors_") or source_kind == "p4v2_screening_v1_start"``,
    which silently ignored every other start family.
    """
    if is_known_source_kind(source_kind):
        return True
    return any(seed.startswith(p) for p in LEGACY_SEED_PREFIXES)


def assert_known_recovery_role(role: str) -> None:
    """Fail closed on an unregistered role."""
    if role in (PRIMARY_ROLE, *FIRST_CLASS_EXTRA_ROLES, *CEILING_ONLY_EXTRA_ROLES):
        return
    raise ValueError(
        "unknown member_role %r: register it in recovery_roles.py before "
        "ingesting any row that uses it (a silent skip would park the state "
        "at `limited` forever)" % (role,))


def assert_known_source_kind(source_kind: str) -> None:
    """Fail closed on an unregistered source_kind (empty is allowed: primaries)."""
    if not source_kind:
        return
    if is_known_source_kind(source_kind):
        return
    raise ValueError(
        "unknown source_kind %r: register it in recovery_roles.py so every "
        "consumer sees it" % (source_kind,))
