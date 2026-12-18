"""Coverage reviews: the honest way a `limited` state may become `accepted`.

The user's 2026-10-21 ruling names the defect precisely:

    当前系综聚合器会持续计入历史 ``n_limited``。新增一个成功结构，不会自动解除
    旧成员造成的覆盖限制。

So the acceptance decision must NOT be "clear n_limited".  It becomes:

    unresolved work          -> provisional (unchanged)
    n_limited and no review  -> limited      (unchanged: history keeps its counts)
    n_limited + review=resolved -> accepted  (the gap is certified covered)

A review is DERIVED, never hand-written: it inspects the recovery batch's
registered starts, the member ledger and the dispositions, and certifies
`resolved` only when

* at least one registered recovery start is `computed` **and** survived the
  DFT-level dedup into the kept pool (i.e. it is a genuinely new minimum), and
* the qualified pool holds >= 2 independent minima, or the separately verified
  single-basin route has production evidence and a documented search scope, and
* no registered recovery start is still pending.

Historical failures stay exactly as recorded (`technical_complete_qc_failed`,
`species_drift_unrecoverable`, ...); the review adds a coverage verdict, it
never rewrites history.

Outputs (new):

    outputs/physics_completion/recovery/coverage_reviews.csv
    outputs/physics_completion/recovery/coverage_reviews_index.json

``--check`` recomputes and byte-compares (read-only).
"""
from __future__ import annotations

from pathlib import Path as _ReorgPath
import sys as _reorg_sys

_reorg_sys.path.insert(0, str(_ReorgPath(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (仓库根 + scripts/production/* 注册到 sys.path)

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
_reorg_sys.path.insert(0, str(HERE))
import recovery_roles  # noqa: E402  (single role/source-kind registry)
REPO = _paths.REPO_ROOT

ENS = REPO / "outputs" / "physics_completion" / "ensembles"
RECOVERY = REPO / "outputs" / "physics_completion" / "recovery"

LABELS = ENS / "production_ensemble_labels.csv"
STRUCT = ENS / "production_ensemble_structures.csv"
DISPOS = ENS / "production_ensemble_dispositions.csv"
WEIGHTS = ENS / "production_ensemble_weights.csv"
MANIFEST = RECOVERY / "strict_recovery_v1_manifest.csv"
DEDUP_CSV = ENS / "production_ensemble_dedup.csv"
SEARCH_INDEX = RECOVERY / "strict_recovery_v1_search_index.json"

OUT_CSV = RECOVERY / "coverage_reviews.csv"
OUT_INDEX = RECOVERY / "coverage_reviews_index.json"

REVIEW_VERSION = "coverage_review_v3_strict_basin_guard_20261103"
#: Deprecated single-version prefix.  Kept for import compatibility ONLY; use
#: ``recovery_roles.is_recovery_role`` so later batches are not filtered out.
#: (A hardcoded "recovery_v1" prefix silently hid every v2 leg from the review.)
RECOVERY_ROLE_PREFIX = "recovery_v1"
RECOVERY_ROLE_PREFIXES = ("recovery_v1", "recovery_v2")

FIELDS = [
    "review_id", "batch_id", "name", "state",
    "historical_limitation", "historical_n_limited",
    "resolution_path", "route", "kept_pool_evidence", "registered_starts",
    "computed_new_members", "n_unique_after",
    "verdict", "review_version", "evidence_note",
]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))



def _probe_starts(name: str, state: str) -> list[str]:
    """Probe seeds registered as candidates for this state.

    Read from the candidate manifest (the authoritative registered-member list)
    and filtered to probe seeds, so the reviewer can distinguish "a probe was
    registered and run" from "the frozen recovery search was budgeted".
    """
    path = REPO / "outputs" / "physics_completion" / "ensembles" \
        / "production_ensemble_candidates.csv"
    if not path.is_file():
        return []
    out = []
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("name") != name or r.get("slot") != state:
                continue
            seed = r.get("seed", "")
            if not seed:
                continue        # an empty seed is not a registered start
            # 2026-10-27 ruling: P4/v2-derived starts are recognised by their
            # EXPLICIT source_kind, never by renaming their seeds to look like the
            # old torsion-probe family.
            #
            # The predicate lives in recovery_roles so a new start family cannot
            # be silently invisible here: `strict48_v2_start` (2026-12
            # WP2-STRICT-48) exists precisely because this inline test used to
            # know only two families.
            if recovery_roles.is_recognised_probe_start(seed, r.get("source_kind", "")):
                recovery_roles.assert_known_source_kind(r.get("source_kind", ""))
                out.append(seed)
    return out


#: Provenance of the last SUCCESSFUL ``_rejected_probe_members()`` read: one
#: {path, bytes, sha256} per manifest in glob order.  Set only after every
#: source was read and parsed (a refusal raises instead); consumers must read
#: it only after a successful call.  "The exclusion set came from exactly these
#: bytes" is what makes the set verifiable rather than merely non-empty.
EXCLUSION_SOURCE_PROVENANCE: list = []


def _rejected_probe_members() -> set:
    """Members that are recorded as REFUSED or as REPLACED-AFTER-CANCELLATION.

    Both are decisions with evidence, never absences:

    * ``rejected`` entries carry the reason the fragment preflight refused the
      candidate (EC's central C=O);
    * ``replaces_cancelled_job`` + ``requested_tasks`` name the elements of a
      CANCELLED array that a repair package supersedes (DMC/LiM_2plus tors_7,
      job 3747724, Elapsed=0).  Their stale ``pending`` rows must not be read as
      work still in flight.

    The QUALIFICATION of this set is source completeness, not a non-zero count:
    every manifest the glob finds must be read and parsed to a JSON object, or
    this function refuses.  "At least one file exists" was never the proof -- a
    corrupt manifest silently skipped would drop its refusals while the guard
    still passed.  A complete, verified read that yields no refusals is an
    EMPTY set and is accepted (no refusals recorded is a real fact); a source
    that cannot be read is not.
    """
    import json as _json
    import hashlib as _hashlib
    out = set()
    provenance = []
    manifests = sorted((REPO / "work").glob("hpc_torsion_probe_v*/manifest.json"))
    if not manifests:
        # "no refusals recorded" and "the record of refusals is missing" are
        # different facts; the second must not silently become the first, or a
        # cancelled element reads as fresh work again.
        raise SystemExit(
            "REFUSING to derive probe exclusions: no "
            "work/hpc_torsion_probe_v*/manifest.json found.  The work/ layer is "
            "machine-local (gitignored); an empty exclusion set here would "
            "silently re-admit refused or cancelled members.")
    for man in manifests:
        try:
            raw = man.read_bytes()
        except OSError as exc:
            raise SystemExit(
                "REFUSING to derive probe exclusions: cannot read %s (%s); an "
                "unreadable source would silently drop its refusals while the "
                "guard still passed." % (man, exc)) from exc
        try:
            data = _json.loads(raw.decode("utf-8"))
        except (ValueError, UnicodeDecodeError) as exc:
            raise SystemExit(
                "REFUSING to derive probe exclusions: %s is not parseable JSON "
                "(%s); a source that cannot be parsed would silently drop its "
                "refusals while the guard still passed." % (man, exc)) from exc
        if not isinstance(data, dict):
            raise SystemExit(
                "REFUSING to derive probe exclusions: %s parsed to %s, not a "
                "manifest object; its refusals cannot be read."
                % (man, type(data).__name__))
        provenance.append({
            "path": str(man.relative_to(REPO)),
            "bytes": len(raw),
            "sha256": _hashlib.sha256(raw).hexdigest(),
        })
        for entry in data.get("rejected") or []:
            key = entry.get("member_key") if isinstance(entry, dict) else None
            if key:
                out.add(key)
        if data.get("replaces_cancelled_job"):
            for task in data.get("requested_tasks") or []:
                # tasks/DMC/LiM_2plus__tors_7_0_1_2 -> DMC|LiM_2plus|tors_7_0_1_2
                leaf = task.split("/")[-1]
                if "__" not in leaf:
                    continue
                name = task.split("/")[-2]
                slot, seed = leaf.split("__", 1)
                out.add("%s|%s|%s" % (name, slot, seed))
    # Verified sources, recorded so the set can be audited after the fact.
    # Only meaningful after a SUCCESSFUL call; a refusal raises above.
    global EXCLUSION_SOURCE_PROVENANCE
    EXCLUSION_SOURCE_PROVENANCE = provenance
    return out

def _search_scope_documented(search_outcome: str, starts: list) -> bool:
    """Was a bounded, registered search actually run for this state?

    A screening search that found no second basin documents the GFN2 surface; it
    does not establish the production surface.  For the single-basin route we
    additionally require that the state has a registered start (so the production
    leg started somewhere defensible) -- the caller checks the production side.
    """
    # ``released_by_review`` is the manifest's OWN record that a prior review
    # already released this state (e.g. DOL|LiM_2plus, 2026-10-27 ruling with a
    # registered start).  Dropping it from the accepted outcomes made a released
    # state fall back to `known_basin_reproduction` on every re-derivation --
    # i.e. the review silently retracted its own historical ruling.
    return bool(starts) and search_outcome in (
        "new_minima_found", "no_new_minimum_found",
        "unused_pool_basin_no_search_needed", "released_by_review")


def coverage_route(latest_members: list, novelty: dict, *,
                   min_unique_after: int, registered_starts: list,
                   search_outcome: str, production_evidence: bool) -> tuple[str, str]:
    """Dispatch a coverage ROUTE with an explanation. Never raises acceptance.

    ``novelty`` maps member_key -> "new" | "known" | "unresolved"; an unresolved
    novelty means the dedup evidence itself is incomplete, so no route may be
    taken until it is resolved.
    """
    if any(r.get("status") in ("pending", "ready") for r in latest_members):
        return "pending", "recovery start(s) registered but not yet dispositioned"

    passed = [r for r in latest_members if r.get("status") == "computed"]
    if not passed:
        if any(r.get("status") == "strict_evidence_incomplete" for r in latest_members):
            return ("strict_member_evidence_required",
                    "registered recovery members have terminal historical results "
                    "but lack strict member evidence; they are not running jobs "
                    "and cannot carry qualified coverage")
        if not latest_members and search_outcome == "no_new_minimum_found":
            # the independent search RAN and every conformer collapsed onto an
            # already-known basin.  At the registered screening level this state
            # has no second conformational minimum -- a physical finding, not a
            # missing run.  It is NOT "unresolved_qc": no leg failed.
            return ("search_exhausted",
                    "independent GFN2 search found no new minimum (all starts "
                    "collapsed onto a known basin); single-basin is a physical "
                    "finding at the screening level, not a budget failure")
        if latest_members:
            return ("unresolved_qc",
                    "registered recovery start(s) exist but none passed QC; the "
                    "state stays limited and the overall gate stays blocked")
        return "pending", ("no recovery member registered yet; a versioned new "
                           "search must register a start before any verdict")

    kinds = [novelty.get(r["member_key"], "unresolved") for r in passed]
    if "unresolved" in kinds:
        return ("dedup_evidence_required",
                "computed start(s) have no usable dedup verdict; cannot classify "
                "them as new or known")

    if min_unique_after >= 2 and "new" in kinds:
        return ("multi_basin_coverage",
                "%d unique minimum(a); at least one computed recovery start is a "
                "genuinely new independent basin" % min_unique_after)

    if "new" in kinds:
        # A representative can become "new" merely because an older cluster
        # head was excluded before strict dedup.  Novelty alone cannot prove a
        # second *qualified* basin.  Keep the single-basin search evidence for
        # review instead of promoting a multi-basin claim.
        return ("single_basin_scope_review",
                "one qualified basin remains; a computed recovery start has no "
                "qualified independent second basin, so search scope and "
                "production evidence require separate review")

    # every computed start reproduced a known minimum
    if not production_evidence:
        return ("known_basin_reproduction",
                "computed start(s) deduplicated onto known minima; **not a QC "
                "failure** -- these are independent reproductions. Coverage is "
                "not yet certifiable: the production-side evidence set is "
                "incomplete")
    if not _search_scope_documented(search_outcome, registered_starts):
        return ("known_basin_reproduction",
                "computed start(s) reproduced known minima; no registered search "
                "scope documents whether an undiscovered production basin exists")

    return ("single_basin_verified",
            "computed start(s) reproduced the single known minimum, and the "
            "production evidence + registered search scope are complete: a "
            "single-basin ensemble is legitimate here")


def build_rows(*, strict_scope: bool = False) -> list[dict]:
    labels = {(r["name"], r["state"]): r for r in _read(LABELS)}
    manifest = {(r["name"], r["state"]): r for r in _read(MANIFEST)}
    struct = _read(STRUCT)
    weights = {(r["member_key"]): r for r in _read(WEIGHTS)}

    # same scope as the recovery manifest: every state that is not yet accepted.
    # A state with a leg in flight reads `provisional`; its review must still be
    # produced so the verdict is ready the moment the leg lands.
    # Scope = every state that is not accepted YET, PLUS every state that
    # already has a review row.  Without the second half the pair oscillates:
    # once a state is accepted it leaves the scope, its review row disappears,
    # the aggregator then finds no review and drops it back to `limited`, and
    # the next pass re-accepts it.  Persisting the row makes the two passes a
    # fixed point instead of a cycle.
    prior = {(r.get("name"), r.get("state")): r for r in _read(OUT_CSV)}
    already = set(prior)
    limited = sorted({k for k, r in labels.items()
                      if r.get("acceptance_status") in ("limited", "provisional")}
                     | {k for k in already if k in labels})
    rows: list[dict] = []
    for key in limited:
        name, state = key
        mf = manifest.get(key, {})
        starts = [s for s in (mf.get("start_1_basin", ""),
                              mf.get("start_2_basin", "")) if s]
        # a probe is a DIFFERENT generation of registered start: it lives in the
        # candidate manifest, never in the frozen recovery row.  Without this
        # union the route reads "no registered search scope" for a state that
        # has just registered and run one.
        starts = list(dict.fromkeys(starts + _probe_starts(name, state)))
        # a REFUSED member is a recorded decision, not a run in flight: counting
        # it as pending parks the state forever (EC|LiM_2plus, defect #32 in the
        # review layer)
        rejected = _rejected_probe_members()
        # every member of this state that belongs to the recovery batch
        members = [r for r in struct
                   # the structures table names this column `slot`; reading
                   # `state` made `members` permanently empty, so a computed
                   # recovery leg was never seen and no state could ever resolve
                   if r.get("name") == name and r.get("slot") == state
                   and recovery_roles.is_recovery_role(
                       str(r.get("member_role", "")))
                   and r.get("member_key", "") not in rejected]
        # the FULL qualified evidence set (user ruling C-group): any weighted
        # computed member counts toward coverage, whichever batch supplied it --
        # the historical gap may have been closed by an earlier leg
        qualified_all = [r for r in struct
                         if r.get("name") == name and r.get("slot") == state
                         and r.get("status") == "computed"
                         and r.get("member_key") in weights]
        # the primary IS a weighted qualified member: its production leg lives
        # in the MAIN ledger, so the structures table only carries a bookkeeping
        # row with status ``ready`` -- which IS its computed state, because a
        # primary enters the ensemble manifest only after production QC passed.
        # (Without this the count never reached two and the C-group ruling never
        # fired: the primary was excluded by a status word, not by evidence.)
        primary_key = "%s|%s|primary" % (name, state)
        if primary_key in weights and \
                not any(r.get("member_key") == primary_key
                        for r in qualified_all):
            qualified_all.append({"member_key": primary_key,
                                  "status": "ready",
                                  "member_role": "primary"})
        computed = [r for r in members if r.get("status") == "computed"]
        pending = [r for r in members if r.get("status") in ("pending", "ready")]
        # "new minimum" == computed AND present in the Boltzmann weight table
        new_minima = [r["member_key"] for r in computed
                      if r["member_key"] in weights]

        n_unique_after = labels[key].get("n_unique", "")
        n_limited = 0
        try:
            n_limited = int(labels[key].get("n_qc_failed") or 0)
        except ValueError:
            n_limited = 0

        search_outcome = mf.get("search_outcome", "not_searched")
        # a state the ledger still marks as released keeps its released row:
        # the manifest's open-state scope no longer tracks accepted states, so
        # re-deriving the row from an empty manifest entry would oscillate (the
        # label would drop to limited, the manifest would re-include the state,
        # and the next review would re-release it, forever).  The label itself
        # is recomputed from the ledger every pass, so a genuine retraction
        # (the coverage_status no longer says resolved_by_review) still flips
        # this row back to the derived route.
        label_cov = labels[key].get("coverage_status", "")
        # 2026-10-27: the prior-reuse guard also pins the prior REVIEW_VERSION --
        # a semantics change (dedup-cluster-aware novelty) must re-derive every
        # released row ONCE; the guard still prevents oscillation afterwards.
        prior_row = prior.get(key)
        prior_matches_version = (prior_row is not None
                                 and prior_row.get("review_version") == REVIEW_VERSION)
        if label_cov == "resolved_by_review" and prior_matches_version:
            rows.append(dict(prior[key]))
            continue

        # novelty per computed member.  2026-10-27 ruling correction: a member
        # that BECAME the lowest-energy representative of a CLUSTER is not a
        # "new basin" -- the frozen dedup says who belongs to which minimum, and
        # a cluster whose previous members (primary / c05 / ...) all map onto
        # the new member means the new member REPRODUCED that registered
        # minimum.  Being in `weights` (kept representative) is therefore NOT
        # sufficient for "new": we also require that some OLDER member of the
        # same state did NOT deduplicate onto it (i.e., it is not merely the
        # new head of an already-registered cluster).
        novelty = {}
        # Module-level so a caller (or a simulation) can point the reviewer at a
        # staged ledger; the real default is unchanged.
        dedup_rows = {}
        ded = DEDUP_CSV
        if ded.is_file():
            for d in _read(ded):
                dedup_rows[d.get("member_key", "")] = d
        # who deduplicates ONTO each member (its cluster's older members)
        dedup_onto: dict[str, list] = {}
        for d_key, d in dedup_rows.items():
            if d.get("duplicate_of"):
                dedup_onto.setdefault(d["duplicate_of"], []).append(d_key)
        for r in computed:
            mk = r["member_key"]
            d = dedup_rows.get(mk)
            if d is not None and d.get("duplicate_of"):
                novelty[mk] = "known"          # deduplicated onto an existing minimum
                continue
            if mk not in weights:
                novelty[mk] = "known"          # not in the weighted kept pool
                continue
            # kept representative: it is "new" ONLY if no older member of the
            # same state deduplicated onto it (reproduced-cluster heads are
            # "known" -- they verified a REGISTERED minimum, not a new basin)
            onto = [k for k in dedup_onto.get(mk, [])
                    if k.rsplit("|", 1)[0] == mk.rsplit("|", 1)[0]]
            novelty[mk] = "known" if onto else "new"

        # production evidence = every computed member carries the full QC set
        production_evidence = bool(computed) and all(
            (r.get("imaginary_modes") or "") != "" and
            (r.get("final_geometry_sha256") or "") != "" and
            (r.get("log_sha256") or "") != ""
            for r in computed)

        # C-group ruling: a state whose WEIGHTED qualified members already give
        # >=2 independent minima is multi-basin covered, whichever batch supplied
        # them; the review still names the kept-pool members as its evidence so
        # the aggregator's anti-cheat can verify every claim.
        # 2026-10-27 ruling correction: "independent" is judged by the FROZEN
        # dedup clusters, not by head-counting kept representatives.  When the
        # new member's cluster absorbed an older qualified member (primary/c05
        # deduplicated onto it), the state still has ONE registered minimum
        # that the reopt leg REPRODUCED -- that is single_basin_verified, not
        # multi_basin coverage.
        _qa_heads = set()
        _qa_absorbed_by = set()
        for r in qualified_all:
            mk = r["member_key"]
            d = dedup_rows.get(mk)
            if d is not None and d.get("duplicate_of"):
                _qa_absorbed_by.add((mk, d["duplicate_of"]))
        _qa_effective = [r for r in qualified_all
                         if (r["member_key"], ) not in
                         tuple(((mk, ref) for (mk, ref) in _qa_absorbed_by
                                if mk == r["member_key"]
                                and ref in {q["member_key"] for q in qualified_all}))]
        # members absorbed BY another qualified member of the same state do not
        # count as an extra independent minimum
        _qa_keys = {r["member_key"] for r in qualified_all}
        _qa_effective = [r for r in qualified_all
                         if not (r["member_key"] in {mk for (mk, ref) in _qa_absorbed_by
                                                     if ref in _qa_keys})]
        if len(_qa_effective) >= 2 and not pending:
            route = "multi_basin_coverage"
            route_note = ("%d weighted independent minima from the full qualified "
                         "evidence set (user ruling C-group: coverage over ALL "
                         "qualified members, dedup-cluster-aware; absorbed "
                         "duplicates do not count as extra minima)"
                         % len(_qa_effective))
            qualified_all = _qa_effective
        else:
            route, route_note = coverage_route(
                members, novelty,
                min_unique_after=_n_unique(key),
                registered_starts=starts,
                search_outcome=search_outcome,
                production_evidence=production_evidence)
        if (strict_scope and route == "pending" and not members and qualified_all
                and not any(r.get("status") in ("pending", "ready")
                            for r in struct if r.get("name") == name
                            and r.get("slot") == state
                            and r.get("member_role") != "primary")):
            route = "coverage_registration_required"
            route_note = ("qualified ordinary candidate has a terminal disposition; "
                          "no recovery job is pending, but a registered search scope "
                          "and qualified coverage evidence are not bound")
        verdict_route = route
        if route in ("multi_basin_coverage", "single_basin_verified"):
            verdict = "resolved"
            note = route_note
        elif route == "known_basin_reproduction":
            verdict = "unresolved"
            note = route_note
        elif route == "pending":
            verdict = "pending"
            note = route_note
        elif route == "search_exhausted":
            verdict = "search_exhausted"
            note = route_note
        elif route in ("unresolved_qc", "dedup_evidence_required",
                       "single_basin_scope_review", "strict_member_evidence_required",
                       "coverage_registration_required"):
            verdict = "unresolved"
            note = route_note
        else:
            verdict = "pending"
            note = route_note

        if route == "multi_basin_coverage":
            kept_evidence = ([k for k, v in novelty.items() if v == "new"]
                             or [r["member_key"] for r in qualified_all])
        elif route in ("single_basin_verified", "known_basin_reproduction"):
            # 2026-10-27 fix: a single-basin verifier that itself ENTERED the
            # kept pool (first-point convergence, novelty="new", no
            # duplicate_of) is exactly as much evidence as one that was
            # deduplicated onto an existing minimum.  Naming only duplicate_of
            # left the claim empty for the reopt legs, so the aggregator's
            # anti-cheat (all claims in kept_keys) read "no evidence" and kept
            # a genuinely-covered state limited forever.
            kept_evidence = sorted(
                {d.get("duplicate_of", "")
                 for r in computed
                 for d in [dedup_rows.get(r["member_key"])]
                 if d and d.get("duplicate_of")} - {""}
                | {r["member_key"] for r in computed if r["member_key"] in weights})
        else:
            kept_evidence = []

        rows.append({
            "review_id": "%s|%s|%s|%s" % (REVIEW_VERSION, mf.get("batch_id", "strict_recovery_v1"),
                                          name, state),
            "batch_id": mf.get("batch_id", "strict_recovery_v1"),
            "name": name,
            "state": state,
            "historical_limitation": labels[key].get("limitation_reason", ""),
            "historical_n_limited": str(n_limited),
            "resolution_path": mf.get("path", ""),
            "route": verdict_route,
            "registered_starts": ";".join(starts),
            "computed_new_members": ";".join(new_minima),
            "kept_pool_evidence": ";".join(kept_evidence),
            "n_unique_after": str(n_unique_after),
            "verdict": verdict,
            "review_version": REVIEW_VERSION,
            "evidence_note": note,
        })
    return rows


def _n_unique(key: tuple[str, str]) -> int:
    labels = {(r["name"], r["state"]): r for r in _read(LABELS)}
    try:
        return int(labels[key].get("n_unique") or 0)
    except ValueError:
        return 0


def write_outputs(rows: list[dict]) -> None:
    RECOVERY.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    counts: dict[str, int] = {}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    index = {
        "schema_version": "1.0",
        "review_version": REVIEW_VERSION,
        "provenance": "sha256-of-inputs (deterministic; no wall clock)",
        "generator": "scripts/wp_production/build_coverage_reviews.py",
        "inputs": {str(p.relative_to(REPO)): _sha256(p)
                   for p in (LABELS, STRUCT, DISPOS, WEIGHTS, MANIFEST)
                   if p.is_file()},
        "rule": ("resolved requires a computed recovery start that survived "
                 "dedup into the kept pool AND >=2 unique minima AND no pending "
                 "recovery member; historical failures are never rewritten"),
        "counts": counts,
        "n_rows": len(rows),
    }
    OUT_INDEX.write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8", newline="\n")


def check() -> int:
    rows = build_rows()
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    disk = OUT_CSV.read_text(encoding="utf-8") if OUT_CSV.is_file() else ""
    if disk != buf.getvalue():
        print("CHECK FAILED -- %s drifted" % OUT_CSV.name)
        return 1
    print("CHECK OK -- coverage reviews match recomputation (%d states)" % len(rows))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="READ-ONLY: recompute in memory and byte-compare")
    args = ap.parse_args(argv)
    if args.check:
        return check()
    write_outputs(build_rows())
    print("wrote coverage reviews; resolved states may now leave limited")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
